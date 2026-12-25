"""line_response: compiled program on the emulated tProc -> simulated cable loop -> tail and level.

The simulated bench plays the held DAC samples on a 29 ps grid through a recursive low-pass filter and
a delayed copy, samples the result at the ADC rate as a real carrier, and mixes and filters it with
the public decimation filter. It never uses the formulas of the analysis. Every program start has its
own clock phase and carrier phase.
"""

import functools
from dataclasses import dataclass, fields

import h5py
import numpy as np
import pytest
from scipy.signal import lfilter

from qicklab.analysis import line_response as lr
from qicklab.core import fakes
from qicklab.core.context import Context
from qicklab.experiments.line_response import LineResponse
from qicklab.runs.line_response import run_line_response
from tests.sim.device import SimSoc
from tests.test_output_noise import FIR_HALF, FS_ADC, FULL_SCALE

FS = 34406.4  # MHz, the grid common to DAC (5 steps), ADC (14), readout output (112), tProc (80)
DAC, ADC, OUT, CYCLE = 5, 14, 112, 80
TAPS = np.array(FIR_HALF + FIR_HALF[::-1], dtype=float)
TAPS /= TAPS.sum()


@dataclass(eq=False)
class LineBench:
    """Output -> chain -> attenuation -> ADC.

    tail (ns, size), echo (ns, size), leak (ns before the pulse, size): complex, of the chain alone.
    own_tail: the same tail in output, balun or ADC, there with any chain. out_cubic: relative change
    (complex) at the peak of a pulse of gain 32767. adc_cubic: at a peak of ADC full scale. adc:
    noise density per Hz of a full-scale tone. mirrored: the readout adds its frequency (tProc v1)
    and shows the complex conjugate.
    """

    tail: tuple = ()
    echo: tuple = ()
    leak: tuple = ()
    own_tail: tuple = ()
    loss: float = 0.5
    out_cubic: complex = 0.0
    adc_cubic: complex = 0.0
    latency_us: float = 0.347
    adc: float = 10**-14.9
    clock_tone: float = 0.0  # line at the carrier that does not follow the drive, of full scale
    mirrored: bool = True

    def __post_init__(self):
        self.run = None
        self.latency = round(self.latency_us * FS)
        self._cache = functools.lru_cache(maxsize=4096)(self._clean)

    def new_run(self, rng):
        self.run = (int(rng.integers(7)) * CYCLE, np.exp(2j * np.pi * rng.uniform(size=2)))

    def _clean(self, start, n, env, amplitude, carrier):
        """n output samples from `start` steps after the pulse start: (signal, image) parts."""
        lead = 3000 + max(0, -start)
        m = lead + start + n * OUT + ADC
        w = np.zeros(m, dtype=complex)
        held = np.repeat(np.array(env), DAC) * amplitude
        body = held[: m - lead]
        w[lead : lead + len(body)] = body
        w = w * (1 + self.out_cubic * np.abs(2 * w) ** 2)  # peak 0.5
        direct = w
        for tail in (self.own_tail, self.tail):
            if tail:
                a = np.exp(-1e3 / FS / tail[0])
                w = w + tail[1] * lfilter([1 - a], [1, -a], w)
        shifts = [(self.echo[0], self.echo[1])] if self.echo else []
        shifts += [(-self.leak[0], self.leak[1])] if self.leak else []
        for delay, size in shifts:
            w = w + size * np.roll(direct, round(delay * 1e-3 * FS))  # zeros at both ends
        w = w * self.loss
        w = w * (1 + self.adc_cubic * np.abs(w) ** 2)
        # ADC samples ending at each output sample, the filter 119 samples long before it
        at = lead + start + np.arange(-119, 8 * (n - 1) + 1) * ADC
        t = np.arange(len(at)) * ADC / FS
        x = np.where(at >= 0, w[np.maximum(at, 0)], 0)
        image = x.conj() * np.exp(-4j * np.pi * carrier * t)
        return tuple(self._filter(v) for v in (x, image))

    @staticmethod
    def _filter(x):
        return np.lib.stride_tricks.sliding_window_view(x, 120)[::8] @ TAPS * FULL_SCALE

    def _trace(self, block, pulse, readout, n):
        cycles = [round(t * 430.08) * CYCLE for t in (pulse.t_us, readout.t_us)]
        begin = -(-(self.run[0] + cycles[1]) // OUT) * OUT
        env = _hashable(pulse.envelope)
        args = (begin - self.run[0] - cycles[0] - self.latency, n, env)
        x, image = self._cache(*args, 0.5 * pulse.gain / 32767, pulse.freq_mhz)
        turn = np.exp(1j * np.deg2rad(pulse.phase_deg)) * self.run[1][0]
        return x * turn + image * (turn * self.run[1][1]).conj()

    @staticmethod
    def _near(block, readout):
        i = [r is readout for r in block.readouts].index(True)
        return block.pulses[i]

    def decimated(self, block, readout, n, dt_us, rng):
        z = self._trace(block, self._near(block, readout), readout, n)
        m = 8 * (n - 1) + 120
        s = np.sqrt(self.adc * FS_ADC * 1e6 / 2)
        z = z + self._filter(s * (rng.normal(size=m) + 1j * rng.normal(size=m)))
        z = z + FULL_SCALE * self.clock_tone
        z = np.round(z.real) + 1j * np.round(z.imag)
        return z.conj() if self.mirrored else z

    def shots(self, block, rng):
        window = block.readouts[0].length_us
        n = round(window * 307.2)
        mean = [self._trace(block, self._near(block, r), r, n).mean() for r in block.readouts]
        z = np.array(mean) + FULL_SCALE * self.clock_tone
        s = FULL_SCALE * np.sqrt(self.adc / (window * 1e-6) / 2)
        shape = (block.n, len(mean))
        z = z + s * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
        return z.conj() if self.mirrored else z


@functools.lru_cache(maxsize=16)
def _by_content(raw):
    return tuple(np.frombuffer(raw, dtype=complex))


def _hashable(env):
    return _by_content(np.asarray(env, dtype=complex).tobytes())


class LineSoc(SimSoc):
    """SimSoc that announces each program start and emulates an unchanged program once."""

    _last = (None, None)

    def _emulate(self):
        self.device.new_run(self.rng)
        key = tuple(self._binprog)
        if self._last[0] != key:
            self._last = (key, super()._emulate())
        self.timelines.append(self._last[1])
        return self._last[1]


CFG = {
    "out_ch": 1,
    "out_nqz": 1,
    "ro_chs": [0],
    "out_freq": 2000.0,
    "out_gain": 30000,
    "out_gains": [4000, 8000, 12000, 16000, 20000, 24000, 28000, 32000],
    "records": 32,
    "read_blocks": 6,
    "gate_time_us": 0.02,
    "reference": None,
}
CHAIN = {"tail": (10.0, 0.012 - 0.004j), "echo": (23.0, 0.004 + 0.003j)}


@pytest.fixture(scope="module")
def soccfg():
    return fakes.FakeSocCfg()


def measure(tmp_path, soccfg, bench, seed=0, save=False, **changes):
    soc = LineSoc(bench, soccfg=soccfg, seed=seed)
    exp = LineResponse(
        path="LineResponse",
        outerFolder=str(tmp_path) + "/",
        cfg=CFG | changes,
        soc=soc,
        soccfg=soccfg,
    )
    d = exp.acquire()["data"]
    if save:
        exp.save_data(exp.data)
    return exp, d, soc


@pytest.fixture(scope="module")
def files(tmp_path_factory, soccfg):
    """The reference loop and the chain, measured and saved: (exp, data) each."""
    tmp = tmp_path_factory.mktemp("lr")
    ref = measure(tmp / "a", soccfg, LineBench(), seed=1, save=True)
    chain = LineBench(**CHAIN, loss=0.2, latency_us=0.3601)
    return ref, measure(tmp / "b", soccfg, chain, seed=2, save=True)


def near(value, truth, err, sigmas=4):
    return abs(value - truth) < sigmas * err


def check_chain(parts):
    parts = {p["kind"]: p for p in parts}
    assert set(parts) == {"tail", "echo"}
    for kind, (lag, eps) in CHAIN.items():
        p = parts[kind]
        assert near(p["lag_ns"], lag, p["lag_err"]) and p["lag_err"] < 0.8
        assert near(p["eps"], eps, p["eps_err"], 5) and p["eps_err"] < 0.1 * abs(eps)


def test_programs_keep_their_schedule(files):
    for _, _, soc in files:
        assert max(t.max_late_cycles for t in soc.timelines) == 0
        assert min(t.min_lead_cycles for t in soc.timelines) > 0
    block = soc.timelines[1].blocks[0]
    start = [p.t_us - r.t_us for p, r in zip(block.pulses, block.readouts, strict=True)]
    assert np.allclose(np.diff(start) * 430.08, 1, atol=1e-6)  # one cycle later each time
    slots = np.diff([r.t_us for r in block.readouts]) * 430.08 / 7
    assert np.allclose(slots, np.round(slots), atol=1e-6)  # same sampling phase


def test_tail_and_echo_come_back(files):
    (_, ref, _), (_, d, _) = files
    r = lr.analyze(d, ref)
    check_chain(r["chain"]["parts"])
    check_chain(r["loop"]["parts"])  # without a reference: pulse and filter are symmetric
    assert r["reference"]["parts"] == []
    assert r["chain"]["r"] > 1e-6 and r["chain"]["r_most"] < 4e-5


def test_clean_chain_is_below_55_db(files, soccfg, tmp_path):
    (_, ref, _), _ = files
    _, d, _ = measure(tmp_path, soccfg, LineBench(loss=0.3), seed=3, records=128)
    r = lr.analyze(d, ref)
    for key in ("chain", "loop"):
        assert r[key]["parts"] == []
        assert r[key]["settled_db"] < -55
        assert r[key]["r_most"] < 1e-7
        tail = [p for p in r[key]["places"] if p["kind"] == "tail" and 8 < p["lag_ns"] < 60]
        assert max(p["limit"] for p in tail) < 10 ** (-60 / 20)


def test_converter_tail_divides_out_of_the_chain_only(soccfg, tmp_path):
    own = {"own_tail": (12.0, 0.01 + 0.0j)}
    _, ref, _ = measure(tmp_path, soccfg, LineBench(**own), seed=4)
    _, d, _ = measure(tmp_path, soccfg, LineBench(**own, loss=0.25), seed=5)
    r = lr.analyze(d, ref)
    assert r["chain"]["parts"] == []
    for key in ("loop", "reference"):
        (p,) = r[key]["parts"]
        assert p["kind"] == "tail" and near(p["lag_ns"], 12, p["lag_err"])
        assert near(p["eps"], 0.01, p["eps_err"], 5)


def test_echo_of_the_reference_shows_as_a_negative_one(soccfg, tmp_path):
    echo = (23.0, 0.01 + 0.0j)
    _, ref, _ = measure(tmp_path, soccfg, LineBench(echo=echo), seed=6)
    _, d, _ = measure(tmp_path, soccfg, LineBench(), seed=7)
    r = lr.analyze(d, ref)
    assert r["loop"]["parts"] == []
    (p,) = r["chain"]["parts"]
    (q,) = r["reference"]["parts"]
    assert near(p["eps"], -0.01, p["eps_err"], 5) and near(q["eps"], 0.01, q["eps_err"], 5)


def test_leak_past_the_chain_costs_no_gate_error(soccfg, tmp_path, files):
    bench = LineBench(leak=(12.0, 0.01j), loss=0.2)
    _, d, _ = measure(tmp_path, soccfg, bench, seed=8)
    (p,) = lr.analyze(d, files[0][1])["chain"]["parts"]
    assert p["kind"] == "leak" and near(p["lag_ns"], -12, p["lag_err"]) and p["r"] == 0


@pytest.mark.parametrize("change", [{"mirrored": False}, {"clock_tone": 0.003}])
def test_conjugate_readout_and_fixed_lines_do_not_matter(soccfg, tmp_path, files, change):
    _, d, _ = measure(tmp_path, soccfg, LineBench(**CHAIN, **change), seed=9)
    check_chain(lr.analyze(d, files[0][1])["chain"]["parts"])


def test_errors_are_the_scatter(soccfg, tmp_path):
    pulls = []
    for seed in range(12):
        _, ref, _ = measure(tmp_path, soccfg, LineBench(), seed=100 + seed)
        bench = LineBench(tail=CHAIN["tail"], latency_us=0.3601)
        _, d, _ = measure(tmp_path, soccfg, bench, seed=200 + seed)
        (p,) = lr.find_parts(lr.merge(d), lr.merge(ref))["parts"]
        miss = p["eps"] - CHAIN["tail"][1]
        pulls.append([(p["lag_ns"] - 10) / p["lag_err"], miss.real / p["eps_err"]])
        pulls[-1].append(miss.imag / p["eps_err"])
    assert 0.6 < np.sqrt(np.mean(np.square(pulls))) < 1.5


def true_level(k):
    return -lr.amp_db(1 + k), np.rad2deg(np.angle(1 + k))


def test_output_and_adc_compression_are_told_apart(soccfg, tmp_path):
    out, adc = -0.0116 + 0.0087j, -0.04 + 0.02j  # 0.1 dB and 0.5 deg; ADC 0.35 dB at full scale
    benches = [LineBench(out_cubic=out, adc_cubic=adc, loss=x) for x in (1.0, 0.25)]
    d, ref = (measure(tmp_path, soccfg, b, seed=10 + i)[1] for i, b in enumerate(benches))
    both = lr.analyze(d, ref)["level"]
    db, deg = true_level(out * (32000 / 32767) ** 2)
    assert both["separated"]
    assert near(both["compression_db"][-1], db, both["compression_err"][-1])
    assert near(both["phase_deg"][-1], deg, both["phase_err"][-1])
    assert both["compression_err"][-1] < 0.02 and both["phase_err"][-1] < 0.1
    assert 0 < both["usable_gain"]["three-parameter pulse, 14 ns"] < 24000
    alone = lr.analyze(d)["level"]
    assert not alone["separated"] and alone["compression_db"][-1] > db + 0.05


def test_adc_compression_is_not_blamed_on_the_output(soccfg, tmp_path):
    benches = [LineBench(adc_cubic=-0.04 + 0.02j, loss=x) for x in (0.25, 1.0)]
    d, ref = (measure(tmp_path, soccfg, b, seed=20 + i)[1] for i, b in enumerate(benches))
    v = lr.analyze(d, ref)["level"]
    assert abs(v["compression_db"][-1]) < 4 * v["compression_err"][-1] + 1e-3
    assert abs(v["phase_deg"][-1]) < 4 * v["phase_err"][-1] + 1e-2
    assert v["adc_compression_db"] == pytest.approx(0.35 / 4, rel=0.15)  # 6 dB below full scale


def test_verdict_counts_size_and_phase_at_the_gain_played(soccfg, tmp_path, capsys):
    """An output that compresses by 0.9 dB and turns by 5 degrees: no tail, but no gate either."""
    cubic = -0.105 + 0.09j
    first = LineBench(out_cubic=cubic, loss=1.0)
    ref = measure(tmp_path / "a", soccfg, first, seed=30, save=True)[0].fname
    bench = LineBench(out_cubic=cubic, loss=0.25)
    exp, d, _ = measure(tmp_path / "b", soccfg, bench, seed=31, reference=ref)
    exp.display(exp.data)
    r, out = exp.results, capsys.readouterr().out
    assert r["loop"]["r_most"] < 1e-6 and r["level"]["play_gain"] == 30000
    db, deg = true_level(cubic * (30000 / 32767) ** 2)
    assert near(r["level"]["play_compression_db"], db, r["level"]["play_compression_err"])
    assert near(r["level"]["play_phase_deg"], deg, r["level"]["play_phase_err"])
    loop = out.split("  whole loop: ")[1].split("\n")[0]
    assert loop.startswith("NOT GOOD ENOUGH: +0.") and "play below gain" in loop
    assert d["loop_good"] == 0 and "covers tails and echoes up to 150 ns" in out

    alone, d, _ = measure(tmp_path / "c", soccfg, bench, seed=32)  # output or ADC: not known
    alone.display(alone.data)
    assert "whole loop: NO VERDICT" in capsys.readouterr().out and np.isnan(d["loop_good"])


@pytest.mark.parametrize("chain_loss", [1.0, 0.16])
def test_an_amplifier_in_the_chain_only_is_not_booked_on_the_adc(
    soccfg, tmp_path, capsys, chain_loss
):
    """0.25 dB of compression in one file, 8 dB above or below the reference in ADC level."""
    ref = measure(tmp_path / "a", soccfg, LineBench(loss=0.4), seed=40, save=True)[0].fname
    bench = LineBench(out_cubic=-0.0284, loss=chain_loss)
    exp, d, _ = measure(tmp_path / "b", soccfg, bench, seed=41, reference=ref)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert out.count("NO VERDICT: together the two files ask for") == 2 and "GOOD" not in out
    assert np.isnan(d["chain_good"]) and np.isnan(d["loop_good"])

    # the way out: the chain in both files, only the attenuator behind it changed
    ref = measure(
        tmp_path / "c", soccfg, LineBench(out_cubic=-0.0284, loss=0.4), seed=42, save=True
    )
    exp, d, _ = measure(tmp_path / "d", soccfg, bench, seed=43, reference=ref[0].fname)
    exp.display(exp.data)
    v = exp.results["level"]
    truth = true_level(-0.0284 * (30000 / 32767) ** 2)[0]
    assert v["adc_credible"] and near(v["play_compression_db"], truth, v["play_compression_err"])
    assert d["chain_good"] == 1  # beyond the 0.1 dB of the three-parameter pulse


def test_a_tail_too_long_for_the_pulse_gets_no_verdict(files, soccfg, tmp_path, capsys):
    """3 us, 2 %: it once came out as 200 ns of a tenth of that size, and as good enough."""
    (_, reference, _), _ = files
    exp, d, _ = measure(
        tmp_path, soccfg, LineBench(tail=(3000.0, 0.02 + 0.0j), loss=0.25), seed=8, save=True
    )
    r = lr.analyze(d, reference)
    slow = [p for p in r["chain"]["parts"] if lr.too_long(p)]
    assert len(slow) == 1 and r["chain"]["r_most"] < 1e-5
    good, text = lr.verdict(r["chain"]["r_most"], r["level"], True)
    assert good is None and "longer than 200 ns" in text
    assert all(t < 190 for t, _ in lr.predistortion(r["chain"]["parts"])[0])
    exp.display()
    out = capsys.readouterr().out
    assert "LONGER than this step can resolve" in out and "whole loop: NO VERDICT" in out
    assert np.isnan(d["loop_good"])


def test_verdict_sentences():
    level = {"play_compression_db": 0.01, "play_phase_deg": 0.0, "play_gain": 3e4}
    level["adc_credible"] = True
    level |= {"separated": True, "usable_gain": {"a": 0.0, "b": 8000.0}}
    both, cosines, none = ({"play_suits": np.array(s)} for s in ((1, 1), (0, 1), (0, 0)))
    good = [lr.verdict(r, level | s)[0] for s in (both, cosines, none) for r in (1e-7, 3e-6, 1e-4)]
    assert good == [2, 1, 0, 1, 1, 0, 0, 0, 0]
    assert "two-cosine pulse, 14 ns only" in lr.verdict(1e-7, level | cosines)[1]


def test_reference_has_to_match(soccfg, tmp_path, capsys):
    exp, ref, _ = measure(tmp_path, soccfg, LineBench(), seed=33, save=True, out_gain=8000)
    assert (ref["out_gain"], ref["out_ch"], ref["out_nqz"]) == (8000, 1, 1)
    bench = LineBench(loss=0.25)
    with pytest.raises(
        ValueError, match="another out_gain .8000, here 30000.: another compression"
    ):
        measure(tmp_path, soccfg, bench, reference=exp.fname)
    assert bench.run is None  # refused before anything was played
    with pytest.raises(ValueError, match="another out_nqz"):
        measure(tmp_path, soccfg, bench, reference=exp.fname, out_gain=8000, out_nqz=2)

    chain, d, _ = measure(tmp_path, soccfg, bench, reference=exp.fname, out_gain=8000, out_ch=2)
    chain.display(chain.data)
    assert "NOTE: reference from output 1, this run from output 2" in capsys.readouterr().out
    old = {k: v for k, v in ref.items() if k not in ("out_gain", "out_ch", "out_nqz")}
    remarks = lr.check_reference(d, old)
    assert len(remarks) == 3 and "the reference file does not say its out_gain" in remarks[0]


def test_level_and_scale_of_the_adc(files, soccfg, tmp_path, capsys):
    measure(tmp_path, soccfg, LineBench(loss=1.0), seed=34)
    out = capsys.readouterr().out
    assert "ADC level -6.8 dBFS" in out and "WARNING" not in out
    noise = float(out.split("\nnoise ")[1].split(" dBFS/Hz")[0])
    assert noise == pytest.approx(-149, abs=1.5)


def test_errors_per_gate_match_the_study():
    # table in section 5 of gates-1q: tolerated size at a 13 ns gate, 10 ns tail and 20 ns echo
    for error, tail, echo in ((1e-4, -23, -34), (1e-5, -33, -44), (1e-6, -43, -54)):
        assert lr.allowed_db("tail", 10, 13.2, error) == pytest.approx(tail, abs=1)
        assert lr.allowed_db("echo", 20, 13.2, error) == pytest.approx(echo, abs=1)


def test_predistortion_undoes_the_chain():
    parts = [{"kind": k, "lag_ns": v[0], "eps": v[1]} for k, v in CHAIN.items()]
    tails, echoes = lr.predistortion(parts)
    w = np.zeros(8192, dtype=complex)
    w[1000:4000] = lr.flat_top(300, 2400)
    dt = 1e3 / FS

    def respond(x, tails, echoes):
        y = x.copy()
        for t, size in tails:
            a = np.exp(-dt / t)
            y += size * lfilter([1 - a], [1, -a], x)
        for delay, size in echoes:
            y += size * np.roll(x, round(delay / dt))
        return y

    chain = [CHAIN["tail"]], [CHAIN["echo"]]
    raw = np.max(np.abs(respond(w, *chain) - w))
    left = np.max(np.abs(respond(respond(w, tails, echoes), *chain) - w))
    assert raw > 1e-2 and left < 3e-4


def test_no_signal_gives_no_result(soccfg, tmp_path, capsys):
    exp, d, _ = measure(tmp_path, soccfg, LineBench(loss=0.0))
    exp.display(exp.data)
    assert not d["ok"] and exp.results["loop"] is None
    assert "No result." in capsys.readouterr().out


@pytest.mark.parametrize(
    "change", [{"out_gain": 40000}, {"out_gains": [100, 200]}, {"ro_chs": [0, 1]}, {"records": 4}]
)
def test_bad_settings_are_refused(soccfg, tmp_path, change):
    with pytest.raises(ValueError):
        measure(tmp_path, soccfg, LineBench(), **change)


def test_run_with_a_reference_file(soccfg, tmp_path, files, capsys):
    bench = LineBench(**CHAIN, loss=0.2, latency_us=0.3601)
    soc = LineSoc(bench, soccfg=soccfg, seed=2)
    own = {
        "soc": soc,
        "soccfg": soccfg,
        "outerFolder": str(tmp_path) + "/",
        "config": {"qubit_ch": 1, "qubit_nqz": 1, "ro_chs": [0]},
    }
    ctx = Context(**dict.fromkeys(f.name for f in fields(Context)) | own)
    params = CFG | {"out_ch": None, "out_nqz": None, "reference": files[0][0].fname}
    run_line_response(ctx, params)
    text = capsys.readouterr().out
    for word in ("tail, time constant", "echo, delay", "predistortion", "ADC alone", "GOOD ENOUGH"):
        assert word in text
    (path,) = tmp_path.rglob("*.h5")
    with h5py.File(path) as f:
        d = {k: f[k][()] for k in f}
    assert list(d["chain_part_kind"].astype(str)) in (["tail", "echo"], ["echo", "tail"])
    assert d["records"].dtype == np.complex64
    check_chain(lr.analyze(d, files[0][1])["chain"]["parts"])
    with pytest.raises(ValueError, match="out_mhz"):
        lr.analyze(d, files[0][1] | {"out_mhz": 1900.0})
