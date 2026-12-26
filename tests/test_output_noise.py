"""output_noise: compiled program on the emulated tProc -> simulated loopback -> spectrum and error.

The simulated bench makes sampled waveforms (tone, phase and amplitude noise, a line, converter
noise) and passes them through the public decimation filter; it never uses the analysis formulas.
"""

import re
from dataclasses import fields

import numpy as np
import pytest
from scipy.fft import next_fast_len

from qicklab.analysis import phase_noise as pn
from qicklab.core import fakes
from qicklab.core.context import Context
from qicklab.experiments.output_noise import OutputNoise
from qicklab.runs.bench import run_output_noise
from tests.sim.device import SimSoc

FS_ADC = 2457.6  # MHz
# axis_readout_v2 fir.coe of the public firmware (openquantumhardware/qick), first half
FIR_HALF = [
    -56, -4, 13, 47, 97, 166, 252, 353, 463, 573, 674, 754, 801, 804, 753, 643, 473, 249, -20, -314,
    -611, -885, -1107, -1248, -1285, -1201, -989, -651, -206, 318, 878, 1425, 1903, 2254, 2428,
    2383, 2094, 1556, 786, -172, -1251, -2364, -3408, -4271, -4839, -5010, -4696, -3838, -2410,
    -422, 2076, 4993, 8205, 11560, 14889, 18012, 20758, 22971, 24523, 25322,
]  # fmt: skip
# reading of a full-scale tone: half of a real tone, mixer keeps 16 of 32 bits, filter drops 19 bits
FULL_SCALE = 32767 * 0.5 * (32767 / 2**16) * 2 * sum(FIR_HALF) / 2**19


def fir_response(f_mhz):
    taps = np.array(FIR_HALF + FIR_HALF[::-1], dtype=float)
    t = np.arange(len(taps)) - (len(taps) - 1) / 2
    flat = np.ravel(f_mhz)
    h = np.cos(2 * np.pi * flat[:, None] / FS_ADC * t) @ taps / taps.sum()
    return h.reshape(np.shape(f_mhz))


def colored(psd_one_sided, n, dt_s, rng, shape=()):
    """Real noise with a one-sided spectral density psd(f), f in Hz."""
    f = np.fft.rfftfreq(n, dt_s)
    amp = np.zeros_like(f)
    amp[1:] = np.sqrt(psd_one_sided(f[1:]) * n / (4 * dt_s))
    x = amp * (rng.normal(size=(*shape, len(f))) + 1j * rng.normal(size=(*shape, len(f))))
    return x, f


class LoopBench:
    """Output -> cable of delay tau -> splitter -> two ADCs with their own noise.

    own / shared: L(f) of the output's own and of the shared clock noise (linear, 1/Hz);
    additive: white noise of the output, per Hz of a full-scale tone; adc: the same for each ADC.
    band: (from, to) in MHz at the output, the additive noise is only there. line: (offset Hz, dBc)
    of a phase-modulation line. mirrored: the readout adds its frequency instead of subtracting it,
    as with tProc v1, and shows the complex conjugate. height: one-sided density of the relative
    amplitude, S_a(f) in 1/Hz.
    """

    gain_to_adc = 0.5 * FULL_SCALE / 32767  # full-scale output reads -6 dBFS
    unit = FULL_SCALE  # reading of a full-scale tone, for the noise of the ADC

    def __init__(self, own=None, shared=None, tau_us=0.005, additive=0.0, adc=10**-14.9, line=None,
                 band=None, mirrored=True, height=None):  # fmt: skip
        zero = np.zeros_like
        self.band, self.mirrored, self.height = band, mirrored, height
        self.own, self.shared = own or zero, shared or zero
        self.tau_us, self.additive, self.adc, self.line = tau_us, additive, adc, line
        self.ro_mhz, self.tone, self._block = {}, None, None
        self._h = None

    def _see(self, block):
        for p in block.pulses:
            assert p.periodic
            self.tone = p

    def _phase(self, n, dt_s, rng):
        """Phase of the received tone against the ADC clock."""
        m = next_fast_len(n, real=True)
        own, f = colored(lambda f: 2 * self.own(f), m, dt_s, rng)
        clock, _ = colored(lambda f: 2 * self.shared(f), m, dt_s, rng)
        delayed = clock * np.exp(-2j * np.pi * f * self.tau_us * 1e-6)
        phi = np.fft.irfft(own + clock - delayed, m)[:n]
        if self.line is not None:
            beta = 2 * 10 ** (self.line[1] / 20) * np.sinc(self.line[0] * dt_s)  # mean over dt_s
            t = np.arange(n) * dt_s
            phi += beta * np.sin(2 * np.pi * self.line[0] * t + rng.uniform(0, 2 * np.pi))
        return phi

    def _size(self, n, dt_s, rng):
        """Relative amplitude of the tone."""
        if self.height is None:
            return 1.0
        m = next_fast_len(n, real=True)
        return 1 + np.fft.irfft(colored(self.height, m, dt_s, rng)[0], m)[:n]

    def decimated(self, block, readout, n, dt_us, rng):
        self._see(block)
        over, skip = 4, 64
        m, dt_s = 2 * n * over, dt_us * 1e-6 / over
        ro = self.ro_mhz[readout.ro]
        if self._block is not block:  # first channel of a record: make what both share
            amp = self.tone.gain * self.gain_to_adc
            t = np.arange(m) * dt_s
            tone = amp * self._size(m, dt_s, rng) * np.exp(1j * self._phase(m, dt_s, rng))
            tone = tone * np.exp(2j * np.pi * (self.tone.freq_mhz - ro) * 1e6 * t)
            full = 32767 * self.gain_to_adc
            noise = self._white(self.additive * full**2, m, dt_s, rng)
            if self.band is not None:
                f = np.fft.fftfreq(m, dt_s) / 1e6 + ro
                noise = np.fft.ifft(np.fft.fft(noise) * ((f > self.band[0]) & (f < self.band[1])))
            self._signal = tone + noise
            self._block = block
        z = self._signal + self._white(self.adc * self.unit**2, m, dt_s, rng)
        if self._h is None or len(self._h) != m:
            self._h = fir_response(np.fft.fftfreq(m, dt_s) / 1e6)
        z = np.fft.ifft(np.fft.fft(z) * self._h)[::over][skip : skip + n]
        return self._axis(np.round(z.real) + 1j * np.round(z.imag))

    def _axis(self, z):
        return z.conj() if self.mirrored else z

    @staticmethod
    def _white(density, m, dt_s, rng):
        s = np.sqrt(density / dt_s / 2)
        return s * (rng.normal(size=m) + 1j * rng.normal(size=m))

    def shots(self, block, rng):
        self._see(block)
        window = block.readouts[0].length_us
        k = max(1, int(round(window / 0.1)))
        over = max(k, int(round(block.period_us / window * k)))
        dt_s = block.period_us * 1e-6 / over
        n = block.n * over
        phi, size = np.zeros(block.n), 1.0
        if n >= 32:
            phi = self._phase(n, dt_s, rng).reshape(block.n, over)[:, :k].mean(1)
            size = self._size(n, dt_s, rng) * np.ones(n)
            size = size.reshape(block.n, over)[:, :k].mean(1)
        z = self.tone.gain * self.gain_to_adc * size * np.exp(1j * phi)
        var = self.adc * self.unit**2 / (window * 1e-6) / 2
        shape = (block.n, len(block.readouts))
        noise = np.sqrt(var) * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
        return self._axis(z[:, None] + noise)


class LoopSoc(SimSoc):
    """SimSoc that tells the device the frequency each readout is set to."""

    def configure_readout(self, ch, ro_regs):
        self.device.ro_mhz[ch] = self.soccfg.reg2freq_adc(int(ro_regs["f_int"]), ch)
        self._record("configure_readout", ch, ro_regs)


CFG = {
    "out_ch": 1,
    "out_nqz": 1,
    "ro_chs": [0, 1],
    "out_freqs": [2000.0],
    "out_gain": 32000,
    "out_gains": [],
    "level_ro_freq": 160.0,
    "far_detuning": -100.0,
    "records": 24,
    "read_period_us": 1.0,
    "read_blocks": 8,
    "cable_delay_us": 0.005,
    "gate_time_us": 0.0132,
    "alpha_mhz": 106.0,
}


@pytest.fixture
def soccfg():
    cfg = fakes.FakeSocCfg()
    for ro in cfg["readouts"]:  # the packaged ZCU216 firmware: no decimation in the ADC tile
        ro.update(fs=FS_ADC, fs_mult=5, fdds_div=1, decimation=1)
    return cfg


def measure(tmp_path, soccfg, bench, seed=0, **changes):
    soc = LoopSoc(bench, soccfg=soccfg, seed=seed)
    exp = OutputNoise(
        path="OutputNoise",
        outerFolder=str(tmp_path) + "/",
        cfg=CFG | changes,
        soc=soc,
        soccfg=soccfg,
    )
    return exp, exp.acquire()["data"], soc


def own_noise(f):
    return 10**-13.6 + 10**-14.0 * 1e6 / f


def clock_noise(f):
    return 10**-11.0 * (1e5 / f) ** 2


# formulas ---------------------------------------------------------------------------------------


def _spec_curve(points, f_ref, f_out, flat):
    x, y = np.array(points).T
    y = y + 20 * np.log10(f_out / f_ref)

    def level(f):
        out = np.interp(np.log(f), np.log(x), y)
        out = np.where(f < x[0], y[0] - 20 * np.log10(f / x[0]), out)
        tail = np.maximum(y[-1] - 20 * np.log10(f / x[-1]), -155)
        return out if flat else np.where(f > x[-1], tail, out)

    return level


PLL = [(1e5, -126.0), (1e6, -130.7), (2.5e6, -135.8), (1e7, -147.3)]


@pytest.mark.parametrize(
    "points, f_ref, flat, f_out, gate_us, alpha, expected",
    [
        (PLL, 1e9, False, 1.45e9, 0.048, 109, 1.0873094e-07),
        (PLL, 1e9, False, 1.8e9, 0.013, 106, 1.2593457e-07),
        (PLL, 1e9, False, 2.4e9, 0.013, 146, 1.1360051e-07),
        ([(1e6, -129.9)], 3e9, True, 1.45e9, 0.048, 109, 7.643299e-07),
        ([(1e6, -129.9)], 3e9, True, 2.4e9, 0.013, 146, 7.737207e-06),
        (
            [(1e4, -89.2), (1e5, -107.2), (1e6, -119.2)],
            4.3e9,
            True,
            2.4e9,
            0.013,
            146,
            4.424729e-05,
        ),
    ],
)
def test_gate_error_reproduces_the_one_qubit_report(
    points, f_ref, flat, f_out, gate_us, alpha, expected
):
    """gates-1q commit dfbb6b2, results of its phase-noise table (fmin 1 kHz)."""
    r = pn.phase_noise_error(_spec_curve(points, f_ref, f_out, flat), gate_us, alpha)
    assert r == pytest.approx(expected, rel=5e-3)


def test_required_levels_of_the_report():
    assert pn.required_level(1e-6, 0.0132) == pytest.approx(-140.675, abs=0.01)
    assert pn.required_level(1e-5, 0.0132) == pytest.approx(-130.675, abs=0.01)
    assert pn.db(1e-5 / pn.additive_error(0.0, 0.0132)) == pytest.approx(-134.935, abs=0.01)


def test_error_of_a_line_against_a_pulse_sequence():
    """Random pi/2 sequences played with a phase that oscillates: error per gate, no filter used."""
    tau, dbc, n = 0.0132, -45.0, 24
    beta, rng = 2 * 10 ** (dbc / 20), np.random.default_rng(3)
    env = 1 - np.cos(2 * np.pi * (np.arange(n) + 0.5) / n)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]]])

    def rotate(axis, angle):
        gen = np.cos(axis)[:, None, None] * pauli[0] + np.sin(axis)[:, None, None] * pauli[1]
        return np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * gen

    gates, runs, turn = 80, 300, {"X": 0, "Y": 1, "-X": 2, "-Y": 3, "I": np.nan}
    played = [
        [g for c in rng.integers(24, size=gates) for g in pn._CLIFFORDS[c]] for _ in range(runs)
    ]
    axes = np.array([[turn[g] for g in seq[:gates]] for seq in played]) * np.pi / 2
    for f_mhz in (5.0, 40.0):
        real = ideal = np.tile(np.eye(2, dtype=complex), (runs, 1, 1))
        start = rng.uniform(0, 2 * np.pi, runs)
        for g in range(gates):
            idle, axis = np.isnan(axes[:, g]), np.nan_to_num(axes[:, g])
            for k in range(n):
                angle = np.pi / 2 * env[k] / n * ~idle[:, None, None]
                t = (g + (k + 0.5) / n) * tau
                real = rotate(axis + beta * np.sin(2 * np.pi * f_mhz * t + start), angle) @ real
                ideal = rotate(axis, angle) @ ideal
        overlap = np.abs(np.einsum("rij,rij->r", ideal.conj(), real)) / 2
        error = 2 / 3 * np.mean(1 - overlap**2) / gates
        formula = pn.line_error(f_mhz * 1e6, 10 ** (dbc / 10), 0.0, tau, 106.0)
        assert error == pytest.approx(formula, rel=0.2), f_mhz


def test_binned_weights_agree_with_the_integral():
    level = _spec_curve(PLL, 1e9, 2.4e9, False)
    spec = {"L": 10 ** (level(pn.GRID) / 10), "err": np.zeros(len(pn.GRID))}
    r = pn.gate_error(spec, spec, 0.013, 146)["r"]
    assert r == pytest.approx(1.1360051e-07, rel=0.03)


def test_records_needed():
    # one ADC floor at -146 dBc/Hz: -141 needs one average, -150 thirteen, -156 two hundred
    assert list(pn.records_needed(-146.0, np.array([-141.0, -150.0, -156.0]))) == [1, 13, 200]


# compiled program ----------------------------------------------------------------------------------


def test_tone_is_continuous_and_reads_are_equally_spaced(tmp_path, soccfg):
    _, d, soc = measure(tmp_path, soccfg, LoopBench(), records=2, read_blocks=2)
    line = soc.timelines[-1]
    assert line.max_late_cycles == 0
    assert sum(b.n for b in line.blocks) == 16000
    assert [p.periodic for p in line.blocks[0].pulses] == [True]
    assert all(not b.pulses for b in line.blocks[1:])
    assert {round(b.period_us, 9) for b in line.blocks[1:]} == {round(d["read_period_us"], 9)}
    assert d["read_period_us"] == pytest.approx(1.0, abs=0.01)
    # both readouts at the frequency of the tone: no phase ramp between grids
    tone = line.blocks[0].pulses[0].freq_mhz
    assert all(abs(f - tone) < 1e-9 for f in soc.device.ro_mhz.values())
    assert d["records"].shape == (1, 4, 2, 2, 1024) and d["reads"].shape == (1, 2, 2, 16000)


@pytest.mark.parametrize("gain", [-1, 32768])
def test_gain_out_of_range_is_refused(tmp_path, soccfg, gain):
    with pytest.raises(ValueError, match="out_gain"):
        measure(tmp_path, soccfg, LoopBench(), out_gains=[gain])


# spectra ---------------------------------------------------------------------------------------------


def test_spectrum_line_and_error_with_pulls(tmp_path, soccfg):
    """Own, shared-clock and ADC noise together: the loop value within its error, 20 seeds."""

    def seen(f):  # what the loop has to show
        return own_noise(f) + clock_noise(f) * np.abs(1 - np.exp(-2j * np.pi * f * 5e-9)) ** 2

    phase, leak = pn.error_weights(0.0132, 106.0)
    pulls_r, pulls_l, dbc = [], [], []
    for seed in range(20):
        bench = LoopBench(own=own_noise, shared=clock_noise, line=(30e6, -65.0))
        _, d, _ = measure(tmp_path, soccfg, bench, seed=seed)
        r = pn.analyze(d)[0]
        have = np.isfinite(r["pm"]["L"])
        truth = np.sum((phase + leak)[have] * seen(pn.GRID[have]))
        pulls_r.append((r["error"]["r"] - truth) / r["error"]["err"])
        # reads above 100 kHz: noise folded from the read rate adds up to 15 %, by design
        folded = (pn.GRID > 1e5) & (r["pm"]["source"] == "reads")
        assert np.all(r["pm"]["L"][folded] < 1.3 * seen(pn.GRID[folded]))
        direct = have & (r["pm"]["source"] != "interpolated") & ~folded
        pulls_l.append(((r["pm"]["L"] - seen(pn.GRID)) / r["pm"]["err"])[direct])
        dbc += [x["dbc"] for x in r["lines"] if abs(x["f_hz"] - 30e6) < 3e5]
        assert r["imaginary_bins"] <= 1
    pulls_l = np.concatenate(pulls_l)
    print(
        f"error per gate: pull mean {np.mean(pulls_r):.2f}, std {np.std(pulls_r):.2f}; "
        f"L: mean {np.mean(pulls_l):.2f}, std {np.std(pulls_l):.2f} ({len(pulls_l)} bins)"
    )
    assert len(dbc) >= 20 and np.mean(dbc) == pytest.approx(-65, abs=0.5)
    assert abs(np.mean(pulls_r)) < 0.7 and 0.6 < np.std(pulls_r) < 1.5
    assert abs(np.mean(pulls_l)) < 0.35 and 0.8 < np.std(pulls_l) < 1.5


def test_shared_clock_noise_is_bounded_not_missed(tmp_path, soccfg):
    """Clock noise far above the loop value: the bound lies above the truth at every offset."""
    bench = LoopBench(own=own_noise, shared=clock_noise)
    _, d, _ = measure(tmp_path, soccfg, bench)
    r = pn.analyze(d)[0]
    have = np.isfinite(r["bound"]) & (r["pm"]["source"] != "interpolated")
    truth = own_noise(pn.GRID) + clock_noise(pn.GRID)
    slow = have & (pn.GRID < 1e6)
    assert np.all(r["pm"]["L"][slow] < truth[slow])  # the loop alone would mislead
    assert np.mean(r["bound"][have] > truth[have]) > 0.9


def test_adc_noise_alone_gives_a_limit(tmp_path, soccfg):
    uppers, found = [], []
    for seed in range(20):
        _, d, _ = measure(tmp_path, soccfg, LoopBench(), seed=seed)
        r = pn.analyze(d)[0]
        found.append(r["error"]["r"] > 2 * r["error"]["err"])
        uppers.append(r["error"]["upper"])
        assert not r["lines"]
    floor = pn.phase_noise_error(lambda f: np.full_like(f, -146.0), 0.0132, 106.0)
    print(
        f"taken for noise {sum(found)}/20; median limit {np.median(uppers):.1e}, one ADC {floor:.1e}"
    )
    assert sum(found) <= 2
    assert np.median(uppers) < 0.5 * floor  # below what one ADC alone could state


def test_one_readout_never_claims_a_measurement(tmp_path, soccfg, capsys):
    exp, d, _ = measure(tmp_path, soccfg, LoopBench(), ro_chs=[0], records=8, read_blocks=2)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "all of them are upper limits" in out and "+-" not in out.split("ERROR PER")[1]
    assert d["gate_error_ok"][0] == 0


def test_open_loop_gives_no_result(tmp_path, soccfg, capsys):
    bench = LoopBench()
    bench.gain_to_adc = 1e-5
    exp, d, _ = measure(tmp_path, soccfg, bench, records=8, read_blocks=2)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "weak tone" in out and "no usable tone" in out and "ERROR PER" not in out
    assert np.isnan(d["gate_error_r"][0]) and d["gate_error_ok"][0] == 0


def test_noise_that_stays_with_the_tone_off(tmp_path, soccfg):
    """White noise added by the output at any gain is told apart from noise that scales."""
    bench = LoopBench(own=lambda f: np.full_like(f, 10**-14.0), additive=10**-14.2)
    _, d, _ = measure(tmp_path, soccfg, bench, records=64, read_blocks=0, out_gains=[8000, 16000])
    r = pn.analyze(d)[0]
    additive = 10**-14.2 * (32767 / 32000) ** 2
    assert abs(float(r["additive"]["L"]) - additive) < 4 * float(r["additive"]["err"])
    g = r["gain"]
    print({k: np.round(pn.db(g[k]), 1) for k in ("additive", "scaled")})
    assert abs(g["additive"] - additive) < 4 * g["additive_err"]
    assert abs(g["scaled"] - 10**-14.0) < 4 * g["scaled_err"]
    assert np.all(np.abs(g["compression_db"]) < 0.01)


@pytest.mark.parametrize("mirrored", [True, False])
def test_both_signs_of_the_readout_axis(tmp_path, soccfg, capsys, mirrored):
    """Noise of the output between 1860 and 1920 MHz stays there; the tone is at 2000 MHz."""
    bench = LoopBench(additive=10**-13.0, band=(1860, 1920), mirrored=mirrored)
    more = {"records": 48, "read_blocks": 2, "out_gains": [16000]}
    exp, d, _ = measure(tmp_path, soccfg, bench, **more)
    exp.display(exp.data)
    text = {True: "f_ro - f, mirrored, as tProc v1 does", False: "f - f_ro, not mirrored"}
    assert text[mirrored] in capsys.readouterr().out
    r = exp.results[0]
    assert r["sign"] == d["sign"][0] == (-1 if mirrored else 1)
    ssb = r["ssb"]["L"]
    inside, outside = np.argmin(np.abs(pn.GRID - 112e6)), np.argmin(np.abs(pn.GRID - 178e6))
    assert ssb[inside] == pytest.approx(10**-13.0 * (32767 / 32000) ** 2, rel=0.1)
    assert ssb[outside] < 0.02 * ssb[inside]
    assert np.all(np.abs(r["gain"]["compression_db"]) < 0.01) and not r["lines"]


def test_a_tone_on_neither_side_gives_no_result(tmp_path, soccfg, capsys):
    class Deaf(LoopBench):  # the detuned readout does not see the tone
        def decimated(self, block, readout, n, dt_us, rng):
            z = super().decimated(block, readout, n, dt_us, rng)
            detuned = abs(self.ro_mhz[readout.ro] - self.tone.freq_mhz) > 1
            return np.round(rng.normal(0, 2, n) + 1j * rng.normal(0, 2, n)) if detuned else z

    exp, d, _ = measure(tmp_path, soccfg, Deaf(), records=8, read_blocks=2)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "does not show the tone where it has to be. No result." in out and "ERROR PER" not in out
    assert np.isnan(d["gate_error_most"][0])


def test_adc_scale_is_derived_and_checked_with_the_noise(tmp_path, soccfg, capsys):
    assert pn.ADC_FULL_SCALE == pytest.approx(FULL_SCALE, rel=1e-9)
    few = {"records": 8, "read_blocks": 2}
    exp, d, _ = measure(tmp_path, soccfg, LoopBench(), **few)
    exp.display(exp.data)
    assert d["level_dbfs"][0] == pytest.approx([-6.23, -6.23], abs=0.05)
    assert d["adc_floor_dbfs"][0] == pytest.approx(-149, abs=0.6)
    assert "WARNING" not in capsys.readouterr().out
    bench = LoopBench()  # a board on which full scale reads 32767 after all
    bench.unit, bench.gain_to_adc = 32767, 0.5
    exp, d, _ = measure(tmp_path, soccfg, bench, **few)
    early = capsys.readouterr().out  # while the attenuation can still be changed
    exp.display(exp.data)
    for out in (early, capsys.readouterr().out):
        assert "scale of the ADC level is wrong" in out and "18 dB below" in out


def test_headline_holds_with_shared_clock_noise(tmp_path, soccfg, capsys):
    """Clock noise the loop hides: the loop value is below the truth, the headline above it."""

    def clock(f):
        return 10**-12.6 / (1 + (f / 5e6) ** 2)

    bench = LoopBench(shared=clock, tau_us=0.0035)
    exp, d, _ = measure(tmp_path, soccfg, bench, records=128, cable_delay_us=0.0035)
    exp.display(exp.data)
    truth = pn.phase_noise_error(lambda f: pn.db(clock(f)), 0.0132, 106.0)
    assert d["gate_error_upper"][0] < truth < d["gate_error_most"][0] < 5 * truth
    out = capsys.readouterr().out
    assert "1e-06: NOT settled, decided by" in out and "1e-05: settled" in out
    offsets, _, _ = pn.deciding(exp.results[0]["most"], [], 1e-6)
    assert 5e5 < offsets[0][0] and offsets[-1][1] < 4e7  # where this loop hides the clock


def test_headline_counts_lines(tmp_path, soccfg, capsys):
    """-50 dBc at 40 MHz costs 8e-6: 6e-6 from the axis of the pulses, 2e-6 leak."""
    bench = LoopBench(line=(40e6, -50.0), tau_us=0.0035)
    exp, d, _ = measure(tmp_path, soccfg, bench, records=64, cable_delay_us=0.0035)
    exp.display(exp.data)
    cost = pn.line_error(40e6, 1e-5, 1e-5, 0.0132, 106.0)
    assert cost == pytest.approx(8.1e-6, rel=0.05)
    assert cost < d["gate_error_most_lines"][0] < 2 * cost  # 1/transfer at 40 MHz is 1.6 at most
    assert "1e-06: NOT settled, decided by the line at 39.9 MHz" in capsys.readouterr().out


def test_headline_counts_added_noise_for_a_shaped_pulse(tmp_path, soccfg):
    bench = LoopBench(additive=10**-14.0, tau_us=0.0035)
    more = {"records": 64, "read_blocks": 2, "cable_delay_us": 0.0035, "out_gains": [8000, 16000]}
    exp, d, _ = measure(tmp_path, soccfg, bench, **more)
    exp.display(exp.data)
    tone = 10**-14.0 * (32767 / 32000) ** 2
    shaped = 2.5 * 4 * tone * (np.pi / 13.2e-9) ** 2 * 13.2e-9 / 6
    assert d["gate_error_additive_r"][0] == pytest.approx(shaped / 4, rel=0.1)
    assert shaped < d["gate_error_most_additive"][0] < 1.2 * shaped < d["gate_error_most"][0]


def test_baseband_tone_answers_another_question(tmp_path, soccfg, capsys):
    base = {"out_freqs": [50.0], "far_detuning": 100.0, "records": 8, "read_blocks": 2}
    exp, d, _ = measure(tmp_path, soccfg, LoopBench(), **base)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "--- 50.0 MHz ---" in out and "height of a flux pulse" in out and "ERROR PER" not in out
    assert np.isnan(d["gate_error_most"][0]) and d["gate_error_ok"][0] == 0


BASEBAND = {"out_freqs": [50.0], "far_detuning": 100.0, "records": 24, "read_blocks": 8}


def _hump(f):
    """0.3 % rms from 375 to 825 kHz: between the reads and the decimated records.

    The edges lie between the lines of the simulated record, 150 kHz apart."""
    return 9e-6 / 4.5e5 * ((f > 3.75e5) & (f < 8.25e5))


def test_height_noise_between_the_bands_is_not_lost(tmp_path, soccfg, capsys):
    """The spectrum has no value there, the rms has: 8 seeds."""
    found, pulls, change = [], [], BASEBAND | {"records": 128, "read_blocks": 2}
    for seed in range(8):
        exp, d, _ = measure(tmp_path, soccfg, LoopBench(height=_hump), seed=seed, **change)
        ms, err, lo, hi = pn.analyze(d)[0]["height"][-1]
        assert lo == pytest.approx(3e5, rel=0.01) and hi == 10e6
        found.append(ms)
        # a record of 3.33 us loses what follows its mean: sinc^2(f T), 2 % of this noise
        pulls.append((ms - 0.98 * 9e-6) / err)
    print(f"{np.mean(found):.3g} for 9e-6; pull mean {np.mean(pulls):.2f}, std {np.std(pulls):.2f}")
    assert np.mean(found) == pytest.approx(0.98 * 9e-6, rel=0.06)
    assert abs(np.mean(pulls)) < 1.1 and np.std(pulls) < 1.6
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "ABOVE the target" in out and "noise_baseband_slow" in out
    assert "no spectrum there" in out
    table = out.split("amplitude noise by offset")[1]
    offsets = [line.split()[:2] for line in table.splitlines() if "nPhi0/rtHz" in line]
    assert ["1.78", "kHz"] in offsets and ["562", "kHz"] not in offsets


def test_white_noise_above_10_mhz_does_not_count_for_the_height(tmp_path, soccfg, capsys):
    """-150 dBc/Hz up to 110 MHz: 0.047 % rms in all, 0.014 % below 10 MHz, where the study judges it."""
    bench = LoopBench(height=lambda f: 2e-15 * (f < 110e6))
    exp, d, _ = measure(tmp_path, soccfg, bench, **BASEBAND | {"records": 128})
    ms, err, _, hi = pn.analyze(d)[0]["height"][-1]
    assert hi == 10e6 and abs(ms - 2e-15 * 9.9e6) < 4 * err and err < 6e-9
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "ABOVE the target" not in out and "stops at the baluns" in out


@pytest.mark.parametrize("floor", [0.0, 3.3])
def test_mean_density_of_the_height_noise(tmp_path, soccfg, capsys, floor):
    """A white floor at the mark of the two-qubit study comes back; without one the limit is below 1.7."""
    level = (floor * 1e-9 / 0.20) ** 2
    bench = LoopBench(height=lambda f: level * np.ones_like(f))
    exp, _, _ = measure(tmp_path, soccfg, bench, **BASEBAND | {"records": 256})
    exp.display(exp.data)
    line = re.search(
        r"MEAN DENSITY 1 to 110 MHz: (?:([\d.]+), )?at most ([\d.]+)", capsys.readouterr().out
    )
    value, most = line.groups()
    if floor:
        assert abs(float(value) - floor) < 0.4 and floor - 0.2 < float(most) < 4.1
    else:
        assert value is None and float(most) < 1.7


def test_slow_reads_reach_below_one_hertz(tmp_path, soccfg, capsys):
    change = BASEBAND | {"records": 8, "read_blocks": 2, "read_period_us": 100.0}
    exp, d, _ = measure(
        tmp_path, soccfg, LoopBench(height=lambda f: 2.5e-7 / 1e3 * (f < 1e3)), **change
    )
    ms, err, lo, hi = pn.analyze(d)[0]["height"][0]
    assert lo < 0.7 and 4.3e3 < hi < 4.5e3
    assert ms == pytest.approx(2.5e-7, rel=0.12)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "ABOVE the target" in out and "noise_baseband_slow" not in out


def test_slow_height_noise_and_a_steady_output(tmp_path, soccfg, capsys):
    """0.05 % rms below 100 kHz comes back from the reads; a steady output meets the target."""
    truth = 2.5e-7 * np.mean(np.sinc(np.linspace(0, 1e5, 200) * 0.9e-6) ** 2)  # window of a read
    pulls, change = [], BASEBAND | {"records": 2, "read_blocks": 16}
    for seed in range(8):
        bench = LoopBench(height=lambda f: 2.5e-7 / 1e5 * (f < 1e5))
        _, d, _ = measure(tmp_path, soccfg, bench, seed=seed, **change)
        ms, err, lo, hi = pn.analyze(d)[0]["height"][0]
        assert lo < 63 and 4.8e5 < hi < 5e5
        pulls.append((ms - truth) / err)
    print(f"slow height noise: pull mean {np.mean(pulls):.2f}, std {np.std(pulls):.2f}")
    assert abs(np.mean(pulls)) < 1.1 and np.std(pulls) < 1.6
    capsys.readouterr()
    exp, d, _ = measure(tmp_path, soccfg, LoopBench(), **BASEBAND | {"records": 128})
    exp.display(exp.data)
    assert "below the target at these offsets" in capsys.readouterr().out
    assert d["height_ms"].shape == (1, 2)


def test_target_of_a_held_level(tmp_path, soccfg, capsys):
    """6 nPhi0/rtHz for 0.20 Phi0 full scale is 147 dB Hz."""
    exp, _, _ = measure(tmp_path, soccfg, LoopBench(), out_freqs=[0], records=8)
    exp.display(exp.data)
    assert "is -147 dBc/Hz here" in capsys.readouterr().out


def test_error_against_carrier(tmp_path, soccfg, capsys):
    """The same own noise at both carriers: the f^2 column disagrees, as it has to."""
    freqs = {"out_freqs": [1500.0, 2000.0], "read_blocks": 0, "records": 48}
    exp, d, _ = measure(tmp_path, soccfg, LoopBench(own=own_noise), **freqs)
    exp.display(exp.data)
    assert "scaled as f^2 from 2000 MHz" in capsys.readouterr().out
    r, err, scaled = d["gate_error_r"], d["gate_error_err"], d["gate_error_if_timing"]
    assert abs(r[0] - r[1]) < 4 * np.hypot(*err)
    assert scaled[1] == pytest.approx(r[1], rel=1e-6)
    assert scaled[0] == pytest.approx(r[1] * 0.75**2, rel=1e-6)
    assert abs(scaled[0] - r[0]) > 5 * err[0]


def test_held_level(tmp_path, soccfg):
    bench = LoopBench(additive=10**-13.8)
    exp, d, _ = measure(tmp_path, soccfg, bench, out_freqs=[0], records=64)
    exp.display(exp.data)
    r = exp.results[0]
    f = pn.GRID[np.isfinite(r["held"]["L"])]
    assert f.min() < 70e6 and f.max() > 240e6
    ok = np.isfinite(r["held"]["L"])
    truth = 10**-13.8 * (32767 / 32000) ** 2
    pull = (r["held"]["L"][ok] - truth) / r["held"]["err"][ok]
    assert np.abs(pull).max() < 4.5


@pytest.mark.parametrize("mirrored", [True, False])
def test_held_level_noise_stays_at_its_frequency(tmp_path, soccfg, capsys, mirrored):
    bench = LoopBench(additive=10**-13.0, band=(60, 90), mirrored=mirrored)
    exp, d, _ = measure(tmp_path, soccfg, bench, out_freqs=[0], records=64)
    exp.display(exp.data)
    L = exp.results[0]["held"]["L"]
    at = {f: L[np.argmin(np.abs(pn.GRID - f * 1e6))] for f in (70.8, 224.0)}
    assert at[70.8] == pytest.approx(10**-13.0 * (32767 / 32000) ** 2, rel=0.1)
    assert at[224.0] < 0.05 * at[70.8]
    assert ("not mirrored" in capsys.readouterr().out) != mirrored
    # a file from before the extra capture: said, not guessed
    old = {k: v for k, v in exp.data["data"].items() if not k.startswith("side_")}
    exp.display({"config": exp.cfg, "data": old})
    assert "may really be 320 MHz - f" in capsys.readouterr().out


# files ------------------------------------------------------------------------------------------------


def test_trace_reader_and_stitching(tmp_path):
    path = tmp_path / "trace.csv"
    f = np.geomspace(100, 3e7, 200)
    body = "\n".join(f"{a:.4e};{-100 - 10 * np.log10(a / 100):.2f}" for a in f)
    path.write_text("Analyzer X\nDate;24.12.\n! Offset [Hz];PN [dBc/Hz]\n" + body + "\n\nEnd\n")
    freq, level = pn.read_trace(path)
    assert len(freq) == 200 and level[0] == pytest.approx(-100)
    loop = pn.empty()
    loop["L"][30:85], loop["err"][30:85] = 1e-14, 1e-15
    spec = pn.stitch([("analyzer", pn.trace_spec(freq, level)), ("loop", loop)])
    assert set(spec["source"][pn.GRID < 2e7]) <= {"analyzer", ""}
    assert spec["source"][80] == "loop" and np.isnan(spec["L"][86])
    path.write_text("offset,level\n1000,-90\n2000,not measured\n")
    with pytest.raises(ValueError, match="fewer than two"):
        pn.read_trace(path)


def test_saved_file_can_be_analyzed_again_with_a_trace(tmp_path, soccfg, capsys):
    import h5py

    exp, _, _ = measure(tmp_path, soccfg, LoopBench(own=own_noise), records=8, read_blocks=2)
    exp.display(exp.data)
    exp.save_data(exp.data)
    exp.save_config()
    assert "settled by the loop" in capsys.readouterr().out
    trace = tmp_path / "t.csv"
    trace.write_text("offset_hz,dbc\n1e3,-120\n1e6,-150\n")
    with h5py.File(exp.fname) as f:
        assert f["records"].dtype == np.complex64
        d = {k: f[k][()] for k in f}
    before = pn.analyze(d)[0]
    after = pn.analyze(d, analyzer={2000.0: trace})[0]
    assert before["error"]["r"] == pytest.approx(exp.data["data"]["gate_error_r"][0])
    k = np.argmin(np.abs(pn.GRID - 1e5))
    assert after["pm"]["source"][k] == "analyzer"
    assert pn.db(after["bound"][k]) == pytest.approx(-140, abs=0.5)
    pn.write_csv(tmp_path / "out.csv", after["pm"])
    assert (tmp_path / "out.csv").read_text().count("analyzer") > 20


def test_stopped_run_keeps_every_finished_frequency(tmp_path, soccfg, capsys):
    import h5py

    class Stopped(LoopBench):
        def decimated(self, block, readout, n, dt_us, rng):
            z = super().decimated(block, readout, n, dt_us, rng)
            if self.tone.freq_mhz > 2100:
                raise KeyboardInterrupt
            return z

    few = {"out_freqs": [1500.0, 2000.0, 2350.0], "records": 8, "read_blocks": 2}
    exp, d, soc = measure(tmp_path, soccfg, Stopped(own=own_noise), **few)
    assert "2 of 3 output frequencies are complete" in capsys.readouterr().out
    with h5py.File(exp.fname) as f:  # before display or save_data
        saved = {k: f[k][()] for k in f}
        assert "config" in f.attrs
    assert saved["records"].shape[0] == saved["reads"].shape[0] == len(saved["out_mhz"]) == 2
    before = [r["error"]["r"] for r in pn.analyze(saved)]
    exp.display(exp.data)
    exp.save_data(exp.data)
    with h5py.File(exp.fname) as f:
        after = pn.analyze({k: f[k][()] for k in f})
        assert f["records"].dtype == np.complex64 and len(f["gate_error_most"]) == 2
    assert before == pytest.approx([r["error"]["r"] for r in after])
    with pytest.raises(KeyboardInterrupt):  # nothing complete: nothing to keep
        measure(tmp_path, soccfg, Stopped(), out_freqs=[2350.0], records=8, read_blocks=2)


def test_run_functions_take_channels_from_the_board(tmp_path, soccfg):
    """run_output_noise with a context: None falls back to the board's wiring."""
    board = {"qubit_ch": 1, "qubit_nqz": 1, "ro_chs": [0], "unrelated": 5}
    soc = LoopSoc(LoopBench(own=own_noise), soccfg=soccfg)
    own = {"config": board, "soc": soc, "soccfg": soccfg, "outerFolder": str(tmp_path) + "/"}
    ctx = Context(**dict.fromkeys(f.name for f in fields(Context)) | own)
    few = {"out_ch": None, "out_nqz": None, "ro_chs": None, "records": 4, "read_blocks": 2}
    data = run_output_noise(ctx, CFG | few)
    assert data["config"]["out_ch"] == 1 and data["config"]["ro_chs"] == [0]
    assert data["data"]["records"].shape[3] == 1
    assert len(list(tmp_path.rglob("*_data.h5"))) == 1 and board["ro_chs"] == [0]
