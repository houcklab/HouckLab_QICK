"""parity_recovery: the compiled program on the emulated tProc, a simulated detector, the analysis.

The device sees only what is played. Quasiparticles follow x' = -a x - r x^2, stepped in time; a
tone breaks pairs only near the injection frequency and above a power threshold; the parity flips
between and during the reads. All numbers are made up.
"""

import copy
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import norm

from qicklab.analysis.parity_recovery import (
    ARMS,
    _Pairs,
    analyze_parity_recovery,
    assign_blobs,
    disturbed_reads,
)
from qicklab.core import fakes
from qicklab.core.limits import FirmwareLimitError, check_program
from qicklab.experiments.parity_recovery import (
    MAX_PULSE_CYCLES,
    ParityRecovery,
    ParityRecoveryProgram,
)
from qicklab.hardware.board import BaseConfig
from qicklab.runs.parity_studies import run_parity_recovery
from tests.sim.device import SimSoc
from tests.test_tproc_emulator import emulate

READ_FREQ = 7095.4
PARAMS = dict(
    shots=1500, relax_delay=4000.0, read_length=4.0, read_period=5.0, n_reads=80, n_pre_reads=3,
    inject_freq=None, inject_gain=30000, inject_length=20.0, inject_delay=0.5, inject_pin=1,
    far_detuning=-60.0, plot_disp=False,
)  # fmt: skip


def base_cfg(**overrides):
    cfg = copy.deepcopy(BaseConfig)
    cfg.update(readout_length=4.0, adc_trig_offset=0.3, pulse_freq=READ_FREQ, pulse_gain=1500)
    cfg.update(relax_delay=4000.0, shots=10, res_phase=0)
    cfg.update(overrides)
    return cfg


def program_cfg(**overrides):
    cfg = base_cfg(length=4.3, inject_freq=READ_FREQ, inject_far_freq=READ_FREQ - 60)
    cfg.update({k: v for k, v in PARAMS.items() if k.startswith(("inject_", "n_", "read_period"))
                and v is not None})  # fmt: skip
    cfg.update(overrides)
    return cfg


class Detector:
    """A parity detector in a box: quasiparticles, parity telegraph, two I/Q blobs."""

    def __init__(self, a_hz=1e4, amplitude_hz=1e4, b_hz=0.0, steady_hz=200.0, separation=5.0,
                 flip_per_read=0.0, ring_us=0.0, level1=0.0, t1_us=60.0, f_inject=READ_FREQ,
                 hidden=(0.0, 0.0, 0.0)):  # fmt: skip
        self.a, self.amplitude, self.b, self.steady = a_hz, amplitude_hz, b_hz, steady_hz
        self.half, self.flip, self.f_inject = separation / 2, flip_per_read, f_inject
        self.ring_us, self.level1, self.t1_us = ring_us, level1, t1_us
        self.fh, self.k_bh, self.k_hb = hidden  # share, rates 1/s; parity 1 seen as blob 0

    def _rate(self, block, times):
        """Switching rate at `times` (us): the density is stepped through the shot."""
        strong = [p for p in block.pulses if p.gain > 10000]
        kicks = {p.end_us: p.is_near(self.f_inject, 6881.28, 5.0) for p in strong}
        x, t, out = 0.0, 0.0, np.empty(len(times))
        ends = sorted(kicks)
        for k, target in enumerate(times):
            while t < target:
                stop = min([target] + [e for e in ends if e > t])
                n = max(int(np.ceil((stop - t) / 0.25)), 1) if x > 1e-9 else 1
                h = (stop - t) / n * 1e-6
                for _ in range(min(n, 4000)):  # midpoint rule
                    mid = x - 0.5 * h * (self.a * x + self.b * x * x)
                    x = max(x - h * (self.a * mid + self.b * mid * mid), 0.0)
                t = stop
                if t in kicks and kicks[t]:
                    x = 1.0
            out[k] = self.steady + self.amplitude * x
        return out

    def shots(self, block, rng):
        n, sub = block.n, 6
        parity = rng.integers(0, 2, n).astype(bool)
        excited, hid = np.zeros(n, bool), np.zeros(n, bool)
        grid = np.concatenate([r.t_us + r.length_us * (np.arange(sub) + 0.5) / sub
                               for r in block.readouts])  # fmt: skip
        rate = self._rate(block, grid)
        kicks = sorted(p.end_us for p in block.pulses if p.gain > 10000)
        out = np.empty((n, len(block.readouts)), complex)
        t_last, rate_last = 0.0, self.steady
        for k in range(len(block.readouts)):
            signal = np.zeros(n)
            for s in range(sub):
                t, now = grid[k * sub + s], rate[k * sub + s]
                gap = (t - t_last) * 1e-6
                turns = 0.5 * (rate_last + now) * gap  # mean rate of the interval
                kicked = [e for e in kicks if t_last < e <= t]
                if kicked:  # the interval holds the end of a pulse: count from there
                    turns = now * (t - kicked[-1]) * 1e-6
                    excited |= rng.random(n) < self.level1
                steps = max(1, int(np.ceil(10 * (self.k_bh + self.k_hb) * gap)))
                for _ in range(steps):
                    switched = rng.random(n) < 0.5 * (1 - np.exp(-2 * turns / steps))
                    parity ^= switched
                    exchange = rng.random(n) < np.where(hid, self.k_hb, self.k_bh) * gap / steps
                    hid = parity & np.where(switched, rng.random(n) < self.fh, hid ^ exchange)
                excited &= rng.random(n) > 1 - np.exp(-(t - t_last) / self.t1_us)
                signal += (2 * ((parity & ~hid) ^ excited) - 1) / sub
                t_last, rate_last = t, now
            z = self.half * signal + (0.3j + rng.normal(size=n) + 1j * rng.normal(size=n))
            if self.ring_us:
                z += sum(3j * np.exp(-(grid[k * sub] - e) / self.ring_us)
                         for e in kicks if e < grid[k * sub])  # fmt: skip
            out[:, k] = z * np.exp(0.7j)
            parity ^= rng.random(n) < self.flip
        return out


def measure(tmp_path, device, seed=1, **params):
    """The run function on a simulated board: (saved data, last timeline)."""
    soc = SimSoc(device, seed=seed)
    ctx = SimpleNamespace(
        soc=soc,
        soccfg=soc.soccfg,
        outerFolder=f"{tmp_path}/",
        working_config=lambda overrides: base_cfg(**overrides),
    )
    return run_parity_recovery(ctx, PARAMS | params)["data"], soc.timelines[-1]


@pytest.mark.parametrize("variant", fakes.VARIANTS)
def test_the_arms_differ_only_in_the_tone(variant):
    soccfg = fakes.FakeSocCfg(variant)
    fs = soccfg["gens"][0]["fs"]
    prog = ParityRecoveryProgram(soccfg, program_cfg())
    line = emulate(prog, soccfg)
    assert line.max_late_cycles == 0 and line.min_lead_cycles > 50
    block = line.blocks[-1]
    assert sum(b.n for b in line.blocks) == 10
    assert block.period_us == pytest.approx(prog.shot_us(), abs=1e-6)
    assert len(block.readouts) == 3 * 83
    strong = [p for p in block.pulses if p.length_us > 15]
    assert [p.gain for p in strong] == [30000, 30000, 0]
    for pulse, freq in zip(strong, (READ_FREQ, READ_FREQ - 60, READ_FREQ)):
        assert pulse.is_near(freq, fs, 0.01)
    assert [p.t_us for p in block.pins] == pytest.approx([p.t_us for p in strong], abs=1e-6)
    per_arm = [block.readouts[k * 83 : (k + 1) * 83] for k in range(3)]
    for reads, pulse in zip(per_arm, strong):
        centers = np.array([r.t_us + r.length_us / 2 for r in reads]) - pulse.end_us
        assert np.allclose(centers, prog.read_centers_us(), atol=1e-6)
        tones = [p for p in block.pulses if p.gain == 1500]
        assert all(any(p.t_us <= r.t_us and r.t_us + r.length_us <= p.end_us + 1e-9 for p in tones)
                   for r in reads)  # fmt: skip


def test_limits_of_the_program(tmp_path):
    soccfg = fakes.FakeSocCfg()
    longest = MAX_PULSE_CYCLES / 430.08
    prog = ParityRecoveryProgram(soccfg, program_cfg(inject_length=longest, inject_gain=32767))
    pulse = max(emulate(prog, soccfg).blocks[-1].pulses, key=lambda p: p.length_us)
    assert pulse.length_us == pytest.approx(152.4, abs=0.1) and pulse.gain == 32767
    for bad, message in (
        ({"inject_length": longest + 1}, "at most 152"),
        ({"inject_gain": 32768}, "inject_gain"),
        ({"read_period": 4.2}, "shorter than one read"),
        ({"inject_far_freq": 5000.0}, "Nyquist"),
    ):
        with pytest.raises(ValueError, match=message):
            ParityRecoveryProgram(soccfg, program_cfg(**bad))
    assert check_program(ParityRecoveryProgram(soccfg, program_cfg(n_reads=440))) <= 8192
    with pytest.raises(FirmwareLimitError, match="lower n_reads"):
        ParityRecovery(
            cfg=program_cfg(n_reads=460), soccfg=soccfg, path="x", outerFolder=f"{tmp_path}/"
        ).acquire()


def test_a_known_recovery_comes_back(tmp_path):
    """Reads that flip the state (1 % each) and the steady switching must not enter the excess."""
    d, _ = measure(tmp_path, Detector(a_hz=1.2e4, amplitude_hz=1.5e4, flip_per_read=0.01))
    assert d["detected"] and d["verdict"] != "recombination" and d["warnings"] == ""
    assert d["fit_p"] > 1e-3 and d["delta_chi2"] < 5
    assert abs(d["a_hz"] - 1.2e4) < 3.5 * d["a_err_hz"] and d["a_err_hz"] < 0.08 * 1.2e4
    assert abs(d["amplitude_hz"] - 1.5e4) < 3.5 * d["amplitude_err_hz"]
    assert abs(d["far_z"]) < 3.5
    assert d["shots_i"].shape == (3, 1500, 83)


def test_recombination_is_told_from_trapping(tmp_path):
    d, _ = measure(tmp_path, Detector(a_hz=3e3, amplitude_hz=3e4, b_hz=5e4), seed=2)
    assert d["verdict"] == "recombination" and d["fit_p"] > 1e-3
    assert abs(np.log(d["b_hz"] / 5e4)) < 0.5


def test_a_hidden_state_does_not_pass_for_a_slow_recovery(tmp_path, capsys):
    """fH 0.757: with a long dwell the recovery is the right one; with a dwell near 1/a the two
    blobs disagree, and the switches out of the blob without the hidden state give it."""
    slow = Detector(a_hz=1.2e4, amplitude_hz=1.5e4, hidden=(0.757, 345.0, 400.0))
    d, _ = measure(tmp_path / "slow", slow, seed=7, shots=4000)
    assert d["verdict"] in ("single", "undecided")
    assert abs(d["a_hz"] - 1.2e4) < 3.5 * d["a_err_hz"] and d["a_err_hz"] < 0.1 * 1.2e4
    fast = Detector(a_hz=1.2e4, amplitude_hz=1.5e4, hidden=(0.757, 345.0, 1.2e4))
    d, _ = measure(tmp_path / "fast", fast, seed=8, shots=4000)
    assert d["verdict"] == "unequal" and np.isnan(d["a_hz"]) and "hidden" in d["warnings"]
    b = np.argmax(((d["blobs_i"] + 1j * d["blobs_q"]) * np.exp(-0.7j)).real)  # parity 1
    assert abs(d["a_blob_hz"][b] - 1.2e4) < 3.5 * d["a_blob_err_hz"][b]
    assert d["a_blob_hz"][1 - b] < 0.7 * 1.2e4
    assert capsys.readouterr().out.count("recovery rate out of the blob") == 2


def test_no_quasiparticles_gives_a_limit(tmp_path):
    d, _ = measure(tmp_path, Detector(amplitude_hz=0.0, flip_per_read=0.01), seed=3)
    assert d["ok"] and not d["detected"] and np.isnan(d["a_hz"])
    # 80 pairs with 0.004 switches of noise each give 0.036 in all, doubled by the steady rate that has
    # to be known as well, times 1.64: 0.12 for a recovery as long as the record, more on an upswing
    assert 0.05 < d["limit_switches"] < 0.4
    # the flips of the reads look like a steady rate: 1 % per 5 us read is 2000 /s
    assert d["background_hz"] == pytest.approx(2200, rel=0.05)


def test_disturbed_reads_are_left_out(tmp_path):
    """A resonator that rings for a few reads moves both blobs, on the far pulse as well."""
    d, _ = measure(tmp_path, Detector(a_hz=1.2e4, amplitude_hz=1.5e4, ring_us=4.0), seed=4)
    assert 2 <= d["n_skipped"] <= 7
    assert abs(d["a_hz"] - 1.2e4) < 3.5 * d["a_err_hz"]


def test_a_level_1_population_is_not_taken_for_switching(tmp_path):
    d, _ = measure(tmp_path, Detector(amplitude_hz=0.0, level1=0.3, t1_us=60.0), seed=5)
    assert d["verdict"] == "unclear" and "level 1" in d["reason"] and np.isnan(d["a_hz"])


def telegraph(seed, shots=2000, n_reads=80, steady=(200.0, 200.0), excess=(0.0, 0.0), a_hz=1e4,
              at_once=0.0, contrast=0.0, tail_us=50.0, separation=5.0):  # fmt: skip
    """Reads of a parity with rates of its own for each direction (0 to 1, 1 to 0), straight to the
    analysis. at_once: switches during the pulse; contrast: loss of blob distance right after it,
    which decays in tail_us; both in the resonant arm only."""
    rng, steady, excess = np.random.default_rng(seed), np.array(steady), np.array(excess)
    t = np.append(np.arange(-3, 0) * 5.0 - 20, 0.5 + np.arange(n_reads) * 5.0) + 2.3
    left = np.where(t > 0, np.exp(-a_hz * 1e-6 * t), 1.0)
    out = {}
    for arm in ARMS:
        on = arm == "on"
        parity = rng.random(shots) < steady[0] / steady.sum()
        z = rng.normal(size=(shots, t.size)) + 1j * rng.normal(size=(shots, t.size))
        for k in range(t.size):
            if k:
                turns = steady * (t[k] - t[k - 1]) * 1e-6
                turns = turns + on * (excess * (left[k - 1] - left[k]) / a_hz + at_once * (k == 3))
                flip = (turns / turns.sum())[parity.astype(int)] * -np.expm1(-turns.sum())
                parity = parity ^ (rng.random(shots) < flip)
            loss = contrast * np.exp(-t[k] / tail_us) if on and t[k] > 0 else 0.0
            z[:, k] += separation * (1 - loss) * (parity - 0.5)
        out[arm] = z
    return out, t


def test_switches_during_the_pulse_are_counted(capsys):
    """One switch per pulse before the first read, none later: not "at most 0.06 per pulse"."""
    r = analyze_parity_recovery(*telegraph(1, at_once=1.0), 3)
    assert r["verdict"] == "pulse" and not r["detected"] and not r["far_pulse_seen"]
    assert r["pulse_lo"] < 1.0 < r["pulse_hi"] and r["pulse_hi"] - r["pulse_lo"] < 0.5
    assert r["limit_switches"] < 0.5
    ParityRecovery._report(r)
    text = capsys.readouterr().out
    assert "up to the first read used" in text and "from then on: no excess" in text
    assert "recovery times from 5 to 395 us" in text and "inject_gain=0" in text
    quiet = analyze_parity_recovery(*telegraph(2), 3)
    assert quiet["verdict"] == "none" and quiet["pulse_hi"] < 0.05


def test_blobs_that_come_closer_are_no_switching():
    r = analyze_parity_recovery(*telegraph(3, contrast=0.2), 3)
    assert r["verdict"] == "none" and r["disturbed"] == "distance" and 10 < r["n_skipped"] < 50
    r = analyze_parity_recovery(
        *telegraph(4, shots=4000, excess=(2500.0, 2500.0), a_hz=5e3, contrast=0.2), 3
    )
    assert r["n_skipped"] > 10 and r["verdict"] in ("single", "undecided")
    assert abs(r["a_hz"] - 5e3) < 3.5 * r["a_err_hz"]


def test_the_rest_of_a_small_disturbance_is_no_excess():
    """Blobs 3 sigma apart that come 10 % closer for 30 us: what the search for disturbed reads leaves is
    as large as the errors of the persistence, and passed for an excess in 27 % of the runs. A real
    excess next to it keeps its recovery rate."""
    small = dict(contrast=0.1, tail_us=30.0, separation=3.0)
    runs = [
        analyze_parity_recovery(*telegraph(300 + seed, shots=2500, n_reads=60, **small), 3)
        for seed in range(16)
    ]
    assert min(r["n_skipped"] for r in runs) > 0
    assert sum(r["detected"] for r in runs) <= 1
    r = analyze_parity_recovery(*telegraph(8, shots=5000, excess=(8e3, 8e3), **small), 3)
    assert r["n_skipped"] > 0 and r["verdict"] in ("single", "undecided")
    assert abs(r["a_hz"] - 1e4) < 3.5 * r["a_err_hz"] and r["a_err_hz"] < 3e3


def test_a_disturbance_too_small_to_be_seen_is_no_excess():
    """5 % closer for 30 us at 3.2 sigma: no read is left out, and the misread blobs passed for an excess or for
    switches in 7 of 18 runs of an independent simulation."""
    small = dict(contrast=0.05, tail_us=30.0, separation=3.2)
    runs = [
        analyze_parity_recovery(*telegraph(700 + seed, shots=2500, n_reads=100, **small), 3)
        for seed in range(24)
    ]
    assert sum(r["n_skipped"] == 0 for r in runs) >= 12
    assert sum(r["verdict"] != "none" for r in runs) <= 2


def test_a_little_level_1_is_not_reported_as_switches_alone(tmp_path, capsys):
    """4 % in level 1, which reads like a parity blob and falls back within 25 us: too little for the check
    on the late reads, so the step has to say that it may be level 1. Real switches stay."""
    params = dict(shots=2500, n_reads=60, n_pre_reads=3)
    seen = 0
    for seed in range(4):
        d, _ = measure(
            tmp_path, Detector(amplitude_hz=0.0, level1=0.04, t1_us=25.0), seed=seed, **params
        )
        seen += d["verdict"] == "pulse"
        assert d["verdict"] != "pulse" or "level 1 is not excluded" in d["warnings"]
        assert d["verdict"] not in ("single", "recombination")
    assert seen
    real = analyze_parity_recovery(*telegraph(1, at_once=0.3, shots=3000), 3)
    assert real["verdict"] == "pulse" and not real["warnings"]


def test_few_reads_in_the_rare_blob_are_no_disturbance():
    """10 and 1000 per second: the rare blob holds 15 of 1500 reads at a time, and the scatter of 15
    reads gives no error. 0.1 % of the arms may lose reads. The same blobs coming closer are found."""
    for contrast, seeds in ((0.0, range(60)), (0.2, range(2))):
        lost = []
        for seed in seeds:
            iq, _ = telegraph(
                200 + seed, shots=1500, n_reads=60, steady=(10.0, 1000.0), contrast=contrast
            )
            labels, z, _ = assign_blobs(np.stack([iq[arm] for arm in ARMS]), iq["zero"])
            for arm in (0, 1):
                lost.append(disturbed_reads(z[arm, :, 2:], z[2, :, 2:], labels[arm, :, 2:],
                                            labels[2, :, 2:])[0])  # fmt: skip
        if contrast:
            assert min(lost[::2]) > 10 and max(lost[1::2]) == 0
        else:
            assert np.count_nonzero(lost) == 0


def test_an_excess_in_one_direction_is_not_two_recoveries():
    r = analyze_parity_recovery(*telegraph(5, shots=3000, excess=(2e4, 0.0)), 3)
    assert r["verdict"] in ("single", "undecided") and abs(r["a_hz"] - 1e4) < 3.5 * r["a_err_hz"]
    assert np.isfinite(r["a_blob_hz"]).sum() == 1 and np.nanmin(r["a_blob_err_hz"]) > 100
    assert np.sort(r["first_blob_hz"]) == pytest.approx([0, 2e4], abs=5e3)


def test_a_recovery_that_the_reads_do_not_resolve_has_no_rate():
    r = analyze_parity_recovery(*telegraph(6, excess=(600.0, 600.0), a_hz=100.0), 3)
    assert r["detected"] and r["verdict"] == "unclear" and "not resolved" in r["reason"]
    assert np.isnan([r["a_hz"], r["a_err_hz"], r["amplitude_hz"]]).all()


def test_the_errors_hold_when_the_two_directions_differ():
    """50 and 2000 per second: the rare blob holds few reads. With one variance for both blobs, 5 %
    of the runs without an effect of the pulse showed an excess."""
    pulls = []
    for seed in range(60):
        iq, t = telegraph(100 + seed, shots=1000, n_reads=30, steady=(50.0, 2000.0))
        labels = {arm: (iq[arm].real > 0).astype(np.int8)[:, 2:] for arm in ("on", "zero")}
        amplitude, err = _Pairs(labels["on"], labels["zero"], t[3:]).amplitude([3e4])
        pulls.append(amplitude[0] / err[0])
    assert np.std(pulls) == pytest.approx(1.0, abs=0.3)
    r = analyze_parity_recovery(*telegraph(7, steady=(50.0, 2000.0)), 3)
    assert r["misread"] == pytest.approx(norm.sf(2.5), rel=0.3)  # also with 2 % of the reads in 1
    for k, truth in zip(np.argsort(r["blobs_i"]), (50, 2000)):
        assert abs(r["background_blob_hz"][k] - truth) < 4 * r["background_blob_err_hz"][k]


def test_one_blob_is_no_result():
    rng = np.random.default_rng(0)
    z = {arm: rng.normal(size=(300, 40)) + 1j * rng.normal(size=(300, 40)) for arm in ARMS}
    out = analyze_parity_recovery(z, np.arange(40) * 5.0 - 8, 3)
    assert not out["ok"] and out["reason"]
