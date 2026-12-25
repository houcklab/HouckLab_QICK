"""Level populations and the 1-2 rate: the likelihood against a Monte Carlo, and whole runs.

The whole runs go through run_level_populations: the compiled program plays on the tProc emulator and
drives the transmon of tests/sim/transmon.py with five levels. `Ladder` gives it its own up and down
rate for every transition, jumps during the readout window, and heating by an off-resonant tone. The
Monte Carlo (`jump`, `play`) follows single shots from level to level and never solves a rate equation.
`record` breaks the assumptions of the model one at a time: errors that depend on the pulse, other rates
during the readout, T1 that moves.
"""

import json

import h5py
import numpy as np
import pytest

from qicklab.analysis import level_populations as lp
from qicklab.core.context import Context
from qicklab.experiments.level_populations import (
    ORDERS,
    WAITED,
    LevelPopulations,
    read_series,
    tone_excitation,
)
from qicklab.runs.level_populations import run_level_populations
from tests.sim.device import SimSoc
from tests.sim.transmon import Transmon
from tests.test_gate_sequence import base_cfg

F01, F12 = 2600.0, 2400.0
SEPARATE = (-3, 3, 1 + 4j, -2 + 5j, -2.5 + 5j)  # clouds in units of the noise
COVERED = (-3, 3, 3.2 + 0.3j, 3.4 + 0.8j, 3.5 + 1j)  # 2 on top of 1
T1 = 50.0


def ladder_rates(ratios, g10=1 / T1, g21=1.8 / T1):
    """Rates [k, j] from j to k of a ladder with these ratios of up to down rate."""
    down = np.array([g10, g21, 1.5 * g21, 2 * g21])
    R = np.diag(down, 1) + np.diag(down * ratios, -1)
    return R - np.diag(R.sum(0))


def ladder_populations(ratios):
    p = np.cumprod([1.0, *ratios])
    return p / p.sum()


def jump(level, t_us, R, rng, clouds=None):
    """Let every shot jump for t_us: (final levels, time average of the cloud center)."""
    n, level = len(level), level.copy()
    out = -np.diag(R)
    to = np.cumsum(np.where(np.eye(len(R)), 0, R), axis=0) / np.maximum(out, 1e-300)
    left, total, alive = np.full(n, float(t_us)), np.zeros(n, complex), np.arange(n)
    while len(alive):
        now = level[alive]
        wait = rng.exponential(1, len(alive)) / np.maximum(out[now], 1e-12)
        if clouds is not None:
            total[alive] += np.minimum(wait, left[alive]) * np.asarray(clouds)[now]
        left[alive] -= wait
        alive = alive[left[alive] > 0]
        level[alive] = (rng.random(len(alive)) > to[:, level[alive]]).sum(0)
    return level, total / t_us


def play(seq, n, ratios, errors, clouds, rng, **rates):
    """Shots (sequence, shot) of `seq`; the second of two repetitions is kept."""
    R, p = ladder_rates(ratios, **rates), ladder_populations(ratios)
    level, iq = rng.choice(5, n, p=p), np.empty((len(seq.prep), n), complex)

    def pulse(level, name):
        low, half = (0, seq.pi_us / 2) if name == "a" else (1, seq.ef_us / 2)
        level = jump(level, half, R, rng)[0]
        works = rng.random(n) > errors[low]
        level = np.where(
            works & (level == low), low + 1, np.where(works & (level == low + 1), low, level)
        )
        return jump(level, half, R, rng)[0]

    for _ in range(2):
        for k in range(len(iq)):
            for name in seq.prep[k]:
                level = pulse(level, name)
            level = jump(level, seq.wait_us[k], R, rng)[0] if seq.wait_us[k] else level
            for name in seq.after[k]:
                level = pulse(level, name)
            level = jump(level, seq.offset_us, R, rng)[0]
            level, z = jump(level, seq.window_us, R, rng, clouds)
            iq[k] = z + rng.normal(size=(n, 2)) @ (1, 1j)
            level = jump(level, seq.rest_us - seq.window_us, R, rng)[0]
    return iq


def sequences(window_us=2.0, relax=5 * T1, waits=(0.3 * T1, T1), bursts=0):
    plan = [(p, 0.0, "", 0) for p in ORDERS] + [(p, t, a, 0) for t in waits for p, a in WAITED]
    plan += [(p, 0.0, "", k + 1) for k in range(bursts) for p in ORDERS]
    prep, wait, after, burst = (np.array(x) for x in zip(*plan, strict=True))
    return lp.Sequences(
        prep, wait, after, burst, 0.1, 0.05, 0.5, window_us, window_us + relax, 20.0
    )


def with_rate(R, **rates):
    """R with more jumps, up01=0.001 for 0 -> 1."""
    R = R.copy()
    for name, rate in rates.items():
        low, high = int(name[2]), int(name[3])
        R[high, low] += rate
        R[low, low] -= rate
    return R


def record(seq, n, R, rng, clouds=SEPARATE, readout=None, errors=lambda burst, k: (0.02, 0.05)):
    """Shots of `seq` with the rates R, `readout` during the window; errors(burst, k) of pulse k."""
    readout = R if readout is None else readout
    w, v = np.linalg.eig(R)
    p = np.real(v[:, np.argmin(np.abs(w))])
    p, out = p / p.sum(), np.empty((len(seq.prep), n), complex)
    for _ in range(2):
        for i, names in enumerate(zip(seq.prep, seq.after, strict=True)):
            p = lp.expm(R * seq.burst_us * (seq.burst[i] > 0)) @ p
            for k, name in enumerate("".join(names)):
                p = lp.expm(R * seq.wait_us[i]) @ p if k == len(names[0]) else p
                low = "ab".index(name)
                error, half = errors(seq.burst[i], k)[low], (seq.pi_us, seq.ef_us)[low] / 2
                p = lp.expm(R * half) @ p
                p[low : low + 2] = (1 - error) * p[[low + 1, low]] + error * p[low : low + 2]
                p = lp.expm(R * half) @ p
            p = lp.expm(R * (seq.offset_us + seq.wait_us[i] * (not names[1]))) @ p
            start = rng.choice(5, n, p=np.maximum(p, 0) / np.maximum(p, 0).sum())
            z = jump(start, seq.window_us, readout, rng, clouds)[1]
            out[i] = z + rng.normal(size=(n, 2)) @ (1, 1j)
            p = lp.expm(R * (seq.rest_us - seq.window_us)) @ lp.expm(readout * seq.window_us) @ p
    return out


# --- the model -------------------------------------------------------------------------------


def test_the_rates_keep_the_populations_and_the_ladder_needs_no_direct_channel():
    p = lp.ladder(0.1, 0.02, 0.1)
    R = lp.rate_matrix(p, 0.02, 0.036, 0.036 * 0.2, 0.0, 0.1)
    assert np.allclose(R @ p, 0) and np.allclose(R.sum(0), 0)
    assert R[2, 0] == pytest.approx(0, abs=1e-15)
    fed = lp.rate_matrix(p, 0.02, 0.036, 0.001, 0.0, 0.1)  # too few jumps 1-2 for this p2
    assert np.allclose(fed @ p, 0) and fed[2, 0] > 0


def test_cloud_shapes_with_jumps_during_the_window():
    """Half of the shots of level 1 jump in this window."""
    rng, ratios, n = np.random.default_rng(0), (0.3, 0.3, 0.3, 0.0), 200_000
    R, window = ladder_rates(ratios), 0.6 * T1
    for start in range(3):
        level, z = jump(np.full(n, start), window, R, rng, SEPARATE)
        iq = (z + rng.normal(size=(n, 2)) @ (1, 1j))[None]
        grid = lp.Grid(iq, 1.0)
        centers = np.array(SEPARATE)
        P = grid.shapes(np.c_[centers.real, centers.imag], np.eye(2), R, window)
        counts, expected = grid.count(iq)[0], n * P[start]
        used = expected > 5
        chi2 = np.sum((counts - expected)[used] ** 2 / expected[used]) / used.sum()
        assert chi2 < 1.15, start


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_quoted_errors_are_the_scatter_of_the_estimates(clouds):
    """16 records of 5000 shots; p1 = 2 %, p2 = 0.1 %, imperfect pulses, T1 guessed 30 % too long."""
    seq, ratios = sequences(), (0.02, 0.05, 0.05, 0.0)
    p, pulls, inside = ladder_populations(ratios), [], []
    truth = {
        "gamma_01": 0.02e6 / T1,
        "gamma_10": 1e6 / T1,
        "gamma_21": 1.8e6 / T1,
        "gamma_12": 0.09e6 / T1,
        "rate_ratio_12": 0.05,
        "ratio_gap_12": 0.0,
    }
    chances = []
    for seed in range(16):
        iq = play(seq, 5000, ratios, (0.02, 0.05), clouds, np.random.default_rng(seed))
        r = lp.analyze_levels(iq, seq, 1.3 * T1, F01, F12)
        assert r["ok"], r["reason"]
        pulls.append(
            [(r[k] - v) / r[k + "_err"] for k, v in truth.items()]
            + [(np.ravel(r[k])[0] - v) / np.ravel(r[k + "_err"])[0]
               for k, v in (("p1", p[1]), ("pi_error", 0.02), ("ef_error", 0.05))]
        )  # fmt: skip
        chances.append(r["misfit_p"])
        inside.append([r[f"p{j}_lo"][0] <= p[j] <= r[f"p{j}_hi"][0] for j in (1, 2)])
    assert np.all(np.abs(np.mean(pulls, 0)) < 0.7)
    assert np.all(np.std(pulls, 0, ddof=1) < 1.45) and np.std(pulls) > 0.6
    assert np.all(np.mean(inside, 0) >= 0.85)
    assert 0.25 < np.mean(chances) < 0.75  # the coarse test of a right model


# --- what breaks the model -------------------------------------------------------------------

RATIOS = (0.01, 0.03, 0.03, 0.0)


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_a_pulse_changed_by_a_burst_is_not_heating(clouds):
    """5 % more error of the first pulse after a burst that heats nothing."""
    seq, R, p = sequences(bursts=1), ladder_rates(RATIOS), ladder_populations(RATIOS)
    iq = record(seq, 20000, R, np.random.default_rng(1), clouds,
                errors=lambda burst, k: np.array([0.02, 0.05]) + 0.05 * (burst > 0 and k == 0))  # fmt: skip
    r = lp.analyze_levels(iq, seq, T1, F01, F12)
    for k in range(2):
        near(r, "p1", p[1], k=k)
    assert r["ok"] and not r["heated"].any()
    assert r["pi_error"] == pytest.approx([0.02, 0.07], abs=0.01)
    # the equilibrium is as good as without a burst
    alone = lp.analyze_levels(iq[seq.burst == 0], sequences(), T1, F01, F12)
    assert r["p1_err"][0] < 1.1 * alone["p1_err"][0]


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_t1_that_moves_gives_no_result(clouds):
    """The up rate is the same all the time; the old answer was 1.7 times too high."""
    seq, rng = sequences(), np.random.default_rng(2)
    halves = [ladder_rates((0.01 * t, 0.03, 0.03, 0.0), g10=1 / t / T1) for t in (1.3, 0.6)]
    iq = np.concatenate([record(seq, 10000, R, rng, clouds) for R in halves], axis=1)
    r = lp.analyze_levels(iq, seq, T1, F01, F12)
    assert not r["ok"] and "T1 moved" in r["reason"] and "T1 moved" in r["warnings"]
    assert r["t1_blocks_us"][[0, -1]] == pytest.approx([1.3 * T1, 0.6 * T1], rel=0.15)
    assert r["gamma_01"] > 0 and "% of the shots" in r["misfit_worst"]  # the numbers are kept


def test_a_readout_that_excites_the_qubit(capsys):
    """1 % of 0 -> 1 per window gave 1.4 times the population, and no word about it."""
    seq, R = sequences(), ladder_rates(RATIOS)
    kick = with_rate(R, up01=0.01 / seq.window_us, up12=0.01 / seq.window_us)
    r = lp.analyze_levels(
        record(seq, 20000, R, np.random.default_rng(3), readout=kick), seq, T1, F01, F12
    )
    assert not r["ok"] and "readout" in r["reason"] and "readout" in r["warnings"]
    # with 2 on top of 1 the test cannot see it, and says so
    iq = record(seq, 20000, R, np.random.default_rng(3), COVERED, readout=kick)
    r = lp.analyze_levels(iq, seq, T1, F01, F12)
    LevelPopulations._report(r | {"burst_gains": [0]})
    assert r["ok"] and "NOT TESTED: 2 lies on" in capsys.readouterr().out


@pytest.mark.parametrize("place, seed", [(3, 1), (-3, 0)], ids=["on 1", "on 0"])
def test_level_3_may_read_like_0_or_1(place, seed):
    """2 has a cloud of its own, 3 and 4 have not. The fit once kept 3 on the cloud of 2, and right data
    were refused."""
    seq, ratios = sequences(), (0.02, 0.1, 0.1, 0.0)
    clouds, rng = (*SEPARATE[:3], place, place), np.random.default_rng(seed)
    r = lp.analyze_levels(record(seq, 20000, ladder_rates(ratios), rng, clouds), seq, T1, F01, F12)
    assert r["ok"], r["reason"]
    for key, truth in zip(("p1", "p2"), ladder_populations(ratios)[1:3], strict=True):
        near(r, key, truth, k=0)
    assert r["p3_over_p2"] == pytest.approx(0.1, abs=0.03)


def test_imperfect_pulses_are_named_as_a_cause():
    """What two wrong pulses leave in superposition interferes in [ab] wait [ba]."""
    seq = sequences()
    excess = np.where((seq.prep == "ab") & (seq.after == "ba"), 0.02, 0.0)[:, None] * [0, 1.0, 0]
    err = np.full(excess.shape, 1e-3)
    assert (
        "imperfect pi pulses" in lp._causes(seq, excess, err, False, [T1], 1.0, (0.026, 0.024))[0]
    )
    assert "imperfect" not in lp._causes(seq, excess, err, False, [T1], 1.0, (0.001, 0.002))[0]


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_a_channel_beside_the_ladder_is_measured_or_limited(clouds, capsys):
    """0 -> 2 directly: p2/p1 is four times the ratio of the rates."""
    seq, R = sequences(), with_rate(ladder_rates(RATIOS), up02=0.002 / T1)
    p = lp.expm(R * 1e4)[:, 0]
    r = lp.analyze_levels(
        record(seq, 20000, R, np.random.default_rng(4), clouds), seq, T1, F01, F12
    )
    truth = p[2] / p[1] - 0.03
    assert truth > 0.05 and r["ratio_gap_12_lo"] < truth < r["ratio_gap_12_hi"]
    assert ("another channel" in r["warnings"]) == (clouds is SEPARATE)
    LevelPopulations._report(r | {"burst_gains": [0]})
    said = capsys.readouterr().out
    assert "p2/p1 minus the ratio" in said and ("stays hidden" in said) == (clouds is COVERED)


def test_a_thermometer_the_qubit_does_not_follow_gives_no_floor():
    t, f = np.array([15.0, 30, 50, 70, 90]), 1.2

    def fit(read, true, floor=0.0):
        n = lp.photons(f, true) + floor
        return lp.fit_floor(read, f, n / (1 + n), 0.01 * n / (1 + n) + 3e-4)

    # errors of 1 % in the readings are no contradiction
    good = fit(t * [1.01, 0.99, 1.01, 0.99, 1.0], t, 0.05)
    assert good["floor"] == pytest.approx(0.05, abs=0.005) and not good["reason"]
    for read, true in ((t, t + 5), (0.8 * t, t), (np.where(t == 50, 5.0, t), t)):
        r = fit(read, true)
        assert np.isnan(r["floor"]) and np.isnan(r["floor_hi"]) and "thermometer" in r["reason"]
    with pytest.raises(ValueError, match="in mK"):
        fit([0.04, 0.04, 0.04], np.full(3, 40.0))


def test_what_an_off_resonant_tone_excites():
    """Against the master equation of a two-level system that starts and ends in the dressed states."""
    rabi, detuning, length, t1 = 22.0, 60.0, 20.0, 100.0
    H = 2 * np.pi * np.array([[0, rabi / 2], [rabi / 2, -detuning]])
    one, L = np.eye(2), -1j * (np.kron(H, np.eye(2)) - np.kron(np.eye(2), H.T))
    for c in (np.array([[0, t1**-0.5], [0, 0]]), np.diag([0, (2 / t1) ** 0.5])):
        n = c.T @ c
        L = L + np.kron(c, c) - 0.5 * (np.kron(n, one) + np.kron(one, n))
    v = np.linalg.eigh(H)[1]
    v = v[:, np.argsort(np.abs(v[1]))]  # the state that is mostly 0 comes first
    rho = (lp.expm(L * length) @ np.outer(v[:, 0], v[:, 0]).ravel()).reshape(2, 2)
    excited = np.real(v[:, 1] @ rho @ v[:, 1])
    assert excited == pytest.approx(tone_excitation(rabi, detuning, length, t1), rel=0.1)


def test_floor_under_the_thermal_curve():
    t, f = np.array([10.0, 30, 50, 70, 90]), 2.6
    rng, found = np.random.default_rng(0), []
    n = lp.photons(f, t) + 0.01
    for _ in range(200):
        y = n / (1 + n)
        err = 0.05 * y
        fit = lp.fit_floor(t, f, rng.normal(y, err), err)
        found.append([fit["floor"], fit["floor_err"], fit["share"], fit["share_err"]])
    floor, floor_err, share, share_err = np.array(found).T
    assert np.std((floor - 0.01) / floor_err) == pytest.approx(1, abs=0.2)
    assert np.std((share - 1) / share_err) == pytest.approx(1, abs=0.2)
    none = lp.fit_floor(t, f, y := lp.photons(f, t) / (1 + lp.photons(f, t)), 0.05 * y + 1e-3)
    assert none["floor"] < 1e-6 < none["floor_hi"]
    assert lp.temperature_mk(f, 0.01 / 1.01) == pytest.approx(27.0, abs=0.1)


# --- whole runs ------------------------------------------------------------------------------


class Ladder(Transmon):
    """Transmon with the up / down ratio of every transition given, jumps during the readout, and a
    tone far from its transitions that adds `heating` * (gain / 2^15)^2 [1/us] to every up rate."""

    def __init__(self, ratios, clouds=SEPARATE, heating=0.0, **kwargs):
        super().__init__(
            f_ge=F01, anharm=F12 - F01, levels=5, clouds=np.array(clouds), noise=1.0, **kwargs
        )
        self.R, self.heating = ladder_rates(ratios), heating
        self.dephasing = 1 / 30.0
        self.D = self._dissipator(self.R - np.diag(np.diag(self.R)), self.dephasing)
        self.p = ladder_populations(ratios)
        self.thermal = np.diag(self.p).astype(complex).ravel()
        self.after_burst = {}

    def _is_burst(self, p):
        return all(not p.is_near(f, self.fs, 25.0) for f in (F01, F12))

    def _propagate(self, v, pulses, t0, t1, delta):
        burst = [p for p in pulses if self._is_burst(p)]
        cold = self.thermal[:, None]  # what the burst makes of the equilibrium
        for p in burst:
            gain = p.gain * (2 if p.envelope is None else 1)  # constant tone against envelope
            up = self.heating * (gain / 2**15) ** 2 * np.eye(5, k=-1)
            hot = self._dissipator(self.R - np.diag(np.diag(self.R)) + up, self.dephasing)
            v = super()._propagate(v, [], t0, p.t_us, delta)
            v, cold = (lp.expm(hot * p.length_us) @ x for x in (v, cold))
            t0 = p.end_us
        if burst:
            self.after_burst[burst[0].gain] = cold[:: self.n + 1, 0].real
        return super()._propagate(v, [p for p in pulses if not self._is_burst(p)], t0, t1, delta)

    def shots(self, block, rng):
        p = self.populations(block)
        self.last_block = block
        out = np.empty((block.n, len(p)), complex)
        for k, (q, r) in enumerate(zip(p, block.readouts, strict=True)):
            start = rng.choice(5, block.n, p=np.maximum(q, 0) / np.maximum(q, 0).sum())
            out[:, k] = jump(start, r.length_us, self.R, rng, self.clouds)[1]
        return out + rng.normal(size=(*out.shape, 2)) @ (1, 1j)


EF_CYCLES = 20
EF_GAIN = round(
    2**15 / 2**0.5 / 100 * 430.08 / EF_CYCLES
)  # area of a pi pulse, matrix element sqrt(2)
STEP = dict(ef=dict(freq_mhz=F12, gain=round(0.9 * EF_GAIN), gate_cycles=EF_CYCLES), waits=None, shots=20000, relax_delay=None,
            t1_us=40.0, mxc_mk=None, series=None, burst_gains=None, burst_freq=None, burst_length=20.0,
            plot_disp=False)  # fmt: skip


def measure(device, folder, seed=1, **step):
    soc, sigma = SimSoc(device, seed=seed), 0.02
    pi = round(2**15 / 2 / device.rabi_mhz / (sigma * np.sqrt(np.pi)))
    ctx = Context(
        soc=soc, soccfg=soc.soccfg, yoko=None, config=base_cfg(), outerFolder=f"{folder}/",
        Qubit_Readout=1, Qubit_Pulse=1, Qubit_Parameters={}, start_voltage=0.0, yoko_fixed=True,
        cavity_min=True, cavity_gain=1500, resonator_frequency_center=7000.0, qubit_gain=round(0.92 * pi),
        pi2_gain=pi // 2, qubit_frequency_center=F01, qubit_sigma=sigma, qubit_flattop=None,
    )  # fmt: skip
    return run_level_populations(ctx, STEP | step)["data"]


def near(r, key, truth, sigmas=3.5, k=None):
    value, err = (r[x] if k is None else r[x][k] for x in (key, key + "_err"))
    assert abs(value - truth) < sigmas * err, f"{key}: {value:.4g} +- {err:.2g}, true {truth:.4g}"


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_populations_and_rates_come_back(tmp_path, clouds):
    """Pulses 8 and 10 % too weak, 1.4 % and 2.4 % of the population left behind."""
    dev = Ladder((0.06, 0.12, 0.12, 0.12), clouds)
    r = measure(dev, tmp_path)
    assert r["ok"] and not r["warnings"], r["reason"] + r["warnings"]
    assert (r["separation_12"] > 3) == (clouds is SEPARATE)
    near(r, "p1", dev.p[1], k=0)
    near(r, "p2", dev.p[2], k=0)
    assert r["p2"][0] > 3 * r["p2_err"][0] and r["p2_lo"][0] > 0
    near(r, "gamma_01", 0.06e6 / T1)
    near(r, "gamma_10", 1e6 / T1)
    near(r, "gamma_21", 1.8e6 / T1)
    near(r, "gamma_12", 0.12 * 1.8e6 / T1)
    near(r, "ratio_12", 0.12)
    near(r, "rate_ratio_12", 0.12)
    assert r["gamma_12"] > 10 * r["gamma_12_err"]
    near(r, "t1_us", T1 / 1.06)
    near(r, "temp_01_mk", lp.temperature_mk(2.6, 0.06))
    near(r, "temp_12_mk", lp.temperature_mk(2.4, 0.12))
    near(r, "temp_12_rates_mk", lp.temperature_mk(2.4, 0.12))
    # a second pulse on the same transition turns about the other axis
    phases = [round(p.phase_deg) % 360 for p in dev.last_block.pulses if p.gen == 1]
    orders, waited = [0] * 8 + [90], [0, 0, 0, 90, 0, 0, 0, 0, 90, 90]
    assert phases == orders + 2 * waited
    # the saved shots give the result again
    file = next(tmp_path.rglob("*_data.h5"))
    with h5py.File(file) as f:
        saved = {k: f[k].asstr()[()] if f[k].dtype.kind == "O" else f[k][()] for k in f}
        cfg = json.loads(f.attrs["config"])
    again = LevelPopulations(path="again", outerFolder=f"{tmp_path}/", cfg=cfg).analyze(
        {"data": saved}
    )
    assert again["p2"][0] == pytest.approx(r["p2"][0], rel=1e-3)
    assert saved["shots_i"].shape == (14, 20000)


@pytest.mark.parametrize("clouds", [SEPARATE, COVERED], ids=["separate", "covered"])
def test_a_cold_qubit_gives_limits(tmp_path, clouds):
    r = measure(Ladder((0.0, 0.0, 0.0, 0.0), clouds), tmp_path)
    assert r["ok"], r["reason"]
    for key in ("p1", "p2"):
        assert r[key][0] < 3 * r[key + "_err"][0]
        assert r[key + "_lo"][0] == 0 and 0 < r[key + "_hi"][0] < 1.5e-3
    assert r["gamma_12_lo"] == 0 and r["gamma_12_hi"] < 0.02 * r["gamma_21"]
    assert np.isnan(r["temp_01_mk"]) and 0 < r["temp_01_mk_hi"] < 20


def test_level_two_alone_absent(tmp_path):
    dev = Ladder((0.03, 0.0, 0.0, 0.0), COVERED)
    r = measure(dev, tmp_path)
    near(r, "p1", dev.p[1], k=0)
    assert r["p2"][0] < 3 * r["p2_err"][0] < 3.6e-3 and r["p2_lo"][0] == 0
    assert np.isnan(r["temp_12_mk"]) and 0 < r["temp_12_mk_hi"] < 60


def test_temperature_series(tmp_path):
    """0-1 with a floor of 0.02 photons, 1-2 with none; three thermometer readings."""
    for k, t in enumerate((20.0, 50.0, 80.0)):
        n01, n12 = lp.photons(2.6, t) + 0.02, lp.photons(2.4, t)
        dev = Ladder((n01 / (1 + n01), n12 / (1 + n12), n12 / (1 + n12), 0.0))
        r = measure(dev, tmp_path, seed=k, mxc_mk=t, series="cooldown", shots=8000)
        assert r["ok"], r["reason"]
    records = read_series(tmp_path / "LevelPopulations" / "cooldown.jsonl")
    assert [x["mxc_mk"] for x in records] == [20, 50, 80]
    assert abs(r["series_01_floor"] - 0.02) < 3.5 * r["series_01_floor_err"] < 0.01
    assert abs(r["series_01_share"] - 1) < 3.5 * r["series_01_share_err"] < 0.5
    assert r["series_12_floor"] < 3.5 * r["series_12_floor_err"]


def test_bursts_heat_with_their_power(tmp_path, capsys):
    dev = Ladder((0.03, 0.05, 0.05, 0.05), COVERED, heating=0.02)
    r = measure(dev, tmp_path, burst_gains=[8000, 16000], burst_freq=3100.0, burst_length=20.0)
    assert r["ok"], r["reason"]
    assert r["burst_gains"].tolist() == [0, 8000, 16000]
    near(r, "p1", dev.p[1], k=0)
    for k, gain in enumerate((8000, 16000), 1):
        for level in (1, 2):
            near(r, f"p{level}", dev.after_burst[gain][level], k=k)
    assert r["p1"][2] - r["p1"][0] > 10 * r["p1_err"][2]
    assert r["heated"].tolist() == [False, True, True]
    assert r["burst_rabi_mhz"][2] == pytest.approx(16000 / 2**15 * dev.rabi_mhz / 0.92, rel=0.05)
    assert "The tone alone may excite" in capsys.readouterr().out
    # the first pi pulse follows the burst at once (qick's flat_top would wait another 20 us)
    pulses = [p for p in dev.last_block.pulses if p.gen == 1]
    end = next(p for p in pulses if p.gain == 0)
    rise, flat, fall = pulses[pulses.index(end) - 3 : pulses.index(end)]
    assert rise.gain == fall.gain == 2 * flat.gain == 8000  # no step between edge and flat part
    assert pulses[pulses.index(end) + 1].t_us - end.end_us < 0.01


def test_a_rise_the_tone_could_make_is_not_called_no_heating(tmp_path, capsys):
    """Heat of 0.01 where the tone alone may excite 0.014: only a second frequency can tell."""
    dev = Ladder((0.03, 0.05, 0.05, 0.05), COVERED, heating=0.001)
    r = measure(dev, tmp_path, burst_gains=[16000], burst_freq=2900.0, burst_length=300.0)
    assert r["ok"], r["reason"]
    assert 4 * r["p1_change_err"][1] < r["p1_change"][1] < r["tone_p1"][1]
    assert r["rise_unclear"].tolist() == [False, True] and not r["heated"].any()
    assert "HEAT OR THE TONE ITSELF" in capsys.readouterr().out


def test_a_burst_of_30_ms_is_one_tone(tmp_path):
    """Longer than an attenuator needs to warm up; 197 joined pulses from a loop."""
    dev = Ladder((0.03, 0.05, 0.05, 0.05), heating=0.005)
    r = measure(
        dev, tmp_path, burst_gains=[16000], burst_freq=3100.0, burst_length=30000.0, shots=3000
    )
    tone = [p for p in dev.last_block.pulses if p.gen == 1 and p.is_near(3100.0, dev.fs, 1.0)]
    tone = [p for p in tone if p.gain > 0][:199]  # the first of six
    gaps = [b.t_us - a.end_us for a, b in zip(tone, tone[1:], strict=False)]
    assert len(tone) == 199 and np.max(np.abs(gaps)) < 1e-6
    assert r["burst_us"] == pytest.approx(30000.15, abs=0.5)
    assert tone[-1].end_us - tone[0].t_us == pytest.approx(r["burst_us"], abs=0.01)
    assert r["shot_us"] == pytest.approx(dev.last_block.period_us, abs=1.0)
    assert r["ok"] and r["heated"][1], r["reason"]
    near(r, "p1", dev.after_burst[16000][1], k=1)


# --- what is refused -------------------------------------------------------------------------


def test_a_pulse_that_does_nothing_gives_no_numbers(tmp_path):
    r = measure(Ladder((0.03, 0.05, 0.05, 0.05), clouds=(0, 0, 0, 0, 0)), tmp_path, shots=2000)
    assert not r["ok"] and "0-1 pulse" in r["reason"] and np.all(np.isnan(r["p1"]))
    wrong = dict(freq_mhz=F12, gain=EF_GAIN // 10, gate_cycles=EF_CYCLES)
    r = measure(Ladder((0.03, 0.05, 0.05, 0.05)), tmp_path, shots=2000, ef=wrong)
    assert not r["ok"] and "1-2 pulse" in r["reason"] and np.isnan(r["gamma_12"])
    r = measure(Ladder((0.03, 0.05, 0.05, 0.05)), tmp_path, shots=50)
    assert not r["ok"] and "too few" in r["reason"]
    assert len(list(tmp_path.rglob("*_data*.h5"))) == 3


def test_wrong_requests_are_refused(tmp_path):
    dev = Ladder((0.03, 0.05, 0.05, 0.05))
    for wrong, text in ((dict(ef=None), "ef_calibration"), (dict(waits=[10.0]), "two or more"),
                        (dict(relax_delay=50.0), "shorter than"), (dict(burst_gains=[100]), "burst_freq"),
                        (dict(burst_gains=[100], burst_freq=2510.0), "two-photon"),
                        (dict(burst_gains=[0], burst_freq=3100.0), "burst_gains"),
                        (dict(burst_gains=[100, 8000], burst_freq=F01 + 60), "Rabi"),
                        (dict(mxc_mk=0.04), "in mK"), (dict(mxc_mk=20000.0, series="x"), "in mK"),
                        (dict(series="x"), "mxc_mk")):  # fmt: skip
        with pytest.raises(ValueError, match=text):
            measure(dev, tmp_path, **wrong)
    # the file ef_calibration writes
    file = tmp_path / "x_gates.json"
    file.write_text(json.dumps({"gates": [], "ef": STEP["ef"], "results": []}), encoding="utf-8")
    assert measure(dev, tmp_path, ef=str(file), shots=2000)["f12_mhz"] == F12
