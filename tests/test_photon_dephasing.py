"""photon_dephasing: the compiled program on the emulated tProc, a qubit coupled to a driven mode.

The device solves the master equation of a qubit and a damped mode (photon-number states) for the
pulses the board would play: tone, finite Gaussian qubit pulses, T1, white dephasing, thermal
photons. Nothing of it uses the formulas of the analysis. All numbers are made up.
"""

import re
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import erf

from qicklab.analysis.photon_dephasing import (
    analyze_photon_dephasing,
    thermal_dephasing_rate,
    thermal_photons,
    tone_exponent,
)
from qicklab.core import fakes
from qicklab.core.limits import FirmwareLimitError
from qicklab.experiments.photon_dephasing import PHASES_DEG, ToneEchoProgram
from qicklab.runs.dephasing import run_photon_dephasing
from tests.sim.device import SimSoc
from tests.test_tproc_emulator import base_cfg, emulate

F_G = 7095.4  # mode frequency with the qubit in 0
FS = 6881.28
SIGMA, PI_GAIN = 0.08, 4200
# the played standard deviation is sigma / sqrt(2), the envelope 4 sigma long
RABI_PER_GAIN = np.pi / PI_GAIN / (SIGMA * np.sqrt(np.pi) * erf(2.0))


class DrivenMode:
    """Qubit x mode density matrix; the mode frame turns with the tone, the qubit frame with f_ge."""

    def __init__(self, chi2=0.1, kappa=0.2, photons_per_gain2=1e-5, n_th=0.0, t1_us=100.0,
                 white_per_us=0.0, p1=0.0, f_g=F_G, f_ge=2651.0, levels=6,
                 separation=3.0, branches=(0.0,), heating=0.0, memory=False):  # fmt: skip
        self.chi2, self.kappa, self.f_g, self.f_ge = chi2, kappa, f_g, f_ge
        self.per_gain2, self.levels = photons_per_gain2, levels
        self.separation, self.p1 = separation, p1
        self.branches, self.detuning = branches, 0.0  # equally likely offsets of the qubit in MHz
        self.memory, self.t1, self.played = memory, t1_us, []  # played: the population at each read
        self.line = lambda offset: 1.0  # power of the line at f_g - f, relative
        n = levels
        a = np.kron(np.eye(2), np.diag(np.sqrt(np.arange(1.0, n)), 1))
        lower = np.kron([[0, 1], [0, 0]], np.eye(n))  # basis 0, 1
        self.excited = np.kron(np.diag([0, 1]), np.eye(n))
        self.number = a.T @ a
        k, g1 = 2 * np.pi * kappa, 1 / t1_us
        jumps = [np.sqrt(k * (1 + n_th)) * a, np.sqrt(k * n_th) * a.T,
                 np.sqrt(g1 * (1 - p1)) * lower, np.sqrt(g1 * p1) * lower.T,
                 np.sqrt(2 * white_per_us) * self.excited]  # fmt: skip
        eye = np.eye(2 * n)

        def loss(c):
            return np.kron(c, c) - 0.5 * (np.kron(c.T @ c, eye) + np.kron(eye, c.T @ c))

        self.loss = sum(map(loss, jumps))
        # white dephasing that grows with the drive: `heating` (1/us) at 1 MHz of Rabi frequency
        self.heat = loss(np.sqrt(2 * heating) / (2 * np.pi) * self.excited)
        self.quad = a + a.T
        self.x, self.y = lower + lower.T, 1j * (lower - lower.T)  # y = -i|1><0| + i|0><1|, 1 up
        self.eye = eye
        self._cache = {}
        thermal = (n_th / (1 + n_th)) ** np.arange(n)
        self.at_0, self.at_1, self.rest = (
            np.kron(np.diag([1 - p, p]), np.diag(thermal / thermal.sum())).astype(complex).ravel()
            for p in (0, 1, p1)
        )

    def step(self, tone, qubit, dt):
        """Propagator over dt us; tone = (offset f_g - f_d in MHz, n_res), qubit = (rabi, phase)."""
        key = (*np.round(tone, 9), *np.round(qubit, 9), round(dt, 9), self.detuning)
        if key not in self._cache:
            (offset, n_res), (rabi, phase) = tone, qubit
            h = 2 * np.pi * (offset * self.number + self.chi2 * self.number @ self.excited)
            h = h + np.sqrt(n_res) * np.pi * self.kappa * self.quad
            h = h + 2 * np.pi * self.detuning * self.excited
            h = h + rabi / 2 * (np.cos(phase) * self.x + np.sin(phase) * self.y)
            liouville = -1j * (np.kron(h, self.eye) - np.kron(self.eye, h.T)) + self.loss
            self._cache[key] = expm((liouville + rabi**2 * self.heat) * dt)
        return self._cache[key]

    def population(self, rho):
        n = 2 * self.levels
        return float(np.trace(rho.reshape(n, n) @ self.excited).real)

    def sequence(self, tones, pulses, t_end, slices=8, start=None):
        """Population of 1 at t_end; tones (t0, t1, offset, n_res), pulses (t0, len, env, phase)."""
        cuts = {0.0, t_end}
        for t0, t1, *_ in tones:
            cuts |= {t0, t1}
        for t0, length, *_ in pulses:
            cuts |= {t0 + length * k / slices for k in range(slices + 1)}
        cuts = np.array(sorted(c for c in cuts if 0 <= c <= t_end))
        cuts = cuts[np.append(True, np.diff(cuts) > 1e-9)]
        rho = self.rest if start is None else start
        offset = tones[0][2] if tones else 0.0
        for t0, t1 in zip(cuts[:-1], cuts[1:]):
            mid = (t0 + t1) / 2
            n_res = sum(n for a, b, _, n in tones if a < mid < b)
            rabi = phase = 0.0
            for a, length, env, ph in pulses:
                if a < mid < a + length:
                    lo, hi = (int(round((t - a) / length * len(env))) for t in (t0, t1))
                    rabi, phase = float(np.mean(env[lo:hi])), ph
            rho = self.step((offset, n_res), (rabi, phase), t1 - t0) @ rho
        return self.population(rho)

    def shots(self, block, rng):
        """Each read projects the qubit. The wait after it is taken as complete, or, with `memory`,
        what is left of the 1 it found goes into the next sequence."""
        starts = (self.at_0, self.at_1) if self.memory else (self.rest,)
        ends, begin, start = [], [], -1.0  # population for each start; time of the first pulse
        for read in block.readouts:
            probe = next(p for p in block.pulses if p.gen == 0 and p.t_us <= read.t_us < p.end_us)
            mine = [p for p in block.pulses if start < p.t_us < probe.t_us]
            t0 = min([p.t_us for p in mine], default=probe.t_us)
            tones, pulses = [], []
            for p in mine:
                if p.gen == 0:
                    offset = (self.f_g - p.freq_mhz + FS / 2) % FS - FS / 2
                    n_res = self.per_gain2 * p.gain**2 * self.line(offset)
                    tones.append((p.t_us - t0, p.end_us - t0, offset, n_res))
                else:
                    assert p.is_near(self.f_ge, FS, 0.01)
                    # a constant pulse (no envelope) comes out twice as strong
                    env = RABI_PER_GAIN * p.gain
                    env = env * (np.full(8, 2.0) if p.envelope is None else p.envelope.real)
                    pulses.append((p.t_us - t0, p.length_us, env, np.radians(p.phase_deg)))
            each = [[self.population(s) for s in starts]] if not mine else []
            for self.detuning in self.branches if mine else ():
                each.append(
                    [self.sequence(tones, pulses, probe.t_us - t0, start=s) for s in starts]
                )
            ends.append(np.mean(each, axis=0))
            begin.append(t0)
            start = probe.t_us
        ends, p = np.array(ends), self.p1
        found = ends[:, 0].copy()
        if self.memory:
            wait = np.append(begin[1:], begin[0] + block.period_us) - [
                r.t_us for r in block.readouts
            ]
            for _ in range(5):  # until it repeats from shot to shot
                for k, (from_0, from_1) in enumerate(ends):
                    found[k] = from_0 + (from_1 - from_0) * p
                    p = self.p1 + (found[k] - self.p1) * np.exp(-wait[k] / self.t1)
        self.played.extend(found)
        x, y = rng.normal(size=(2, block.n, found.size))
        return (self.separation * (rng.random(x.shape) < found) + x + 1j * y) * np.exp(0.6j)


def ideal_echo(dev, tone_mhz, n_res, tau, ring=12.0, width=0.002):
    """Complex echo coherence with nearly instantaneous pulses, tone until the pi pulse."""
    env = np.ones(8) * np.pi / width
    out = []
    for phase in (0, 90, 180, 270):
        pulses = [(ring - width / 2, width, env / 2, 0.0),
                  (ring + tau - width / 2, width, env, np.pi / 2),
                  (ring + 2 * tau - width / 2, width, env / 2, np.radians(phase))]  # fmt: skip
        tones = [(0.0, ring + tau, dev.f_g - tone_mhz, n_res)]
        out.append(dev.sequence(tones, pulses, ring + 2 * tau + width))
    return (out[0] - out[2]) + 1j * (out[1] - out[3])


@pytest.mark.parametrize("chi2", [0.10, 0.30, -0.30])
def test_shift_and_dephasing_formula_against_the_master_equation(chi2):
    kappa, n_res = 0.2, 0.05
    dev = DrivenMode(chi2=chi2, kappa=kappa, t1_us=1e9)
    for tone in (F_G - 0.15, F_G + chi2 / 2, F_G + 0.4):
        for tau in (3.0, 10.0):
            measured = np.log(ideal_echo(dev, tone, n_res, tau))
            formula = n_res * tone_exponent(tone, tau, F_G + chi2 / 2, chi2, kappa)
            assert abs(measured - formula) < 2e-3 * abs(formula) + 5e-5, (tone, tau)


@pytest.mark.parametrize("chi2, n_th", [(0.05, 0.05), (0.10, 0.02), (0.30, 0.02), (0.60, 0.1)])
def test_thermal_dephasing_against_the_master_equation(chi2, n_th):
    dev = DrivenMode(chi2=chi2, n_th=n_th, t1_us=1e9, levels=8)
    short, long = (abs(ideal_echo(dev, F_G, 0.0, tau, ring=1.0)) for tau in (10.0, 20.0))
    rate = np.log(short / long) / 20.0  # both halves grew by 10 us
    assert rate == pytest.approx(thermal_dephasing_rate(n_th, chi2, 0.2), rel=0.01)
    assert thermal_photons(rate, chi2, 0.2) == pytest.approx(n_th, rel=0.02)
    few = 1e-6 * 2 * np.pi * 0.2 * chi2**2 / (0.2**2 + chi2**2)  # the weak-photon formula
    assert thermal_dephasing_rate(1e-6, chi2, 0.2) == pytest.approx(few, rel=1e-4)


PARAMS = dict(
    shots=1000, relax_delay=500.0, kappa_mhz=0.2, tone_center=F_G + 0.1, tone_freqs=None,
    tone_gains=None, times=(6.0, 12.0, 24.0, 48.0), plot_disp=False,
)  # fmt: skip


def measure(tmp_path, device, seed=1, **params):
    """The run function on a simulated board: (saved data, soc)."""
    soc = SimSoc(device, seed=seed)
    ctx = SimpleNamespace(
        soc=soc, soccfg=soc.soccfg, outerFolder=f"{tmp_path}/", qubit_frequency_center=2651.0,
        qubit_sigma=SIGMA, qubit_gain=PI_GAIN, pi2_gain=PI_GAIN // 2, qubit_flattop=None,
        working_config=lambda overrides: base_cfg(pulse_freq=F_G, **overrides),
    )  # fmt: skip
    return run_photon_dephasing(ctx, PARAMS | params)["data"], soc


def program(soccfg, **cfg):
    """One program: cfg of the class for a single tone frequency, two gains and two times."""
    f_time = soccfg["tprocs"][0]["f_time"]
    cfg = base_cfg(shots=5, pulse_freq=F_G, relax_delay=500.0, fill_time=8.0, tone_freq=F_G) | cfg
    cycles = [int(round(t * f_time)) for t in cfg.pop("times", (6.0, 24.0))]
    plan = [("g", 0, 0, 0), ("e", 0, 0, 0), ("t1", 0, 2 * cycles[0], 0)]
    plan += [("echo", g, c, p) for c in cycles for g in (0, 1) for p in PHASES_DEG]
    return ToneEchoProgram(soccfg, cfg, plan, [0, 40]), plan


@pytest.mark.parametrize("variant", fakes.VARIANTS)
def test_the_tone_ends_at_the_center_of_the_pi_pulse(variant):
    soccfg = fakes.FakeSocCfg(variant)
    prog, plan = program(soccfg, tone_freq=F_G + 0.2)
    line = emulate(prog, soccfg)
    assert line.max_late_cycles == 0 and line.min_lead_cycles > 50
    block = line.blocks[-1]
    assert sum(b.n for b in line.blocks) == 5
    assert block.period_us == pytest.approx(prog.shot_us(), abs=1e-6)
    fs = soccfg["gens"][0]["fs"]
    start = -1.0
    for (kind, g, cycles, phase), read in zip(plan, block.readouts, strict=True):
        probe = next(p for p in block.pulses if p.gen == 0 and p.t_us <= read.t_us < p.end_us)
        assert probe.gain == 1500 and probe.is_near(F_G, fs, 0.001)
        mine = [p for p in block.pulses if start < p.t_us < probe.t_us]
        start = probe.t_us
        qubit = [p for p in mine if p.gen == 1]
        assert [p.gain for p in qubit] == {
            "g": [], "e": [PI_GAIN], "t1": [PI_GAIN], "echo": [2100, PI_GAIN, 2100]}[kind]  # fmt: skip
        if kind != "echo":
            continue
        (tone,) = [p for p in mine if p.gen == 0]
        center = [p.t_us + p.length_us / 2 for p in qubit]
        half = cycles / 430.08
        assert np.diff(center) == pytest.approx([half, half], abs=1e-6)
        assert tone.end_us == pytest.approx(center[1], abs=0.003)
        assert center[0] - tone.t_us == pytest.approx(8.0 + qubit[0].length_us / 2, abs=0.003)
        assert tone.gain == (0, 40)[g] and tone.is_near(F_G + 0.2, fs, 0.001)
        assert (qubit[2].phase_deg - qubit[0].phase_deg) % 360 == pytest.approx(phase, abs=1e-3)
        assert qubit[1].phase_deg == pytest.approx(90, abs=1e-3)
        assert probe.t_us >= qubit[2].end_us - 1e-6


def test_limits_of_the_program(tmp_path):
    soccfg = fakes.FakeSocCfg()
    prog, _ = program(soccfg, times=(200.0,))  # longer than one pulse can be: joined pulses
    block = emulate(prog, soccfg).blocks[-1]
    tones = [p for p in block.pulses if p.gen == 0 and p.length_us > 50]
    assert len(tones) == 2 * 8 and tones[1].t_us == pytest.approx(tones[0].end_us, abs=1e-6)
    with pytest.raises(ValueError, match="plain Gaussian"):
        program(soccfg, flattop_length=0.1)
    dev = DrivenMode()
    with pytest.raises(ValueError, match="kappa_mhz"):
        measure(tmp_path, dev, kappa_mhz=None)
    with pytest.raises(ValueError, match="tone_gains"):
        measure(tmp_path, dev, tone_gains=(20000,))
    with pytest.raises(FirmwareLimitError, match="fewer times"):
        measure(tmp_path, dev, times=np.arange(5.0, 45.0), tone_gains=(10, 20, 30, 40))


def test_the_two_shifts_are_told_apart(tmp_path):
    """2chi 0.10 and 0.30 MHz at kappa 0.2 MHz, no thermal photons: two minutes of data each."""
    found = {}
    for chi2 in (0.10, 0.30):
        dev = DrivenMode(chi2=chi2)
        d, _ = measure(tmp_path, dev)
        assert d["ok"] and d["kappa_fitted"] and not d["warnings"], d["warnings"]
        truth = {"chi2_mhz": chi2, "kappa_mhz": 0.2, "center_mhz": F_G + chi2 / 2,
                 "photons_per_gain2": 1e-5, "t1_us": 100.0, "residual_per_s": 0.0}  # fmt: skip
        for key, value in truth.items():
            assert abs(d[key] - value) < 3 * d[key + "_err"], key
        assert d["chi2_mhz_err"] < 0.012 and d["photons_per_gain2_err"] < 0.2e-5
        at_read = 1e-5 * 1500**2 * (1 + 1 / (1 + (2 * chi2 / 0.2) ** 2)) / 2
        assert abs(d["read_photons"] - at_read) < 3 * d["read_photons_err"]
        # nothing there: an upper limit, no claim
        assert not d["residual_seen"] and 0 < d["n_th_limit"] < (0.005 if chi2 < 0.2 else 0.002)
        found[chi2] = d
    gap = found[0.30]["chi2_mhz"] - found[0.10]["chi2_mhz"]
    assert gap > 10 * np.hypot(*(d["chi2_mhz_err"] for d in found.values()))
    assert found[0.10]["program_words"] < 2000


def test_thermal_photons_and_other_white_noise_look_alike(tmp_path):
    """0.02 thermal photons come back; the same rate from another source gives the same number."""
    rate = thermal_dephasing_rate(0.02, 0.1, 0.2)
    for dev in (DrivenMode(n_th=0.02), DrivenMode(white_per_us=rate)):
        d, _ = measure(tmp_path, dev, shots=2000)
        assert d["ok"] and d["residual_seen"]
        assert abs(d["residual_per_s"] - 1e6 * rate) < 3 * d["residual_per_s_err"]
        assert abs(d["n_residual"] - 0.02) < 3 * d["n_residual_err"]
        assert d["n_th_limit"] > 0.015


def test_what_one_tone_frequency_cannot_give(tmp_path):
    """With one frequency kappa and the center are held; a wrong kappa then gives a wrong chi."""
    dev = DrivenMode(chi2=0.10)
    good, _ = measure(tmp_path, dev, tone_freqs=[F_G + 0.05], tone_center=F_G + 0.05, shots=16000)
    assert good["ok"] and not good["kappa_fitted"] and good["kappa_mhz"] == 0.2
    assert abs(good["chi2_mhz"] - 0.10) < 3 * good["chi2_mhz_err"]
    wrong, _ = measure(tmp_path, dev, tone_freqs=[F_G + 0.05], tone_center=F_G + 0.05, shots=16000,
                       kappa_mhz=0.3)  # fmt: skip
    assert wrong["chi2_mhz"] > good["chi2_mhz"] + 3 * good["chi2_mhz_err"]


def test_one_tone_frequency_may_not_tell_the_sign_of_chi(tmp_path):
    """At the center 2chi and -kappa^2 / 2chi give the same ratio of shift to dephasing; only the
    transients differ. The wrong one of the two was once given without a word."""
    refused = 0
    for seed in range(4):
        d, _ = measure(tmp_path / f"{seed}", DrivenMode(chi2=0.10), seed=seed, shots=600,
                       tone_freqs=[F_G + 0.05], tone_center=F_G + 0.05)  # fmt: skip
        if d["ok"]:
            assert abs(d["chi2_mhz"] - 0.10) < 4 * d["chi2_mhz_err"]
        else:
            assert "fit alike" in d["reason"] and np.isnan(d["chi2_mhz"])
            refused += 1
    assert refused


def test_no_number_without_a_signal(tmp_path):
    d, _ = measure(tmp_path, DrivenMode(separation=0.0), shots=100)
    assert not d["ok"] and "contrast" in d["reason"] and np.isnan(d["chi2_mhz"])
    d, _ = measure(tmp_path, DrivenMode(photons_per_gain2=1e-9), shots=200)
    assert not d["ok"] and "raise tone_gains" in d["reason"] and np.isnan(d["n_th_limit"])
    assert np.isfinite(d["residual_per_s"])  # T1 and the echo stand on their own


def test_a_short_wait_is_noticed(tmp_path):
    """Population left by the sequence before shortens T1 and hides dephasing: 0.015 photons came
    out as less. The warning says by how much, and below 3 T1 there is no limit."""
    true = 1e6 * thermal_dephasing_rate(0.015, 0.1, 0.2)
    for relax, held in ((380.0, False), (200.0, True)):
        dev = DrivenMode(n_th=0.015, memory=True)
        d, _ = measure(tmp_path, dev, shots=4000, relax_delay=relax)
        assert d["ok"] and abs(d["chi2_mhz"] - 0.10) < 4 * d["chi2_mhz_err"]
        assert d["wait_t1"] == pytest.approx(relax / 100, abs=0.15)
        _, _, t1_low, rate_low = (
            float(x) for x in re.findall(r"[\d.]+(?= T1| %| /s|:)", d["warnings"].split(";")[0])
        )
        t1 = 100 * (1 - d["t1_us"] / 100)
        assert abs(t1 - t1_low) < 1.5 + 300 * d["t1_us_err"] / 100
        assert abs(true - d["residual_per_s"] - rate_low) < 3 * d["residual_per_s_err"]
        assert np.isnan(d["n_th_limit"]) == held and d["residual_seen"] == (not held)


def test_an_uneven_line_shows_in_kappa(tmp_path):
    """The outer tones arrive with 20 % less amplitude: 2chi comes out low, and that is said."""
    dev = DrivenMode(chi2=0.15, kappa=0.42)
    dev.line = lambda offset: 0.64 if abs(offset + 0.1) > 0.1 else 1.0
    d, _ = measure(tmp_path, dev, shots=2000, kappa_mhz=0.42)
    assert d["ok"] and d["chi2_mhz"] < 0.15 - 3 * d["chi2_mhz_err"]
    assert "not equally strong" in d["warnings"]


def test_pulls_of_the_fit(tmp_path):
    """24 repetitions with new shot noise: the quoted errors are the scatter."""
    dev = DrivenMode(chi2=0.10, n_th=0.005)
    d, _ = measure(tmp_path, dev, shots=20)
    p1 = np.array(dev.played).reshape(3, -1)
    truth = {"chi2_mhz": 0.10, "kappa_mhz": 0.2, "photons_per_gain2": 1e-5,
             "residual_per_s": 1e6 * thermal_dephasing_rate(0.005, 0.1, 0.2)}  # fmt: skip
    rng = np.random.default_rng(7)
    pulls, covered = {k: [] for k in truth}, []
    for _ in range(24):
        noise = rng.normal(size=(2, *p1.shape, 1000))
        shots = 3.0 * (rng.random((*p1.shape, 1000)) < p1[..., None]) + noise[0] + 1j * noise[1]
        r = analyze_photon_dephasing(dict(d, shots=shots), F_G + 0.1, 0.2, F_G, 1500)
        assert r["ok"]
        covered.append(r["n_th_limit"] > 0.005)
        for key, value in truth.items():
            pulls[key].append((r[key] - value) / r[key + "_err"])
    for key, pull in pulls.items():
        assert 0.6 < np.std(pull) < 1.45 and abs(np.mean(pull)) < 0.8, (key, np.mean(pull))
    assert np.mean(covered) > 0.8
