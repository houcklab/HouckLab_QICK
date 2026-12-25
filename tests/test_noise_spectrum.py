"""noise_spectrum: the compiled program on the emulated tProc, a qubit in synthesized noise.

Every shot of the device is a spin that follows its own noise trajectory, drawn with a known
spectrum, between and during finite Gaussian pulses, with T1 and a wrong pulse amplitude, and it
starts from what the last read left. The device knows no filter function. `lock_populations` is the
exact mean of a spin next to photons, a slow fluctuator, a detuned or a heating drive, for the many
records that a statement about errors needs. All numbers are made up.
"""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from qicklab.analysis.noise_spectrum import (
    EchoFilter,
    TrainFilter,
    analyze_noise_spectrum,
    analyze_spin_lock,
    toggling_function,
)
from qicklab.core import fakes
from qicklab.core.limits import FirmwareLimitError
from qicklab.experiments.noise_spectrum import (
    NoiseSpectrumProgram,
    drive_gain_per_mhz,
    plan_sequences,
    plan_spin_lock,
)
from qicklab.runs.dephasing import RABI_FREQS, run_noise_spectrum
from tests import test_photon_dephasing as photon
from tests.sim.device import SimSoc
from tests.sim.tproc_v1 import Emulator
from tests.test_tproc_emulator import base_cfg

SIGMA, PI_GAIN, F_GE = 0.05, 4200, 2651.0
PARAMS = dict(
    shots=1000, relax_delay=600.0, max_time=150.0, time_shares=(0.2, 0.5, 1.0),
    spacings=(0.5, 1.0, 2.0, 4.0, 8.0), trains=("cpmg", "xy8"), rabi_freqs=None, kappa_mhz=None,
    chi2_mhz=None, dispersion_mhz=0.0, plot_disp=False,
)  # fmt: skip
RABI_PER_GAIN = photon.RABI_PER_GAIN * photon.SIGMA / SIGMA  # DrivenMode with these pulses
LOCK = dict(relax_delay=5000.0, max_time=2000.0, kappa_mhz=0.2, chi2_mhz=0.10)  # T1 of 1 ms


class NoisyQubit:
    """Bloch vectors of independent shots; density(f in MHz) is S in 1/us (single-sided)."""

    def __init__(self, density=None, t1_us=120.0, over_rotation=0.0, p_random=0.0, separation=4.0,
                 kicks=4, dt=0.05, seed=3):  # fmt: skip
        self.t1, self.error, self.p_random = t1_us, over_rotation, p_random
        self.separation, self.kicks, self.dt = separation, kicks, dt
        rng, n, rows = np.random.default_rng(seed), 8192, 600
        f = np.fft.rfftfreq(n, dt)
        s = np.zeros(f.size) if density is None else np.append(0, density(f[1:]))
        z = rng.normal(size=(rows, f.size)) + 1j * rng.normal(size=(rows, f.size))
        x = np.fft.irfft(n / 2 * np.sqrt(s / (n * dt)) * z, n)
        self.phase = np.concatenate([np.zeros((rows, 1)), np.cumsum(x, axis=1) * dt], axis=1)

    def _run(self, pulses, t_end, n, rng, pi_area, z):
        rows = rng.integers(0, len(self.phase), n)
        start = rng.integers(0, self.phase.shape[1] - int(t_end / self.dt) - 3, n)

        def phase(t):
            k = int(t / self.dt)
            w = t / self.dt - k
            return (1 - w) * self.phase[rows, start + k] + w * self.phase[rows, start + k + 1]

        s = np.zeros(n, complex)
        t_last, last = 0.0, phase(0.0)

        def evolve(s, z, t):
            now, dt = phase(t), t - t_last
            decay = np.exp(-dt / self.t1)
            return s * np.exp(1j * (now - last)) * np.sqrt(decay), -1 + (z + 1) * decay, now

        for p in pulses:
            # the pi pulse has the right area for gain PI_GAIN; the envelope is cut into kicks
            # (pi_area: us at full height); a constant pulse is twice as strong as an envelope of 1
            kicks = self.kicks if p.envelope is not None else int(np.ceil(p.length_us / self.dt))
            env = np.full(kicks, 2.0) if p.envelope is None else p.envelope.real
            area = np.array([part.sum() for part in np.array_split(env, kicks)])
            angles = np.pi * p.gain / PI_GAIN * area * p.length_us / env.size / pi_area
            angles = angles * (1 + self.error)
            axis = np.exp(1j * np.radians(p.phase_deg))
            for k, angle in enumerate(angles):
                t = p.t_us + p.length_us * (k + 0.5) / kicks
                s, z, last = evolve(s, z, t)
                t_last = t
                u = s * np.conj(axis)
                c, si = np.cos(angle), np.sin(angle)
                s, z = (u.real + 1j * (u.imag * c - z * si)) * axis, u.imag * si + z * c
            if self.p_random and p.gain == PI_GAIN:  # a pulse that depolarizes a little
                s, z = s * (1 - self.p_random), z * (1 - self.p_random)
        s, z, _ = evolve(s, z, t_end)
        return (1 + z) / 2

    def shots(self, block, rng):
        out = np.empty((block.n, len(block.readouts)), complex)
        full = next(p for p in block.pulses if p.gen == 1)  # the pi pulse of the level 1
        pi_area = full.envelope.real.mean() * full.length_us
        probes = [next(p for p in block.pulses if p.gen == 0 and p.t_us <= r.t_us < p.end_us)
                  for r in block.readouts]  # fmt: skip
        # what a read found relaxes until the next sequence; the last one is played ahead of the shot
        found, t_read = np.zeros(block.n), -np.inf
        for k in (-1, *range(len(probes))):
            probe, start = probes[k], probes[k - 1].t_us if k else -1.0
            mine = [p for p in block.pulses if p.gen == 1 and start < p.t_us < probe.t_us]
            wait = (mine[0].t_us if mine else probe.t_us) - t_read
            p1 = found * np.exp(-wait / self.t1)
            if mine:
                assert all(p.is_near(F_GE, 6881.28, 0.01) for p in mine)
                t0 = mine[0].t_us
                shifted = [SimpleNamespace(t_us=p.t_us - t0, length_us=p.length_us, gain=p.gain,
                                           phase_deg=p.phase_deg, envelope=p.envelope)
                           for p in mine]  # fmt: skip
                p1 = self._run(shifted, probe.t_us - t0, block.n, rng, pi_area, 2 * p1 - 1)
            found = rng.random(block.n) < p1
            t_read = block.readouts[k].t_us - (block.period_us if k < 0 else 0)
            out[:, k] = (
                self.separation * found + rng.normal(size=block.n) + 1j * rng.normal(size=block.n)
            )
        return out * np.exp(-0.4j)


def measure(tmp_path, device, seed=1, **params):
    """The run function on a simulated board: (saved data, soc)."""
    soc = SimSoc(device, seed=seed)
    ctx = SimpleNamespace(
        soc=soc, soccfg=soc.soccfg, outerFolder=f"{tmp_path}/", qubit_frequency_center=F_GE,
        qubit_sigma=SIGMA, qubit_gain=PI_GAIN, pi2_gain=PI_GAIN // 2, qubit_flattop=None,
        working_config=lambda overrides: base_cfg(**overrides),
    )  # fmt: skip
    return run_noise_spectrum(ctx, PARAMS | params)["data"], soc


def white(rate_per_s):
    """Flat noise that dephases at rate_per_s."""
    return lambda f: 4e-6 * rate_per_s * np.ones_like(f)


def lorentzian(floor_per_s, rate_per_s, corner):
    return lambda f: 4e-6 * (floor_per_s + rate_per_s / (1 + (f / corner) ** 2))


def test_the_filter_of_ideal_and_finite_pulses():
    ideal = TrainFilter("cpmg", 2.0, 1e-5, 1e-4)
    assert ideal.freqs[0] == pytest.approx(0.25)
    assert ideal.power[0] == pytest.approx(4 / np.pi**2, rel=1e-3)
    assert ideal.along < 1e-3
    # flat noise: the harmonics add up to S/4, whatever the pulses
    for kind in ("cpmg", "xy4", "xy8"):
        real = TrainFilter(kind, 0.5, 0.05 / np.sqrt(2), 0.2)
        assert real.rate(np.ones_like) == pytest.approx(real.white / 4, rel=0.01)
        assert real.along == pytest.approx(0.0 if kind == "cpmg" else 0.051, abs=0.002)
    # Hahn echo of 1/f noise A/f: exponent A T^2 ln(2) / 2 for instantaneous pulses
    assert 50.0 * EchoFilter(50.0, 1e-4, 1e-3).rate(lambda f: 1e-4 / f) == pytest.approx(
        1e-4 * 50.0**2 * np.log(2) / 2, rel=0.01
    )
    t, w, y = toggling_function("ab", 1.0, 0.03, 0.2)
    assert np.sum(y**2, axis=0) == pytest.approx(1.0) and np.sum(w) == pytest.approx(2.0)


def program(soccfg, **cfg):
    cfg = base_cfg(sigma=SIGMA, shots=5, relax_delay=500.0, max_time=20.0, time_shares=(0.5, 1.0),
                   spacings=(0.5, 1.0), trains=("cpmg", "xy4", "xy8")) | cfg  # fmt: skip
    return NoiseSpectrumProgram(soccfg, cfg, plan_sequences(soccfg, cfg))


@pytest.mark.parametrize("variant", fakes.VARIANTS)
def test_the_played_trains(variant):
    soccfg = fakes.FakeSocCfg(variant)
    prog = program(soccfg)
    envelopes = {1: {0: np.ones(65536, complex)}}
    line = Emulator(soccfg, prog.binprog, envelopes, {0: 100}).run()
    assert line.max_late_cycles == 0 and line.min_lead_cycles > 50
    assert sum(b.n for b in line.blocks) == 5
    block = line.blocks[-1]
    assert block.period_us == pytest.approx(prog.shot_us(), abs=1e-6)
    pattern = {"cpmg": [90] * 8, "xy4": [0, 90] * 4, "xy8": [0, 90, 0, 90, 90, 0, 90, 0]}
    start = -1.0
    for (kind, n, cycles, sign), read in zip(prog.sequences, block.readouts, strict=True):
        probe = next(p for p in block.pulses if p.gen == 0 and p.t_us <= read.t_us < p.end_us)
        mine = [p for p in block.pulses if p.gen == 1 and start < p.t_us < probe.t_us]
        start = probe.t_us
        if kind in ("g", "e", "t1"):
            assert [p.gain for p in mine] == [PI_GAIN] * n
            if n:
                assert probe.t_us - mine[0].end_us == pytest.approx(cycles / 430.08, abs=0.003)
            continue
        assert [p.gain for p in mine] == [PI_GAIN // 2] + [PI_GAIN] * n + [PI_GAIN // 2]
        s = cycles / 430.08
        assert np.diff([p.t_us for p in mine]) == pytest.approx([s / 2] + [s] * (n - 1) + [s / 2])
        phases = [round(p.phase_deg) for p in mine]
        assert phases[0] == (0 if sign > 0 else 180) and phases[-1] == 0
        assert phases[1:-1] == ([90] if kind == "hahn" else pattern[kind] * (n // 8))


def test_limits_of_the_program(tmp_path):
    soccfg = fakes.FakeSocCfg()
    short = program(soccfg, max_time=8.0, spacings=(0.5,), time_shares=(1.0,))
    long = program(soccfg, max_time=1000.0, spacings=(0.5,), time_shares=(1.0,))
    assert max(s[1] for s in long.sequences) == 2000 and max(s[1] for s in short.sequences) == 16
    assert abs(len(long.binprog) - len(short.binprog)) < 5  # pulses cost no program memory
    for bad, message in (
        ({"spacings": (0.3,)}, "shorter than two pulses"),
        ({"spacings": (10.0,)}, "rounds to none"),
        ({"trains": ("udd",)}, "trains must be"),
        ({"time_shares": (1.5,)}, "fractions"),
        ({"flattop_length": 0.1}, "plain Gaussian"),
    ):
        with pytest.raises(ValueError, match=message):
            program(soccfg, **bad)
    d, _ = measure(tmp_path, NoisyQubit(), max_time=100.0, spacings=None, shots=20)
    assert np.unique(d["spacing_us"][d["kind"] == "xy8"]) == pytest.approx(
        [0.5, 1, 2, 4, 8], rel=0.01
    )
    with pytest.raises(FirmwareLimitError, match="fewer spacings"):
        measure(tmp_path, NoisyQubit(), time_shares=np.linspace(0.05, 1, 20))


def test_no_dephasing_gives_a_limit(tmp_path):
    d, soc = measure(tmp_path, NoisyQubit(over_rotation=0.02))
    assert d["ok"] and d["verdict"] == "none" and np.isnan(d["corner_mhz"])
    assert abs(d["t1_us"] - 120) < 3 * d["t1_us_err"]
    assert 0 < d["dephasing_limit_per_s"] < 700
    assert np.all(np.abs(d["s_per_s"]) < 3.5 * d["s_err_per_s"])
    assert np.all(np.abs(d["pulse_loss"]) < 3 * d["pulse_loss_err"])
    assert soc.timelines[-1].max_late_cycles == 0


def test_flat_noise_shows_no_corner(tmp_path):
    d, _ = measure(tmp_path, NoisyQubit(white(3000), over_rotation=0.02))
    assert d["ok"] and d["verdict"] == "flat"
    assert abs(d["s_flat_per_s"] - 12000) < 3 * d["s_flat_per_s_err"]
    assert abs(d["t2_hahn_us"] - 1 / (0.003 + 1 / 240)) < 3 * d["t2_hahn_us_err"]


def test_a_corner_is_found_next_to_lossy_pulses(tmp_path):
    """Each pi pulse loses 1e-3 of the signal: 2000 /s at 0.5 us spacing, not booked as noise."""
    d, _ = measure(tmp_path, NoisyQubit(lorentzian(200, 8000, 0.2), p_random=1e-3))
    assert d["ok"] and d["verdict"] == "lorentzian"
    for key, value in {"corner_mhz": 0.2, "s_step_per_s": 32000, "s_flat_per_s": 800}.items():
        assert abs(d[key] - value) < 3 * d[key + "_err"], key
    assert d["corner_mhz_err"] < 0.06
    assert np.all(np.abs(d["pulse_loss"] - 1e-3) < 3 * d["pulse_loss_err"])
    best = d["t2_us"][(d["rate_kind"] == "xy8") & (d["rate_spacing_us"] < 0.6)][0]
    assert best > 1.5 * d["t2_hahn_us"]  # decoupling helps


def test_one_over_f_noise_is_told_from_a_corner(tmp_path):
    # needs the long spacing and two minutes: 40 s left the shape undecided in 3 of 5 records
    d, _ = measure(tmp_path, NoisyQubit(lambda f: 4e-6 * 6000 * 0.1 / f), shots=2500,
                   spacings=(0.5, 1.0, 2.0, 4.0, 8.0, 16.0))  # fmt: skip
    assert d["ok"] and d["verdict"] == "1/f"
    assert abs(d["s_step_per_s"] - 24000) < 3 * d["s_step_per_s_err"]
    f, s = d["s_freq_mhz"], d["s_per_s"]
    assert np.all(np.abs(s - 2400 / f) < 3.5 * d["s_err_per_s"])


def test_xy_uncovers_what_cpmg_hides(tmp_path):
    """Pulses too long and no noise: CPMG looks clean, XY does not, and it makes no spectrum. With
    15 % and XY4 the short spacings have no signal left to fit."""
    for error, kind in ((0.10, "xy8"), (0.15, "xy4")):
        d, _ = measure(tmp_path, NoisyQubit(over_rotation=error), trains=("cpmg", kind))
        assert d["ok"] and d["xy_extra_loss"][0] > 3 * d["xy_extra_loss_err"][0]
        assert "imperfect" in d["warnings"] and list(d["pulse_kind"]) == ["cpmg"]
        assert d["verdict"] in ("none", "flat") and d["s_flat_per_s"] < 4 * 1500
    assert set(d["rate_kind"][np.isnan(d["rate_per_s"])]) == {"xy4"}
    assert "no signal left" in d["warnings"]


def test_no_spectrum_from_a_model_that_misses(tmp_path):
    """XY4 with bad pulses and no CPMG to show it: rates and T2, but no corner and no density."""
    d, _ = measure(tmp_path, NoisyQubit(over_rotation=0.05), trains=("xy4",))
    assert d["ok"] and d["verdict"] == "no model fits" and "the pulses" in d["warnings"]
    assert np.isnan(d["corner_mhz"]) and np.all(np.isnan(d["s_per_s"]))
    assert np.all(np.isfinite(d["t2_us"]))


def test_thermal_photons_make_the_corner(tmp_path, monkeypatch):
    """Qubit and mode from the master equation of test_photon_dephasing: nothing Gaussian put in."""
    chi2, n_th = 0.10, 0.03
    monkeypatch.setattr(photon, "RABI_PER_GAIN", RABI_PER_GAIN)
    dev = photon.DrivenMode(chi2=chi2, n_th=n_th, t1_us=120.0)
    d, _ = measure(tmp_path, dev, shots=3000)
    height = 4e6 * photon.thermal_dephasing_rate(n_th, chi2, 0.2)
    assert d["verdict"] == "lorentzian"
    assert abs(d["corner_mhz"] - np.hypot(chi2, 0.2)) < 3 * d["corner_mhz_err"]
    assert abs(d["s_step_per_s"] + d["s_flat_per_s"] - height) < 0.15 * height

    # new shot noise on the same populations: the quoted errors are the scatter
    p1 = np.array(dev.played)[:, None]
    rng, results = np.random.default_rng(3), []
    for _ in range(14):
        x, y = rng.normal(size=(2, p1.size, 1500))
        r = analyze_noise_spectrum(
            dict(d, shots=3.0 * (rng.random((p1.size, 1500)) < p1) + x + 1j * y)
        )
        assert r["verdict"] == "lorentzian"
        results.append(r)
    for key in ("t1_us", "corner_mhz", "s_step_per_s", "s_per_s", "rate_per_s"):
        error = (
            key.replace("_per_s", "_err_per_s")
            if key in ("s_per_s", "rate_per_s")
            else key + "_err"
        )
        scatter = np.std([r[key] for r in results], axis=0)
        quoted = np.median([r[error] for r in results], axis=0)
        assert 0.6 < np.mean(scatter / quoted) < 1.4, (key, scatter / quoted)


def test_a_steep_power_law_gets_no_corner(tmp_path, capsys):
    """Noise that falls as f^-1.5 bends like a Lorentzian with its corner below every train."""
    d, _ = measure(tmp_path, NoisyQubit(lambda f: 4e-6 * 1500 * (0.1 / f) ** 1.5), shots=1500)
    assert d["verdict"] in ("falling, shape undecided", "no model fits")
    assert d["ok"] and np.isnan(d["corner_mhz"])
    assert "nan" not in capsys.readouterr().out


def test_no_spectrum_after_a_short_wait(tmp_path):
    """Two T1 between the sequences: T1 reads low, and 3000 /s of white noise come out as less."""
    d, _ = measure(tmp_path, NoisyQubit(white(3000)), shots=2000, relax_delay=240.0)
    assert d["ok"] and d["verdict"] == "relax_delay too short" and np.isnan(d["s_flat_per_s"])
    assert d["wait_t1"] == pytest.approx(2, abs=0.4) and d["t1_us"] < 105
    assert "relax_delay is" in d["warnings"]


def test_no_number_without_a_signal(tmp_path):
    d, _ = measure(tmp_path, NoisyQubit(separation=0.0), shots=100, spacings=(4.0, 8.0))
    assert not d["ok"] and "contrast" in d["reason"] and np.isnan(d["corner_mhz"])


@pytest.mark.parametrize("variant", fakes.VARIANTS)
def test_the_played_spin_locks(variant):
    """The drive follows the first pi/2 pulse at 90 degrees without a gap, also beyond 152 us."""
    soccfg = fakes.FakeSocCfg(variant)
    cfg = base_cfg(sigma=SIGMA, shots=5, max_time=400.0, time_shares=(0.1, 1.0), relax_delay=500.0,
                   rabi_freqs=(0.1, 1.9), dispersion_mhz=0.0)  # fmt: skip
    prog = NoiseSpectrumProgram(soccfg, cfg, plan_spin_lock(soccfg, cfg))
    line = Emulator(soccfg, prog.binprog, {1: {0: np.ones(65536, complex)}}, {0: 100}).run()
    assert line.max_late_cycles == 0 and line.min_lead_cycles > 50
    block, start, seen = line.blocks[-1], -1.0, 0
    assert block.period_us == pytest.approx(prog.shot_us(), abs=1e-6)
    for (kind, n, cycles, sign, *gain), read in zip(prog.sequences, block.readouts, strict=True):
        probe = next(p for p in block.pulses if p.gen == 0 and p.t_us <= read.t_us < p.end_us)
        mine = [p for p in block.pulses if p.gen == 1 and start < p.t_us < probe.t_us]
        start = probe.t_us
        drive = [p for p in mine if p.addr is None]
        assert len(drive) == (n if kind in ("lock", "rabi") else 0)
        if not drive:
            continue
        assert {(p.gain, round(p.phase_deg)) for p in drive} == {(gain[0], 90)}
        assert sum(p.length_us for p in drive) == pytest.approx(n * cycles / 430.08, abs=1e-6)
        ends = [p.end_us for p in mine[:-1]]
        assert [p.t_us for p in mine[1:]] == pytest.approx(ends, abs=0.003)
        if kind == "lock":
            assert [round(mine[0].phase_deg), round(mine[-1].phase_deg)] == [90 - 90 * sign, 0]
            assert mine[0].gain == mine[-1].gain == PI_GAIN // 2
            seen += n > 1
    assert seen == 4  # both gains and signs at 400 us


def photon_record(tmp_path, monkeypatch, n_th, shots, repeats=0, contrast=3.0, given=(), **device):
    """Spin locking on qubit and mode of test_photon_dephasing: (true dephasing by photons in 1/s,
    data, `repeats` analyses of the same populations with new readout noise)."""
    monkeypatch.setattr(photon, "RABI_PER_GAIN", RABI_PER_GAIN)
    dev = photon.DrivenMode(n_th=n_th, t1_us=1000.0, levels=4, separation=contrast, **device)
    d, soc = measure(tmp_path, dev, shots=shots, **(LOCK | dict(given)))
    assert soc.timelines[-1].max_late_cycles == 0
    p1 = np.array(dev.played)[:, None]
    rng, again, dispersion = np.random.default_rng(5), [], dict(given).get("dispersion_mhz", 0.0)
    for _ in range(repeats):
        x, y = rng.normal(size=(2, p1.size, shots))
        z = contrast * (rng.random((p1.size, shots)) < p1) + x + 1j * y
        again.append(analyze_spin_lock(dict(d, shots=z), 0.2, 0.10, dispersion))
    return 1e6 * photon.thermal_dephasing_rate(n_th, 0.10, 0.2) if n_th else 0.0, d, again


@pytest.mark.parametrize("heating", [0, 200])
def test_photon_step_of_the_full_spectrum(tmp_path, monkeypatch, heating):
    """Also with a drive that adds 200 /s of dephasing at 1.9 MHz, which grows with its power."""
    true, d, _ = photon_record(tmp_path, monkeypatch, 1.5e-3, 3000, given={"rabi_freqs": "full"},
                               white_per_us=60e-6, heating=heating * 1e-6 / 1.9**2)  # fmt: skip
    assert d["ok"] and d["photon_step_seen"] and not d["warnings"]
    assert true == pytest.approx(377, abs=1)
    for key, value in {"photon_step_per_s": true, "white_per_s": 60, "n_photon": 1.5e-3}.items():
        assert abs(d[key] - value) < 3 * d[key + "_err"], key
    assert d["photon_step_per_s_err"] < 45 and d["step_above_line"] > 0.99
    assert d["verdict"] == "above" and d["step_tested"]
    likeliest = d["other_noise"][np.argmax(d["other_weight"])]
    assert "growing with the drive" in likeliest or not heating
    assert d["lock_freq_mhz"].size == 10 and d["step_corner_mhz"] == pytest.approx(0.2236, abs=1e-4)
    # sigma is 21.5 cycles and played as 22: the pi pulse is 2.3 % too strong, and that is found
    assert np.all(np.abs(d["rabi_scale"] - 22 / 21.504) < 4 * d["rabi_scale_err"])


def test_photon_step_of_the_hourly_form(tmp_path, monkeypatch, capsys):
    """Two Rabi frequencies: right within the quoted error over 20 records, and absent if absent."""
    for n_th, seen in ((1.5e-3, True), (0.0, False)):
        true, d, again = photon_record(tmp_path, monkeypatch, n_th, 3000, repeats=20,
                                       given={"rabi_freqs": "hourly"})  # fmt: skip
        assert d["lock_freq_mhz"].size == 2 and not d["step_tested"]
        assert "NOT TESTED" in capsys.readouterr().out
        step, err = (np.array([r["photon_step_per_s" + k] for r in again]) for k in ("", "_err"))
        assert abs(np.mean((step - true) / err)) < 0.6 and 0.5 < np.std((step - true) / err) < 1.3
        assert np.mean([r["photon_step_seen"] == seen for r in again]) > 0.9
        assert np.mean([r["photon_step_limit_per_s"] > true for r in again]) > 0.85


def test_spin_lock_with_charge_dispersion(tmp_path, monkeypatch):
    """Two parity branches 0.066 MHz apart: the weakest drive is tilted by 18 degrees."""
    given = {"rabi_freqs": "full", "dispersion_mhz": 0.066}
    true, d, _ = photon_record(tmp_path, monkeypatch, 1.5e-3, 3000, given=given,
                               branches=(-0.033, 0.033))  # fmt: skip
    assert d["ok"] and abs(d["photon_step_per_s"] - true) < 3 * d["photon_step_per_s_err"]


def test_falling_noise_is_no_photon_step(tmp_path):
    """1/f noise and no photons: the rates fall with the drive, but not with the corner at kappa."""
    d, _ = measure(tmp_path, NoisyQubit(lambda f: 4e-6 * 500 * 0.1 / f), kappa_mhz=0.2,
                   chi2_mhz=0.1, rabi_freqs=(0.1, 0.2, 0.5, 1.5))  # fmt: skip
    assert d["ok"] and d["other_noise"][0] == "no other noise" and d["other_weight"][0] < 0.1
    assert abs(d["photon_step_per_s"]) < 3 * d["photon_step_per_s_err"] and d["verdict"] != "above"


@pytest.mark.parametrize("corner", [0.2236, 0.5])
def test_noise_with_a_corner_of_its_own_gets_no_verdict(tmp_path, corner):
    """A slow fluctuator adds the same kind of step, but not where the mode has it."""
    d, _ = measure(tmp_path, NoisyQubit(lambda f: 4e-6 * 3000 / (1 + (f / corner) ** 2)), kappa_mhz=0.2,
                   chi2_mhz=0.1, rabi_freqs="full")  # fmt: skip
    assert d["photon_step_seen"] and d["corner_free_lo_mhz"] < corner < d["corner_free_hi_mhz"]
    assert d["step_line_per_s"] == pytest.approx(7e-4 * 2 * np.pi * 0.2e6 / 5, rel=1e-6)
    if corner == 0.5:
        assert d["verdict"] == "undecided" and "corner at" in d["verdict_reason"]
        assert np.isnan(d["step_above_line"])
    else:
        assert d["verdict"] == "above" and "corner at" not in d["warnings"]


def lock_plan(rabi="full", **cfg):
    """[(kind, us, sign, Rabi frequency)] of the shot that the step plays."""
    soccfg = fakes.FakeSocCfg()
    freqs = np.geomspace(*RABI_FREQS[rabi]) if isinstance(rabi, str) else rabi
    cfg = base_cfg(sigma=SIGMA, max_time=2000.0, time_shares=(0.2, 0.5, 1.0), rabi_freqs=freqs,
                   dispersion_mhz=0.0) | cfg  # fmt: skip
    unit, per_mhz = soccfg["tprocs"][0]["f_time"], drive_gain_per_mhz(soccfg, cfg)
    return [(kind, max(n, 1) * cycles / unit, sign, sum(gain) / per_mhz)
            for kind, n, cycles, sign, *gain in plan_spin_lock(soccfg, cfg)]  # fmt: skip


def lock_populations(plan, step=0.0, jumps=0.0, detuning=0.0, rise=0.0, relax=5000.0, t1=1000.0):
    """Population of 1 after every sequence: the mean Bloch vector next to a classical noise, exact.

    step: dephasing (1/s) by thermal photons at kappa 0.2 and 2chi 0.1 MHz. jumps: rate (1/s) of a
    slow fluctuator that moves the qubit by 0.04 MHz. rise: decay of the locked state (1/s) at
    1.9 MHz that grows with the power of the drive. 60 /s of white noise; pulses are instants."""
    turn = 2 * np.pi
    n, k = step * 1e-6 / (turn * 0.2 * 0.1**2 / (0.2**2 + 0.1**2)), turn * 0.2
    hop = np.diag([k * n, 2 * k * n], -1) + np.diag([k * (n + 1), 2 * k * (n + 1)], 1)
    hop = np.kron(hop, np.eye(2)) + np.kron(np.eye(3), 1e-6 * jumps * np.ones((2, 2)))
    np.fill_diagonal(hop, 0)
    hop = np.kron(hop - np.diag(hop.sum(axis=0)), np.eye(4))  # noise state x (1, x, y, z)
    slow = np.array([-0.02, 0.02]) * (jumps > 0)
    freqs = detuning + np.add.outer(0.1 * np.arange(3), slow).ravel()
    share = np.kron([1, n / (1 + n), (n / (1 + n)) ** 2], [0.5, 0.5])
    share /= share.sum()

    def evolve(rabi, us):
        blocks = []
        for f in freqs:
            m = np.diag([0, -0.5 / t1 - 60e-6, -0.5 / t1 - 60e-6, -1 / t1])
            m[2, 2] -= 1e-6 * rise * (rabi / 1.9) ** 2
            m[3, 0], m[1, 2], m[2, 1] = -1 / t1, -turn * f, turn * f
            m[3, 1], m[1, 3] = -turn * rabi, turn * rabi  # the drive is along y
            blocks.append(m)
        return expm((hop + block_diag(*blocks)) * us)

    def pulse(i, j, angle):  # turns axis i toward axis j
        m = np.eye(4)
        m[i, i] = m[j, j] = np.cos(angle)
        m[j, i], m[i, j] = np.sin(angle), -np.sin(angle)
        return np.kron(np.eye(6), m)

    ends = []
    for kind, us, sign, rabi in plan:
        half = pulse(3, 2, -np.pi / 2)  # from 0 (z = -1) to +y
        first = pulse(3, 2, -np.pi / 2 * sign)
        if kind == "g":
            move = np.eye(24)
        elif kind in ("e", "t1"):
            move = evolve(0, us) @ half @ half
        elif kind == "rabi":
            move = evolve(rabi, us)
        elif kind == "lock":
            move = half @ evolve(rabi, us) @ first
        else:
            move = half @ evolve(0, us / 2) @ pulse(3, 1, np.pi) @ evolve(0, us / 2) @ first
        start = np.kron(share, [1, 0, 0, -1]), np.kron(share, [1, 0, 0, 1])
        ends.append([(1 + np.sum((move @ v)[3::4])) / 2 for v in start])
    p, found = 0.0, np.zeros(len(plan))
    for _ in range(5):  # until it repeats from shot to shot
        for i, (from_0, from_1) in enumerate(ends):
            found[i] = from_0 + (from_1 - from_0) * p
            p = found[i] * np.exp(-relax / t1)
    return found


def lock_results(rabi="full", records=5, shots=6000, dispersion=0.0, tell=True, **qubit):
    """`records` analyses with new shot noise; tell=False: without the wait."""
    plan = lock_plan(rabi, dispersion_mhz=dispersion)
    p1 = lock_populations(plan, **qubit)[:, None]
    kind, us, sign, freq = (np.array(x) for x in zip(*plan))
    rng, out = np.random.default_rng(1), []
    wait = {"relax_delay_us": qubit.get("relax", 5000.0)} if tell else {}
    for _ in range(records):
        x, y = rng.normal(size=(2, len(plan), shots))
        shot = 3.0 * (rng.random(x.shape) < p1) + x + 1j * y
        record = dict(kind=kind, time_us=us, sign=sign, drive_mhz=freq, shots=shot,
                      pulse_std_us=SIGMA / np.sqrt(2), pulse_length_us=4 * SIGMA, **wait)  # fmt: skip
        out.append(analyze_spin_lock(record, 0.2, 0.10, dispersion))
    return out


@pytest.mark.parametrize("step, other", [
    (0, {}), (90, {}), (250, {}), (370, {}),
    (250, {"rise": 200}),  # without a term for it: 120 +/- 20, "below" with certainty
    (90, {"rise": 200}), (90, {"jumps": 2000}),  # a falling power law alone: 193 +/- 20
    (0, {"jumps": 4000}),  # 208 +/- 25
])  # fmt: skip
def test_the_error_of_the_step_covers_other_noise(step, other):
    results = lock_results(step=step, dispersion=0.04 if "jumps" in other else 0.0, **other)
    value, err = (np.array([r["photon_step_per_s" + k] for r in results]) for k in ("", "_err"))
    assert abs(np.mean((value - step) / err)) < 1 and np.all(abs(value - step) < 2.5 * err)
    assert np.all(err < 80)
    wrong = "below" if step > 180 else "above"
    assert all(r["ok"] and r["step_tested"] and r["verdict"] != wrong for r in results)
    if step in (0, 370):
        assert np.mean([r["verdict"] != "undecided" for r in results]) > 0.7


def test_what_two_rabi_frequencies_cannot_see():
    """A rate that grows with the drive is taken off the step; seen only when nothing is left."""
    for rise, reason in ((0, ""), (500, "below zero")):
        for r in lock_results("hourly", step=90, rise=rise):
            assert not r["step_tested"] and reason in r["verdict_reason"]
            assert r["verdict"] == ("undecided" if rise else "below")


def test_a_detuned_drive():
    """The part of the state across the tilted drive turns about it. In the two signs, half a turn
    apart, it cancels, so the signal does not depend on the last microsecond of the drive."""
    signal = []
    for max_time in np.linspace(1996, 2006, 6):
        plan = lock_plan((0.1, 1.9), max_time=max_time, time_shares=(1.0,))
        p1 = lock_populations(plan, step=90, detuning=0.03)
        i, j = (
            next(k for k, s in enumerate(plan) if s[0] == "lock" and s[2] == x) for x in (1, -1)
        )
        signal.append(p1[i] - p1[j])
    assert np.ptp(signal) < 0.01  # 0.03 with equal times
    for r in lock_results(step=90, detuning=0.05):  # not declared, and seen
        assert r["verdict"] == "undecided" and "drive is detuned by" in r["verdict_reason"]
        assert np.isnan(r["step_above_line"]) and "detuned" in r["warnings"]
    for r in lock_results(step=90, detuning=0.033, dispersion=0.066):
        assert abs(r["photon_step_per_s"] - 90) < 2.5 * r["photon_step_per_s_err"]


def test_spin_lock_after_a_short_wait():
    """T1 reads low and the echo dephasing disappears; the step survives, but is not judged."""
    for r in lock_results(step=90, relax=2000.0):
        assert r["wait_t1"] == pytest.approx(2, abs=0.2) and r["t1_us"] < 850
        assert r["verdict"] == "undecided" and "relax_delay is only" in r["verdict_reason"]
    for r in lock_results(step=90, relax=1000.0, tell=False):
        assert "exceeds the echo" in r["verdict_reason"] and np.isnan(r["step_above_line"])
        assert "below zero by more than 3 sigma" in r["warnings"]


def test_limits_of_the_spin_lock(tmp_path):
    given = LOCK | {"shots": 20}
    for bad, message in (
        ({"rabi_freqs": "all"}, "rabi_freqs"),
        ({"rabi_freqs": (0.2,)}, "two or more"),
        ({"rabi_freqs": (0.1, 1.0), "dispersion_mhz": 0.1}, "1.5 times the charge"),
        ({"rabi_freqs": (0.01, 1.0)}, "add attenuation"),
        ({"rabi_freqs": (0.1, 100.0)}, "up to 86.5 MHz are possible"),
        ({"rabi_freqs": "full", "kappa_mhz": None}, "needs kappa_mhz"),
    ):
        with pytest.raises(ValueError, match=message):
            measure(tmp_path, NoisyQubit(), **(given | bad))
    given.update(rabi_freqs="hourly", max_time=150.0)
    d, _ = measure(tmp_path, NoisyQubit(separation=0.0), **given)
    assert not d["ok"] and "contrast" in d["reason"] and np.isnan(d["photon_step_per_s"])
    assert not d["photon_step_seen"]
