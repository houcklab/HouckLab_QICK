"""Joint tune-up of a pi/2 pulse (qicklab.experiments.gate_tuneup) and the EF calibration.

The simulated transmon (tests/sim/transmon.py) knows its frequency, drive strength, anharmonicity,
decoherence, line tail and compression; the tune-up gets IQ shots only. Two paths:

  SimSoc      the compiled program on the tProc emulator, for the whole tune-up with and without a
              line tail and for the EF calibration;
  fast_play   the same transmon and the same shots, but each gate as one superoperator, for the cases
              that need several tune-ups. test_fast_play_is_the_emulator ties it to the first path.

What a tuned gate is worth is the simulator's own error (`pulse_error`, `gate_errors`).
"""

import json
from dataclasses import asdict, replace
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from qicklab.analysis import gate_tuneup as fits
from qicklab.experiments import gate_tuneup as gt
from qicklab.experiments.gate_sequence import PULSE_PHASE_DEG, Gate
from qicklab.runs import gate_tuneup as runs
from tests.sim.device import SimSoc
from tests.sim.transmon import Transmon, channel_metrics, gate_errors, ideal_unitary
from tests.test_gate_sequence import ANHARM, FGE, area_gain, base_cfg, populations, random_names

CLOCK = 430.08
CODES = ("I", "X", "-X", "Y", "-Y")


# --- the fast path -----------------------------------------------------------------------------


def frame(levels, theta):
    z = np.exp(-1j * theta * levels)
    return np.outer(z, z.conj()).ravel()


class FastPlayer:
    """play_sequences with every gate as one superoperator of the simulated transmon."""

    def __init__(self, device, seed=0):
        self.dev, self.rng, self.words = device, np.random.default_rng(seed), {}

    def pulse(self, gate, factor=1.0):
        x = replace(gate, vz_deg=0.0).pulse() * factor * gate.gain / 2**15
        x = x / (1 + self.dev.compression * np.abs(x) ** 2)
        return self.dev._pulse_op(x, gate.freq_mhz - self.dev.f_ge, 0.0)

    def gate_words(self, gate):
        """Superoperators of CODES in the frame of the drive."""
        if gate not in self.words:
            d, cycle_us = self.dev, 1 / CLOCK
            S = self.pulse(gate)
            if gate.idle_cycles:
                S = d._idle_op(gate.idle_cycles * cycle_us, 0.0) @ S
            slot = 2 * np.pi * (gate.freq_mhz - d.f_ge) * gate.slot_cycles * cycle_us
            back = frame(d.levels, slot).conj()[:, None]
            out = [back * d._idle_op(gate.slot_cycles * cycle_us, 0.0)]
            back = back * frame(d.levels, np.deg2rad(gate.vz_deg)).conj()[:, None]
            for name in CODES[1:]:
                z = frame(d.levels, np.deg2rad(PULSE_PHASE_DEG[name]))
                out.append(back * z[:, None] * S * z.conj()[None, :])
            self.words[gate] = np.array(out)
        return self.words[gate]

    def populations(self, sequences, ef=None):
        d = self.dev
        out = np.empty((len(sequences), d.n))
        rows = {}
        for i, (gate, _) in enumerate(sequences):
            rows.setdefault(gate, []).append(i)
        for gate, index in rows.items():
            names = [sequences[i][1] for i in index]
            words = np.full((len(index), max(map(len, names))), -1)
            for row, seq in zip(words, names, strict=True):  # aligned at the readout
                codes = [CODES.index(n) for n in seq if n != "EF"]
                row[len(row) - len(codes) :] = codes
            v = np.repeat(d.thermal[None], len(index), 0)
            ops = self.gate_words(gate)
            for column in words.T:
                for code in range(5):
                    now = column == code
                    v[now] = v[now] @ ops[code].T
            for i, seq, x in zip(index, names, v, strict=True):
                if seq and seq[-1] == "EF":
                    x = self.pulse(ef) @ x
                out[i] = x[d.levels * (d.n + 1)].real
        return out / out.sum(1, keepdims=True)

    def play(self, soc, soccfg, cfg, sequences, shots, *, ef=None, every=(), **_):
        n_programs = 1 + sum(len(names) for _, names in sequences) // 7500
        iq, d = [], self.dev
        for i, p in enumerate(self.populations(sequences, ef)):
            n = shots * (n_programs if i in every else 1)
            level = (self.rng.random((n, 1)) > np.cumsum(p)[:-1]).sum(1)
            z = d.clouds[np.minimum(level, len(d.clouds) - 1)]
            iq.append(z + self.rng.normal(0, d.noise, (n, 2)) @ np.array([1, 1j]))
        return iq, {"programs": [[]] * n_programs}


class SplitPlayer(FastPlayer):
    """A qubit whose frequency is `split_mhz` apart for the two charge parities, half of the time each."""

    def __init__(self, device, split_mhz, seed=0):
        super().__init__(Transmon(**device), seed)
        self.half = [FastPlayer(Transmon(f_ge=FGE + s * split_mhz / 2, **device)) for s in (-1, 1)]

    def populations(self, sequences, ef=None):
        return sum(p.populations(sequences, ef) for p in self.half) / 2


class ChainPlayer(FastPlayer):
    """Every shot starts from what the shot before it left after `relax` T1 (levels 0 and 1).

    Six programs with the sequences `every` in each, as play_sequences plays them."""

    def __init__(self, device, relax, seed=0):
        super().__init__(device, seed)
        self.keep = np.exp(-relax)

    def play(self, soc, soccfg, cfg, sequences, shots, *, ef=None, every=(), **kwargs):
        d, p1 = self.dev, []
        thermal, step = d.thermal, d.n + 1
        for level in (0, 1):
            d.thermal = np.zeros_like(thermal)
            d.thermal[level * step] = 1
            p1.append(self.populations(sequences, ef)[:, 1:].sum(1))
        d.thermal = thermal
        rest = self.rng.permutation([i for i in range(len(sequences)) if i not in every])
        programs = [self.rng.permutation([*every, *part]) for part in np.array_split(rest, 6)]
        played, iq = [], [[] for _ in sequences]
        for order in programs:
            up = np.zeros(shots, bool)
            for i in order[-5:]:  # for the state the first one finds
                up = up & (self.rng.random(shots) < self.keep)
                up = self.rng.random(shots) < np.where(up, p1[1][i], p1[0][i])
            for i in order:
                up = up & (self.rng.random(shots) < self.keep)
                up = self.rng.random(shots) < np.where(up, p1[1][i], p1[0][i])
                noise = self.rng.normal(0, d.noise, (shots, 2)) @ [1, 1j]
                iq[i].append(d.clouds[up.astype(int)] + noise)
            played += [shots, len(order), *order]
        iq = [np.concatenate(z) for z in iq]
        return iq, {"programs": programs, "played": np.array(played)}


def pulse_error(dev, gate):
    """channel_metrics of one pulse, half of the phase correction before and half after it."""
    z = frame(dev.levels, -np.deg2rad(gate.vz_deg) / 2)
    S = FastPlayer(dev).gate_words(gate)[1]
    return channel_metrics(z.conj()[:, None] * S * z[None, :], ideal_unitary(["X"]))


def angle_and_phase(dev, gate):
    """(eps, zeta) of the pulse without decoherence, from its propagator."""
    x = replace(gate, vz_deg=0.0).pulse() * gate.gain / 2**15
    x = x / (1 + dev.compression * np.abs(x) ** 2)
    U = dev.unitaries(x, gate.freq_mhz - dev.f_ge)[0]
    moved = 2 * np.pi * (gate.freq_mhz - dev.f_ge) * gate.gate_cycles / CLOCK
    zeta = np.angle(U[1, 1] * U[0, 0].conj()) + moved + np.deg2rad(gate.vz_deg)
    return 2 * np.arctan2(abs(U[0, 1]), abs(U[0, 0])) - np.pi / 2, (zeta + np.pi) % (
        2 * np.pi
    ) - np.pi


def best_gate(dev, cycles, drags=np.linspace(0.6, 1.4, 17)):
    """The best the family (gain, drag, vz_deg) reaches, with everything about the device known."""
    found = []
    for drag in drags:
        g = Gate(
            dev.f_ge, round(area_gain(cycles)), cycles, drag=float(drag), anharm_mhz=dev.anharm
        )
        for _ in range(5):
            eps, zeta = angle_and_phase(dev, g)
            gain = round(g.gain / (1 + eps / fits.HALF_PI))
            g = replace(g, gain=gain, vz_deg=float(g.vz_deg - np.degrees(zeta)))
        found.append((pulse_error(dev, g)["total"], g))
    return min(found, key=lambda f: f[0])


def tune(dev, start, tmp_path, monkeypatch, fast=True, seed=0, ef=None, player=None, **cfg):
    soc = SimSoc(dev, seed=seed)
    cfg = base_cfg(start_gate=asdict(start), ef_gate=ef and asdict(ef), shots=200, tune_rounds=5) | cfg  # fmt: skip
    if fast:
        monkeypatch.setattr(gt, "play_sequences", (player or FastPlayer(dev, seed)).play)
    else:  # fewer circuits: the emulator takes about 15 ms for each sequence
        monkeypatch.setattr(gt, "N_TUNE", 16)
        monkeypatch.setattr(gt, "N_CHECK", 8)
    inst = gt.GateTuneup(
        soc=soc, soccfg=soc.soccfg, path="GateTuneup", outerFolder=f"{tmp_path}/", cfg=cfg
    )
    inst.acquire()
    return inst


def start_gate(cycles, off_mhz=0.0, scale=1.0, **kwargs):
    kwargs = {"drag": 1.0, "anharm_mhz": ANHARM} | kwargs
    return Gate(FGE + off_mhz, round(scale * area_gain(cycles)), cycles, **kwargs)


def test_fast_play_is_the_emulator():
    rng = np.random.default_rng(1)
    gate = start_gate(5, 0.7, 1.05, vz_deg=5.0, idle_cycles=2, drag=0.4)
    names = [random_names(40, rng) for _ in range(4)] + [["X", "X"]]
    dev = Transmon(reset=True, compression=0.1)
    fast = FastPlayer(dev).populations([(gate, n) for n in names])
    assert np.allclose(fast, populations(dev, gate, names), atol=2e-4)


# --- estimators --------------------------------------------------------------------------------


def sampled(p1, shots, rng):
    """Probability of 1 from shots, and its error, as state_probabilities gives it."""
    f = rng.binomial(shots, np.clip(p1, 0, 1)) / shots
    return f, np.sqrt((f * (1 - f) + 1 / shots) / shots)


def test_trains_give_angle_phase_and_frame_with_honest_errors():
    rng = np.random.default_rng(3)
    trains = gt.trains_up_to(8)
    pulls = []
    for _ in range(20):
        truth = rng.uniform(-0.12, 0.12, 3)
        d, err = [], []
        for _, kind, k in trains:
            s = train_by_matrices(kind, k, *truth) * 0.97
            (a, ea), (b, eb) = (sampled((1 + x) / 2, 300, rng) for x in (s, -s))
            d.append(a - b)
            err.append(np.hypot(ea, eb))
        fit = fits.fit_trains(trains, d, err)
        assert fit["ok"], fit["reason"]
        got = np.array([fit["eps"][0], fit["zeta"][0], fit["phi"]])
        pulls.append((got - truth) / [fit["eps_err"][0], fit["zeta_err"][0], fit["phi_err"]])
    pulls = np.array(pulls)
    print("pulls", pulls.mean(0), pulls.std(0))
    assert np.all(np.abs(pulls.mean(0)) < 0.65)
    assert np.all((pulls.std(0) > 0.6) & (pulls.std(0) < 1.4))


def train_by_matrices(kind, k, eps, zeta, phi):
    """The signal d of a train from 2x2 matrices, independent of the quaternions of the analysis."""
    sx, sy = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])

    def rz(a):
        return np.diag(np.exp([-0.5j * a, 0.5j * a]))

    def pulse(name):
        axis = {"X": sx, "-X": -sx, "Y": sy, "-Y": -sy}[name]
        half = (np.pi / 2 + eps) / 2
        turn = np.cos(half) * np.eye(2) - 1j * np.sin(half) * axis
        return rz(zeta / 2) @ turn @ rz(zeta / 2)

    p = []
    for names in fits.train_names(kind, k):
        U = np.eye(2)
        for name in names:
            U = (rz(phi) if name == "I" else pulse(name)) @ U
        p.append(abs(U[0, 0]) ** 2)
    return p[1] - p[0]


def test_a_phase_error_is_not_taken_for_an_angle_error():
    """Equal pulses with a phase error turn by more than their angle: k = 8 alone, read with the
    formula sin(4 k eps), reports an angle error that is not there."""
    zeta = 0.2
    trains = gt.trains_up_to(8)
    d = [train_by_matrices(kind, k, 0.0, zeta, 0.0) for _, kind, k in trains]
    alone = np.arcsin(d[trains.index((0, "angle", 8))]) / 32
    fit = fits.fit_trains(trains, d, np.full(len(d), 0.01))
    assert abs(alone) > 0.005
    assert abs(fit["eps"][0]) < 1e-5 and fit["zeta"][0] == pytest.approx(zeta, abs=1e-4)


def test_only_the_gain_scan_tells_a_three_quarter_turn():
    trains = gt.trains_up_to(8)
    d = [train_by_matrices(kind, k, np.pi, 0.05, 0.0) for _, kind, k in trains]
    err = np.full(len(d), 0.03)
    blind = fits.fit_trains(trains, d, err)
    assert blind["ok"] and abs(blind["eps"][0]) < 0.02
    x = np.array(gt.SCAN)
    scan = (x, np.sin(1.5 * np.pi / 2 * x * 2) ** 2, np.full(len(x), 0.03))
    fit = fits.fit_trains(trains, d, err, scan)
    assert fit["ok"] and fit["eps"][0] == pytest.approx(np.pi, abs=0.02)


def test_surface_step_has_honest_errors():
    rng = np.random.default_rng(5)
    pulls = []
    for _ in range(40):
        u = fits.design(3)
        u[[3, 6], :2] += rng.normal(
            0, 0.2, (2, 2)
        )  # changing drag also moves angle and phase a bit
        true = np.array([*rng.normal(0, 0.3, 2), rng.uniform(-0.6, 0.6)])
        # every circuit has its own curvatures, its minimum is the same
        c = np.array([0.1, 0.1, 0.12]) * rng.gamma(4, 1 / 4, (16, 3))
        y = 0.35 + ((u[:, None] - true) ** 2 * c).sum(-1) + rng.normal(0, 0.03, (len(u), 16))
        without = np.array([np.delete(y, i, 1).mean(1) for i in range(16)])
        fit = fits.fit_surface(u, y.mean(1), without, [0.1, 0.1], [1.0, 1.0])
        pulls.append((fit["step"] - true) / fit["step_err"])
    pulls = np.array(pulls)
    print("pulls", pulls.mean(0), pulls.std(0))
    assert np.all(np.abs(pulls.mean(0)) < 0.5)
    assert np.all((pulls.std(0) > 0.6) & (pulls.std(0) < 1.5))


def test_an_open_slope_is_not_convergence():
    """Noise hides slope and curvature, so the step is small; what could be left is not."""
    u = fits.design(3)
    rng = np.random.default_rng(1)
    for noise, done in ((0.25, False), (0.01, True)):
        y = 0.35 + 0.1 * (u[:, None, :2] ** 2).sum(-1) + rng.normal(0, noise, (len(u), 16))
        without = np.array([np.delete(y, i, 1).mean(1) for i in range(16)])
        fit = fits.fit_surface(u, y.mean(1), without, [0.1, 0.1], [1.0, 1.0])
        assert (fit["left"][2] < gt.DONE * 0.35) == done


def test_benchmark_has_honest_errors_and_finds_leakage():
    """Paired circuits of a gate with known error and leakage, |2> read as 1."""
    rng = np.random.default_rng(6)
    m = np.array([1, 20, 50, 100, 200])
    r, leak = 2e-3, 1e-3  # per Clifford
    pulls = []
    for _ in range(24):
        inside = 1 - (1 - np.exp(-2 * leak * m[:, None])) / 2 * np.ones(8)  # as much comes back
        d = np.exp(-(2 * r + leak) * m[:, None]) * np.ones(8)
        shots = 400
        p0 = np.stack([(inside + d) / 2, (inside - d) / 2], -1)
        f = rng.binomial(shots, p0) / shots
        out_err = np.full(d.shape, np.sqrt(0.5 / shots))
        b = fits.benchmark(m, f[..., 0] - f[..., 1], 1 - f.sum(-1), out_err)
        true = (r + leak) / fits.GATES_PER_CLIFFORD
        pulls.append(((b["error"] - true) / b["error_err"], b["leakage"] / b["leakage_err"]))
    pulls = np.array(pulls)
    print("pull", pulls[:, 0].mean(), pulls[:, 0].std(), "leakage / error", pulls[:, 1].mean())
    assert abs(pulls[:, 0].mean()) < 0.7 and 0.5 < pulls[:, 0].std() < 1.6
    assert pulls[:, 1].mean() > 5


# --- the whole tune-up through the compiled program --------------------------------------------


def test_tuneup_through_the_compiled_program(tmp_path, monkeypatch):
    """Frequency 0.8 MHz off, drive 6 % too strong, decay, thermal population, noisy readout."""
    dev = Transmon(t1_us=2, tphi_us=3, p_th=0.03, reset=True, noise=0.5)
    x = tune(
        dev, start_gate(5, 0.8, 1.06), tmp_path, monkeypatch, fast=False, tune_rounds=2, shots=300
    )
    x.display()
    x.save_data()
    assert x.status == "tuned", x.reason
    best, g = best_gate(dev, 5)
    assert abs(x.gate.freq_mhz - FGE) < 4 * x.gate_err["freq_mhz"] + 0.02
    assert abs(x.gate.gain - g.gain) < 4 * x.gate_err["gain"] + 0.003 * g.gain
    assert pulse_error(dev, x.gate)["total"] < 1.05 * best
    assert x.error == pytest.approx(best, abs=4 * x.error_err)


def test_tuneup_with_a_line_tail(tmp_path, monkeypatch):
    """A tail of 5 % of the area in phase and 5 % in quadrature, 3 ns long."""
    dev = Transmon(t1_us=1.5, tphi_us=2.5, p_th=0.02, reset=True, tail=(0.003, 0.05 + 0.05j))
    x = tune(dev, start_gate(5, 0.5), tmp_path, monkeypatch, fast=False, tune_rounds=1, shots=300)
    assert x.status in ("tuned", "not converged"), x.reason
    rng = np.random.default_rng(9)
    names = [random_names(10, rng, 0.0) for _ in range(6)]

    def coherent(gate):
        e = gate_errors(dev, base_cfg(), gate, names)
        return np.mean([k["coherent"] + k["leakage"] for k in e]) / 10

    without = best_gate(Transmon(), 5)[1]
    print("coherent + leakage", coherent(without), "->", coherent(x.gate))
    assert coherent(x.gate) < 0.2 * coherent(without)


# --- cases on the fast path --------------------------------------------------------------------

DECAY = {"t1_us": 10, "tphi_us": 20, "p_th": 0.02}


def test_tuneup_with_compression(tmp_path, monkeypatch):
    dev = Transmon(**DECAY, compression=0.15)
    x = tune(dev, start_gate(5, -0.6, 0.95), tmp_path, monkeypatch)
    best, g = best_gate(dev, 5)
    assert g.gain > 1.01 * best_gate(Transmon(**DECAY), 5)[1].gain  # it does compress
    assert x.status == "tuned", x.reason
    assert pulse_error(dev, x.gate)["total"] < 1.05 * best


@pytest.mark.parametrize("two", [1.0 + 0.2j, -1.0 - 0.2j])
def test_leakage_hidden_in_the_readout_is_still_tuned_away(two, tmp_path, monkeypatch):
    """|2> on top of |1> or of |0>, no EF pulse, a start without derivative part."""
    dev = Transmon(**DECAY, clouds=(-1.0, 1.0, two))
    start = start_gate(4, 0.3, drag=0.4)
    x = tune(dev, start, tmp_path, monkeypatch)
    best, _ = best_gate(dev, 4)
    before, after = (pulse_error(dev, g) for g in (x.start, x.gate))
    print("leakage", before["leakage"], "->", after["leakage"], x.status)
    assert before["leakage"] > 1e-3 and after["leakage"] < 0.1 * before["leakage"]
    assert after["total"] < 1.2 * best


def test_a_tuned_gate_is_left_alone(tmp_path, monkeypatch):
    dev = Transmon(**DECAY)
    start = best_gate(dev, 8)[1]
    x = tune(dev, start, tmp_path, monkeypatch)
    assert x.status in ("unchanged", "tuned"), x.reason
    for knob, err in x.gate_err.items():
        if np.isfinite(err):
            assert abs(getattr(x.gate, knob) - getattr(start, knob)) < 4 * err + 1e-9
    assert pulse_error(dev, x.gate)["total"] < 1.03 * pulse_error(dev, start)["total"]


def test_three_times_the_gain_is_found_and_corrected(tmp_path, monkeypatch):
    """With 3 pi / 2 pulses every train and every random circuit looks perfect."""
    dev = Transmon(**DECAY)
    x = tune(dev, start_gate(14, scale=3.0), tmp_path, monkeypatch, tune_rounds=2)
    assert x.status in ("tuned", "not converged"), x.reason
    assert x.gate.gain == pytest.approx(area_gain(14), rel=0.02)


@pytest.mark.parametrize("jump_mhz", [0.3, -0.3])
def test_a_frequency_that_moves_before_the_check_is_not_tuned(jump_mhz, tmp_path, monkeypatch):
    player, check = FastPlayer(Transmon(**DECAY)), gt.GateTuneup._check

    def jump_and_check(self, *args):
        player.dev, player.words = Transmon(f_ge=FGE + jump_mhz, **DECAY), {}
        check(self, *args)

    monkeypatch.setattr(gt.GateTuneup, "_check", jump_and_check)
    x = tune(player.dev, start_gate(10, 0.5), tmp_path, monkeypatch, player=player)
    assert x.status == "not converged" and "MHz off the qubit" in x.reason
    d = x.data["data"]
    off = x.gate.freq_mhz - FGE - jump_mhz
    assert d["check_offset_mhz"] == pytest.approx(off, abs=5 * d["check_offset_mhz_err"])


def test_a_parity_splitting_is_named(tmp_path, monkeypatch):
    player = SplitPlayer(DECAY, 1.2)
    x = tune(player.dev, start_gate(10), tmp_path, monkeypatch, player=player)
    assert x.status == "failed" and "charge parity" in x.reason


@pytest.mark.parametrize("relax", [5.5, 3.0, 1.5])
def test_a_short_relax_delay_is_seen_in_the_shots(relax, tmp_path, monkeypatch):
    dev = Transmon(**DECAY)
    x = tune(dev, start_gate(10, 0.3), tmp_path, monkeypatch, player=ChainPlayer(dev, relax))
    d = x.data["data"]
    left, err = np.exp(-relax), 4 * d["left_over_err"]
    assert 0.9 * left - err < d["left_over"] < 1.25 * left + err
    if relax < 2:
        assert x.status == "failed" and "no verdict" in x.reason and x.gate == x.start
    else:
        assert x.status == "tuned", x.reason
        assert ("relax_delay is only" in x.reason) == (relax < 5)


@pytest.mark.parametrize(
    "device, start",
    [
        ({"f_ge": FGE - 120}, {}),  # the tone is many linewidths of the pulse away
        ({"rabi_mhz": 0.2}, {}),  # no drive
        ({"clouds": (0.0, 0.05, 0.05)}, {}),  # no readout
    ],
)
def test_a_hopeless_start_is_reported(device, start, tmp_path, monkeypatch):
    dev = Transmon(**DECAY, **device)
    x = tune(dev, start_gate(10, **start), tmp_path, monkeypatch)
    x.display()
    x.save_data()
    assert x.status == "failed" and x.reason
    assert x.gate == x.start and np.isnan(x.error)


# --- EF calibration and hand-over --------------------------------------------------------------


def context(dev, tmp_path, seed=0):
    soc = SimSoc(dev, seed=seed)
    sigma = 0.02
    gain = (
        2**15 / 100 / 4 / (sigma * np.sqrt(np.pi))
    )  # pi/2 Gaussian of standard deviation sigma / sqrt 2
    return SimpleNamespace(
        soc=soc, soccfg=soc.soccfg, config=base_cfg(), outerFolder=f"{tmp_path}/", qubit_frequency_center=FGE,
        pi2_gain=gain, qubit_sigma=sigma, qubit_flattop=None, working_config=lambda c: base_cfg(**c),
    )  # fmt: skip


EF_PARAMS = {"anharm_mhz": -200, "ef_span_mhz": 40, "ef_points": 31, "ef_cycles": 40, "shots": 100,
             "relax_delay": 100}  # fmt: skip
TUNE_PARAMS = {"gate_cycles": 10, "idle_cycles": 0, "anharm_mhz": None, "ef": None, "start": None,
               "shots": 200, "rounds": 3, "relax_delay": 100}  # fmt: skip


def test_ef_calibration_through_the_compiled_program(tmp_path):
    """The given qubit frequency is 1.5 MHz too low; the anharmonicity must not take that over."""
    dev = Transmon(f_ge=FGE + 1.5, anharm=-188.0, t1_us=40, tphi_us=60, p_th=0.02, reset=True)
    r = runs.run_ef_calibration(context(dev, tmp_path), EF_PARAMS)
    assert r["anharm_mhz"] == pytest.approx(-188.0, abs=0.5)
    with h5py.File(next(tmp_path.rglob("*.h5"))) as f:
        assert f["f01_mhz"][()] == pytest.approx(FGE + 1.5, abs=4 * f["f01_mhz_err"][()] + 0.02)
        assert f["anharm_mhz_err"][()] > f["f01_mhz_err"][()] > 0
    p = FastPlayer(dev).populations([(start_gate(10), ["X", "X", "EF"])], Gate(**r["ef"]))
    assert p[0, 2] > 0.93
    saved = json.loads(open(r["file"], encoding="utf-8").read())
    assert saved["ef"] == json.loads(json.dumps(r["ef"]))


def test_ef_calibration_names_the_length_a_weak_line_needs(tmp_path):
    ctx = context(Transmon(), tmp_path)
    ctx.pi2_gain *= 30
    with pytest.raises(ValueError, match="ef_cycles=") as err:
        runs.run_ef_calibration(ctx, EF_PARAMS)
    need = int(str(err.value).split("ef_cycles=")[1].split()[0])
    gain = np.sqrt(2) * runs._area_gain(ctx, need)
    assert 0.95 * 32767 < gain <= 32767


def test_ef_calibration_says_when_there_is_no_line(tmp_path, monkeypatch):
    dev = Transmon(anharm=-320.0, **DECAY)
    monkeypatch.setattr(gt, "play_sequences", FastPlayer(dev).play)
    r = runs.run_ef_calibration(context(dev, tmp_path), EF_PARAMS)
    assert r["ef"] is None and np.isnan(r["anharm_mhz"])


class TwoParities:
    """The 1-2 line lies `split` higher for half of the shots."""

    def __init__(self, split):
        self.players = [
            FastPlayer(Transmon(anharm=-190.0 + x, **DECAY)) for x in (-split / 2, split / 2)
        ]

    def play(self, *args, **kwargs):
        (iq, *rest), (other, *_) = (p.play(*args, **kwargs) for p in self.players)
        return np.where(np.arange(np.shape(iq)[1]) % 2, iq, other), *rest


@pytest.mark.parametrize("split, share", [(8, 0.81), (16, 0.42), (32, 0.5)])
def test_a_split_1_2_line_is_not_a_good_pulse(split, share, tmp_path, monkeypatch, capsys):
    """Split by 32 MHz the pulse drives one parity only, and the anharmonicity is 16 MHz off."""
    monkeypatch.setattr(gt, "play_sequences", TwoParities(split).play)
    r = runs.run_ef_calibration(context(Transmon(), tmp_path), EF_PARAMS | {"shots": 300})
    with h5py.File(next(tmp_path.rglob("*.h5"))) as f:
        assert f["rabi_moved"][()] == pytest.approx(share, abs=0.08)
    said = capsys.readouterr().out
    if split < 10:
        assert (
            r["anharm_mhz"] == pytest.approx(-190.0, abs=1.5)
            and "WARNING: the pulse moves only" in said
        )
    else:
        assert r["ef"] is None and "failed: the best pulse moves only" in said


def test_the_errors_of_the_1_2_fits_and_a_full_pulse():
    """Shots divided between two levels scatter most on the flanks of the line."""
    rng, pulse_us, f, g = (
        np.random.default_rng(0),
        0.093,
        np.linspace(-40, 40, 41),
        np.linspace(0, 2.2, 21),
    )

    def shots(p):
        k = rng.random((len(p), 200)) < np.asarray(p)[:, None]
        return (
            5 + (3j - 2) * k + rng.normal(size=k.shape) + 1j * rng.normal(size=k.shape)
        ) * np.exp(0.7j)

    pulls = []
    for _ in range(40):
        line = fits.fit_ef_line(f, shots(np.exp(-(((f - 3) / 6) ** 2) / 2)), pulse_us)
        rabi = fits.fit_ef_rabi(g, shots(np.sin(np.pi / 2 * g / 1.1) ** 2), shots(0 * g))
        assert line["ok"] and rabi["ok"] and not rabi["warning"]
        pulls.append([(line["f"] - 3) / line["f_err"], (rabi["gain"] - 1.1) / rabi["gain_err"],
                      (rabi["moved"] - 1) / rabi["moved_err"]])  # fmt: skip
    assert np.all(np.abs(np.mean(pulls, 0)) < 0.55) and np.all(np.abs(np.std(pulls, 0) - 1) < 0.35)


def test_ef_calibration_refuses_a_sweep_over_the_0_1_line(tmp_path):
    with pytest.raises(ValueError, match="0-1 line"):
        runs.run_ef_calibration(context(Transmon(), tmp_path), EF_PARAMS | {"anharm_mhz": -30})


def test_an_anharmonicity_without_a_measured_f01_has_no_error(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(gt, "play_sequences", FastPlayer(Transmon(anharm=-190.0, **DECAY)).play)
    monkeypatch.setattr(gt.EFCalibration, "_f01", lambda self: (np.nan, np.nan))
    r = runs.run_ef_calibration(context(Transmon(), tmp_path), EF_PARAMS)
    assert r["anharm_mhz"] == pytest.approx(-190.0, abs=1)
    assert "against the given f01" in capsys.readouterr().out
    with h5py.File(next(tmp_path.rglob("*.h5"))) as f:
        assert np.isnan(f["anharm_mhz_err"][()])


def test_run_hands_over_gates_that_benchmarking_loads(tmp_path, monkeypatch):
    dev = Transmon(t1_us=5, tphi_us=10, p_th=0.02)
    ef = Gate(FGE + ANHARM, round(np.sqrt(2) * area_gain(20)), 20)
    source = tmp_path / "ef_gates.json"
    source.write_text(json.dumps({"gates": [], "ef": asdict(ef)}), encoding="utf-8")
    monkeypatch.setattr(gt, "play_sequences", FastPlayer(dev).play)
    params = TUNE_PARAMS | {"gate_cycles": (8, 12), "ef": str(source)}
    results = runs.run_gate_tuneup(context(dev, tmp_path), params)
    (path,) = tmp_path.glob("GateTuneup/*/*_gates.json")
    saved = json.loads(path.read_text(encoding="utf-8"))
    gates = [Gate(**g) for g in saved["gates"]]
    assert [g.gate_cycles for g in gates] == [8, 12]
    assert gates == [Gate(**r["gate"]) for r in results]
    assert Gate(**saved["ef"]) == ef
    for g in gates:
        assert pulse_error(dev, g)["total"] < 1.15 * best_gate(dev, g.gate_cycles)[0]


def test_run_needs_an_anharmonicity_and_refuses_too_much_gain(tmp_path):
    ctx = context(Transmon(), tmp_path)
    with pytest.raises(ValueError, match="anharm_mhz"):
        runs.run_gate_tuneup(ctx, TUNE_PARAMS)
    ctx.pi2_gain *= 5
    with pytest.raises(ValueError, match="the DAC ends"):
        runs.run_gate_tuneup(ctx, TUNE_PARAMS | {"anharm_mhz": -200, "gate_cycles": 4})
