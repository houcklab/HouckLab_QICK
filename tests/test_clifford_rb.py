"""Randomized benchmarking: circuits, analysis, and whole runs on the simulated transmon.

The runs go through run_clifford_rb: the compiled programs play on the tProc emulator and drive the
4-level transmon of tests/sim/transmon.py, whose own error per gate (`gate_errors`) is the truth.
"""

import json
from dataclasses import asdict

import h5py
import numpy as np
import pytest

from qicklab.analysis import clifford_rb as rb
from qicklab.core.context import Context
from qicklab.experiments import clifford_rb as crb
from qicklab.experiments import gate_sequence as gs
from qicklab.experiments.clifford_rb import CliffordRB
from qicklab.experiments.gate_sequence import Gate, GateSequenceProgram
from qicklab.runs.clifford_rb import rb_gates, run_clifford_rb
from tests.sim import transmon as sim
from tests.sim.device import SimSoc
from tests.sim.transmon import Transmon, gate_errors
from tests.test_gate_sequence import base_cfg, make_gate
from tests.test_gate_tuneup import ChainPlayer, FastPlayer, SplitPlayer

SLOT_US = 10 / 430.08
STEP = dict(
    gates=None, gate_cycles=None, idle_cycles=0, gain=None, drag=0.0, detuning_mhz=0.0, vz_deg=0.0,
    anharm_mhz=-200.0, lengths=None, circuits=20, purity_circuits=6, shots=200, passes=1, seed=0,
    relax_delay=100, t1_us=10.0, t2_us=15.0,
)  # fmt: skip


# --- circuits --------------------------------------------------------------------------------


def test_the_clifford_group():
    assert len({tuple(np.round(U * np.exp(-1j * np.angle(U[np.abs(U) > 0.4][0])), 6).ravel())
                for U in rb._U}) == 24  # fmt: skip
    assert rb.GATES_PER_CLIFFORD == 53 / 24
    for a, b in [(3, 17), (23, 5), (11, 11)]:
        assert rb.clifford_index(rb._U[b] @ rb._U[a]) == rb.MULT[a, b]
    assert np.all(rb.MULT[np.arange(24), rb.INV] == 0)


def test_circuits_end_in_their_target_and_the_tomography_reads_the_axes():
    c = rb.circuit_set([1, 7, 40], 4, [1, 20], 3, seed=5)
    assert len(c.names) == 3 * 4 + 2 * 3 * 6
    for names, target in zip(c.names, c.target, strict=True):
        if target >= 0:
            assert abs(rb.unitary(names)[target, 0]) ** 2 == pytest.approx(1)
    # over a circuit's six turns the Bloch vector has length 1 and +- turns read opposite values
    p0 = np.array([abs(rb.unitary(n)[0, 0]) ** 2 for n in c.names[12:]]).reshape(-1, 6)
    assert np.allclose(p0[:, 0::2] + p0[:, 1::2], 1)
    assert np.allclose(((p0[:, 0::2] - p0[:, 1::2]) ** 2).sum(1), 1)
    assert c.names == rb.circuit_set([1, 7, 40], 4, [1, 20], 3, seed=5).names


def test_paired_circuits_differ_only_in_the_recovery():
    """So P0 of the two adds up to 1 whatever unitary error the random part collected."""
    c = rb.circuit_set([9], 6, seed=2, paired=True)
    assert c.circuit.tolist() == [0, 0, 1, 1, 2, 2] and c.target.tolist() == [0, 1] * 3
    error = rb._pi2(0.3) @ rb._pi2(1.1)
    for a, b in zip(c.names[::2], c.names[1::2], strict=True):
        n = next(i for i, (x, y) in enumerate(zip([*a, None], [*b, None], strict=False)) if x != y)
        assert n >= 9  # at least one pulse per random Clifford is common
        p0 = [abs((rb.unitary(s[n:]) @ error @ rb.unitary(s[:n]))[0, 0]) ** 2 for s in (a, b)]
        assert sum(p0) == pytest.approx(1)
    with pytest.raises(ValueError, match="even number"):
        rb.circuit_set([9], 5, paired=True)


# --- readout ---------------------------------------------------------------------------------


def shots_of(p, clouds, n, rng, noise=0.35):
    level = (rng.random((n, 1)) > np.cumsum(p)[:-1]).sum(1)
    return np.asarray(clouds)[level] + rng.normal(0, noise, (n, 2)) @ np.array([1, 1j])


def test_populations_after_the_assignment_matrix():
    rng = np.random.default_rng(0)
    clouds = (-1, 0.2, 0.3 + 1.1j)  # overlapping on purpose
    r = rb.calibrate_readout(*(shots_of(p, clouds, 50000, rng) for p in np.eye(3)))
    assert r.reads_two and r.assign[0, 0] < 0.98
    p, err = rb.state_probabilities(shots_of([0.7, 0.1, 0.2], clouds, 50000, rng), r)
    assert np.all(np.abs(p - [0.7, 0.1, 0.2]) < 4 * np.hypot(err, 0.002))
    assert p.sum() == pytest.approx(1)


def test_a_hidden_level_two_is_noticed():
    rng = np.random.default_rng(0)
    r = rb.calibrate_readout(*(shots_of(p, (-1, 1, 1.05), 5000, rng) for p in np.eye(3)))
    assert not r.reads_two and "not told from" in r.note
    p, _ = rb.state_probabilities(shots_of([0.3, 0.7, 0], (-1, 1, 1.05), 50000, rng), r)
    assert p == pytest.approx([0.3, 0.7], abs=0.02)


def test_a_level_two_that_reads_like_zero_is_noticed():
    """Half of its shots go to the center of 2 by chance, and those of 1 never do."""
    rng = np.random.default_rng(0)
    for _ in range(10):
        r = rb.calibrate_readout(*(shots_of(p, (-1, 1, -1), 1000, rng) for p in np.eye(3)))
        assert not r.reads_two and "not told from |0>" in r.note


# --- errors of the estimates -----------------------------------------------------------------


def test_leakage_that_scatters_like_speckle_is_not_read_low():
    """Weights from the scatter of each length would favor the lengths that came out low."""
    rng, m = np.random.default_rng(0), np.array([1.0, 60, 150, 300, 450, 600])
    decay, found, naive = (1e-4, 5e-5), [], []
    for _ in range(200):
        y = rb.leakage_model(m, 1e-3, 1.1e-3, 0.0) * rng.exponential(size=(10, 6))
        y = y + rng.normal(0, 0.005, y.shape)
        mean, shot, seen = y.mean(0), np.full(6, 0.005**2 / 10), y.var(0, ddof=1) / 10
        se = rb._outside_errors(m, mean, shot, seen, decay, 10)
        found.append(rb.fit_leakage(m, mean, se, decay))
        naive.append(rb.fit_leakage(m, mean, np.sqrt(np.maximum(shot, seen)), decay))
    assert np.mean([f["L1"] for f in found]) == pytest.approx(1e-3, rel=0.05)
    assert np.mean([f["L1"] for f in naive]) < 0.9e-3


class SlotPlayer:
    """Plays circuits with the superoperators of single slots, taken from the compiled program:
    the same physics as SimSoc without idles and tails, fast enough for many repetitions."""

    def __init__(self, device, gate):
        catch, names = sim._Catch(), list(rb.GATE_U)
        soc = SimSoc(catch)
        GateSequenceProgram(soc.soccfg, base_cfg(shots=3), [(gate, [n]) for n in names]).acquire(
            soc
        )
        ends = [p.t_us for p in catch.block.pulses if p.gen == 0]
        drive = [p for p in catch.block.pulses if p.gen == 1]
        slot = gate.slot_cycles / 430.08
        ops = [
            device.channel([p for p in drive if end - slot - 1e-6 < p.t_us < end - 1e-6],
                           end - slot, end, gate.freq_mhz, gate.vz_deg * (n != "I"), gate.vz_deg)
            for n, end in zip(names, ends, strict=True)
        ]  # fmt: skip
        ops.append(np.eye(device.n**2))
        self.pairs = np.array([[b @ a for b in ops] for a in ops]).reshape(-1, *ops[0].shape)
        self.code = {n: i for i, n in enumerate(names)}
        self.device, self.slot, self.idle = device, slot, None

    def populations(self, circuits):
        n = max(map(len, circuits)) + 1
        n += n % 2
        index = np.full((len(circuits), n), len(self.code))
        for row, names in zip(index, circuits, strict=True):
            row[n - len(names) :] = [self.code[x] for x in names]
        v = np.tile(self.device.thermal, (len(circuits), 1))[..., None]
        for pair in (index[:, 0::2] * (len(self.code) + 1) + index[:, 1::2]).T:
            v = self.pairs[pair] @ v
        return v[:, :: self.device.n + 1, 0].real

    def record(self, lengths, seed, shots=300, prepared=3, purity=8, t1_us=None):
        rng = np.random.default_rng(seed)
        clouds, noise = self.device.clouds, self.device.noise
        cal = [shots_of(p, clouds, 5000, rng, noise) for p in np.eye(3)[:prepared]]
        c = rb.circuit_set(lengths, 20, np.maximum(1, lengths // 2), purity, seed, paired=True)

        def play(p):
            p = np.clip(np.c_[p[:, :2], p[:, 2:].sum(1)], 0, 1)
            return np.array([shots_of(q / q.sum(), clouds, shots, rng, noise) for q in p])

        idle = None
        if t1_us:
            t, sequences = crb.coherence_sequences(None, self.slot, t1_us)
            if self.idle is None:
                self.idle = self.populations([names for _, names in sequences])
            iq = np.split(play(self.idle), [len(t) + 1, 2 * len(t) + 1])
            idle = dict(zip(("t_us", "iq_t1", "iq_plus", "iq_minus"), (t, *iq), strict=True))
        iq = play(self.populations(c.names))
        return rb.analyze_record(iq, c, rb.calibrate_readout(*cal), self.slot, idle)


def test_quoted_errors_are_the_scatter_of_the_estimates():
    """An over-rotated gate at T1 = 10 us, 24 repetitions with new circuits and new shots."""
    dev, gate = Transmon(t1_us=10.0, tphi_us=60.0, noise=0.35), make_gate(10, 1.0408, drag=0.5)
    errors = gate_errors(dev, base_cfg(), gate, rb.CLIFFORDS)
    truth = {k: np.mean([e[k] for e in errors]) / rb.GATES_PER_CLIFFORD for k in errors[0]}
    player = SlotPlayer(dev, gate)
    fits = [player.record(np.array([1, 26, 65, 130, 195, 261]), seed) for seed in range(24)]
    for name, key in (("error", "total"), ("incoherent",) * 2, ("coherent",) * 2, ("leakage",) * 2):
        pull = [(f[f"{name}_per_gate"] - truth[key]) / f[f"{name}_per_gate_err"] for f in fits]
        assert 0.5 < np.std(pull, ddof=1) < 1.45, name  # 24 values: 1 +- 0.15, larger with tails
        assert abs(np.mean(pull)) < 0.7, name


def test_a_rate_that_differs_between_shots_is_averaged():
    """The slope at zero is the average error. Half of the shots with 1e-3 and half with 4e-3, or a detuning that is
    normal from shot to shot: one exponential reads up to 40 % low. One rate: the plain fit, and its error."""
    rng, m, se = np.random.default_rng(4), np.array([1, 5, 15, 60, 150, 300, 450, 600.0]), 0.004
    two = (rb.decay_model(m, 1e-3, 1.0) + rb.decay_model(m, 4e-3, 1.0)) / 2
    x, w = np.polynomial.hermite_e.hermegauss(21)
    normal = (w / w.sum()) @ [rb.decay_model(m, 2.5e-3 * a**2, 1.0) for a in x]
    assert rb.decay_model(m, 2.5e-3, 1.0, 2.0) == pytest.approx(normal, abs=0.01)
    for truth, spread in ((two, True), (normal, True), (rb.decay_model(m, 2.5e-3, 1.0), False)):
        fits = [
            rb.fit_contrast(m, truth + se * rng.normal(size=8), np.full(8, se)) for _ in range(60)
        ]
        r, err = np.array([(f["r"], f["r_err"]) for f in fits]).T
        plain = rb._fit_decay_model(m, truth, np.full(8, se), 2e-3, 1.5)[1][0]
        inside = np.mean(np.abs(r - 2.5e-3) < 2 * err)
        print(
            f"r {r.mean():.2e} +- {np.median(err):.1e}, inside 2 errors {inside:.2f}; one rate {plain:.2e}"
        )
        assert r.mean() == pytest.approx(2.5e-3, rel=0.12) and inside > 0.8
        assert (np.mean([f["spread"] > 0 for f in fits]) > 0.9) == spread
        assert (plain < 0.9 * 2.5e-3) == spread


def test_the_leakage_limit_holds_for_strong_leakage():
    """9.3 ns without a derivative part: leakage adds with random phases, so that a few circuits hold
    most of it and the usual set of ten pairs per length misses them."""
    dev, gate = Transmon(t1_us=10.0, tphi_us=20.0, noise=0.35), make_gate(4, vz_deg=11.0)
    errors = gate_errors(dev, base_cfg(), gate, rb.CLIFFORDS)
    truth = np.mean([e["leakage"] for e in errors]) / rb.GATES_PER_CLIFFORD
    player, m = SlotPlayer(dev, gate), np.array([1, 50, 120, 240, 360, 480])
    fits = [player.record(m, seed, purity=0, t1_us=10.0) for seed in range(40)]
    below = np.mean([f["leakage_per_gate_upper95"] < truth for f in fits])
    pull = [(f["leakage_per_gate"] - truth) / f["leakage_per_gate_err"] for f in fits]
    print(
        f"leakage {truth:.2e}, limit below it: {below}, pull {np.mean(pull):.2f} {np.std(pull):.2f}"
    )
    assert below < 0.2  # 95 % limit: 2 of 40 on average


@pytest.mark.parametrize("two", [1.0, 2.0j, -1.0])
def test_without_a_reference_for_level_two_there_is_no_leakage_limit(two):
    """|2> may read as 1, half and half, or as 0: the total is a range that holds the true one."""
    dev, gate = Transmon(t1_us=10.0, tphi_us=60.0, noise=0.35, clouds=(-1, 1, two)), make_gate(5, vz_deg=9.5)  # fmt: skip
    errors = gate_errors(dev, base_cfg(), gate, rb.CLIFFORDS)
    truth = {k: np.mean([e[k] for e in errors]) / rb.GATES_PER_CLIFFORD for k in errors[0]}
    assert truth["leakage"] > 3e-4
    fit = SlotPlayer(dev, gate).record(np.array([1, 50, 130, 260, 390, 520]), 0, prepared=2)
    assert fit["rb_ok"] and not fit["leakage_ok"]
    assert np.isnan(fit["leakage_per_gate"]) and np.isnan(fit["leakage_per_gate_upper95"])
    err = fit["error_per_gate_err"]
    assert (
        fit["error_per_gate_low"] - 3 * err < truth["total"] < fit["error_per_gate_high"] + 3 * err
    )
    text = crb.report(fit, asdict(gate), gate.slot_cycles / 430.08)
    assert fit["conditional"] and fit["conditional"] in text and "depending on how" in text
    assert "leakage  " not in text


# --- whole runs ------------------------------------------------------------------------------


def context(device, folder):
    soc = SimSoc(device, seed=1)
    sigma = 0.02  # a Gaussian pi/2 pulse at a peak Rabi rate of 100 MHz * gain / 2^15
    pi2 = round(2**15 / 4 / device.rabi_mhz / (sigma * np.sqrt(np.pi)))
    return Context(
        soc=soc, soccfg=soc.soccfg, yoko=None, config=base_cfg(), outerFolder=f"{folder}/",
        Qubit_Readout=1, Qubit_Pulse=1, Qubit_Parameters={}, start_voltage=0.0, yoko_fixed=True,
        cavity_min=True, cavity_gain=1500, resonator_frequency_center=7000.0, qubit_gain=2 * pi2,
        pi2_gain=pi2, qubit_frequency_center=2600.0, qubit_sigma=sigma, qubit_flattop=None,
    )  # fmt: skip


def measure(device, folder, **step):
    ctx = context(device, folder)
    gates, _ = rb_gates(ctx, STEP | step)
    errors = gate_errors(device, base_cfg(), gates[0], rb.CLIFFORDS)
    truth = {k: np.mean([e[k] for e in errors]) / rb.GATES_PER_CLIFFORD for k in errors[0]}
    return run_clifford_rb(ctx, STEP | step)[0]["data"], truth


def near(fit, name, truth, sigmas=3.5):
    value, err = fit[f"{name}_per_gate"], fit[f"{name}_per_gate_err"]
    assert abs(value - truth) < sigmas * err, f"{name}: {value:.3g} +- {err:.1g}, true {truth:.3g}"


def test_a_good_gate_is_at_its_coherence_limit(tmp_path):
    """Also the absent case: no coherent error and no leakage are seen, and leakage gets a limit."""
    fit, truth = measure(Transmon(t1_us=10.0, tphi_us=60.0, noise=0.35), tmp_path,
                         gate_cycles=10, drag=0.5)  # fmt: skip
    limit = rb.coherence_limit(SLOT_US, 10.0, 15.0)
    assert truth["total"] == pytest.approx(limit, rel=0.01)
    assert fit["rb_ok"] and fit["purity_ok"] and fit["coherence_ok"] and fit["reads_two"]
    near(fit, "error", limit)
    near(fit, "incoherent", limit)
    near(fit, "coherent", 0.0)
    assert fit["error_per_gate_err"] < 0.08 * limit
    assert abs(fit["t1_us"] - 10) < 3.5 * fit["t1_us_err"]
    assert abs(fit["t2e_us"] - 15) < 3.5 * fit["t2e_us_err"]
    assert abs(fit["coherence_limit_per_gate"] - limit) < 3.5 * fit["coherence_limit_per_gate_err"]
    near(fit, "leakage", truth["leakage"])
    assert truth["leakage"] < fit["leakage_per_gate_upper95"] < 0.03 * limit


def test_an_over_rotation_is_a_coherent_error(tmp_path):
    dev = Transmon(t1_us=10.0, tphi_us=60.0, noise=0.35)
    gain = round(1.05 * rb_gates(context(dev, tmp_path), STEP | dict(gate_cycles=10))[0][0].gain)
    fit, truth = measure(dev, tmp_path, gate_cycles=10, gain=gain, drag=0.5)
    assert truth["coherent"] > truth["incoherent"]
    for name, key in (("error", "total"), ("incoherent",) * 2, ("coherent",) * 2):
        near(fit, name, truth[key])
    assert fit["coherent_per_gate"] > 4 * fit["coherent_per_gate_err"]


@pytest.mark.parametrize("hidden", [False, True])
def test_leakage_of_a_short_pulse(tmp_path, hidden):
    """11.6 ns without a derivative part, with |2> readable and with |2> read like |1>."""
    clouds = (-1, 1, 1.05) if hidden else (-1, 1, 0.5 + 2j)
    dev = Transmon(t1_us=20.0, tphi_us=60.0, noise=0.35, clouds=clouds)
    fit, truth = measure(dev, tmp_path, gate_cycles=5, vz_deg=9.5, t1_us=20.0, t2_us=24.0, shots=200, circuits=40,
                         lengths=[1, 40, 100, 200, 300, 400], purity_circuits=0)  # fmt: skip
    assert fit["reads_two"] == (not hidden)
    assert truth["leakage"] > 3e-4
    near(fit, "leakage", truth["leakage"])
    assert fit["leakage_per_gate"] > (2 if hidden else 4) * fit["leakage_per_gate_err"]
    near(fit, "error", truth["total"])
    assert not fit["purity_ok"] and np.isnan(fit["coherent_per_gate"])


# whole records with every gate as one superoperator, for circuits too long for the emulator


def quick(player, folder, monkeypatch, scale=1.0, **step):
    """The record of a 23 ns pulse with the default lengths, `scale` times its best gain."""
    monkeypatch.setattr(crb, "play_sequences", player.play)
    ctx = context(player.dev, folder)
    ctx.pi2_gain = round(ctx.pi2_gain * scale)
    return run_clifford_rb(ctx, STEP | dict(gate_cycles=10, drag=0.5) | step)[0]["data"]


@pytest.mark.parametrize("scale, error", [(1.05, 1.5e-3), (1.1, 5.3e-3), (1.14, 1.03e-2)])
def test_the_default_lengths_read_a_gate_that_is_far_from_the_limit(
    tmp_path, monkeypatch, scale, error
):
    """At T1 = 100 us the limit is 1.2e-4, and circuits made for it only show scatter."""
    dev = Transmon(t1_us=100.0, tphi_us=200.0, noise=0.35)
    fit = quick(FastPlayer(dev), tmp_path, monkeypatch, scale, t1_us=100.0, t2_us=100.0, circuits=30,
                purity_circuits=0, relax_delay=500)  # fmt: skip
    assert fit["rb_ok"], fit["notes"]
    near(fit, "error", error, 3)
    assert fit["error_per_gate"] == pytest.approx(error, rel=0.5)


def test_lengths_that_only_show_scatter_give_no_verdict(tmp_path, monkeypatch):
    """Sets of circuits whose scatter at long circuits looks like a slow decay, 1.3e-3 per gate."""
    dev = Transmon(t1_us=100.0, tphi_us=200.0, noise=0.35)
    for seed in (6, 11):
        fit = quick(FastPlayer(dev, seed), tmp_path, monkeypatch, 1.1, circuits=30, purity_circuits=0, seed=seed,
                    lengths=[1, 260, 649, 1299, 1948], relax_delay=500, t1_us=100.0)  # fmt: skip
        assert not fit["rb_ok"], f"{fit['error_per_gate']:.2e} for a gate with 5.3e-3"


def test_a_parity_splitting_is_named_as_incoherent_error(tmp_path, monkeypatch):
    """1 MHz. The echo removes it, so the incoherent error is above the limit from T1 and echo."""
    dev = dict(t1_us=10.0, tphi_us=20.0, noise=0.35)
    more = dict(circuits=30, purity_circuits=10, shots=500)
    split = quick(SplitPlayer(dev, 1.0), tmp_path, monkeypatch, **more)
    single = quick(SplitPlayer(dev, 0.0), tmp_path, monkeypatch, **more)
    assert "parity splitting" in split["notes"] and "better pulse" in split["notes"]
    assert abs(split["coherent_per_gate"]) < 3 * split["coherent_per_gate_err"]
    assert "parity splitting" not in single["notes"]


def test_a_short_relax_delay_is_seen_and_refused(tmp_path, monkeypatch):
    player = FastPlayer(Transmon(t1_us=10.0, tphi_us=20.0, noise=0.35, p_th=0.05))
    long, short, none = (quick(player, tmp_path, monkeypatch, relax_delay=x) for x in (60, 32, 18))
    assert long["rb_ok"] and "relax_delay" not in long["notes"]
    assert short["rb_ok"] and "relax_delay is only 3." in short["notes"]
    assert not (none["rb_ok"] or none["purity_ok"] or none["leakage_ok"] or none["coherence_ok"])
    assert "no verdict" in none["notes"]
    # the limit leaves out what the thermal population drives to level 2
    errors = gate_errors(player.dev, base_cfg(), make_gate(10, drag=0.5), rb.CLIFFORDS)
    leakage = np.mean([e["leakage"] for e in errors]) / rb.GATES_PER_CLIFFORD
    assert 5 * long["heating_per_percent"] == pytest.approx(leakage, rel=0.15)


@pytest.mark.parametrize("relax", [5.5, 3.0, 1.5])
def test_a_short_relax_delay_is_seen_when_t1_is_not_what_one_thinks(relax, tmp_path, monkeypatch):
    """T1 is 40 us, not 10: the T1 fit fails or lies, successive shots tell what is left."""
    dev = Transmon(t1_us=40.0, tphi_us=80.0, noise=0.35)
    fit = quick(ChainPlayer(dev, relax, seed=3), tmp_path, monkeypatch, relax_delay=40 * relax)
    left, err = np.exp(-relax), 4 * fit["left_over_err"]
    assert 0.9 * left - err < fit["left_over"] < 1.25 * left + err
    assert fit["rb_ok"] == (relax > 2), fit["notes"]
    assert ("no verdict: relax_delay" in fit["notes"]) == (relax < 2)
    assert ("relax_delay is only" in fit["notes"]) == (relax == 3)
    assert not (relax < 2 and (fit["leakage_ok"] or fit["purity_ok"] or fit["coherence_ok"]))


# --- the record ------------------------------------------------------------------------------


def test_an_interrupted_run_leaves_its_shots(tmp_path, monkeypatch):
    """Ctrl-C in the second pass: everything played so far is in a file, in the order of play."""
    calls, retry = [], gs.acquire_with_retry

    def stop(make, *args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise KeyboardInterrupt
        return retry(make, *args, **kwargs)

    monkeypatch.setattr(gs, "acquire_with_retry", stop)
    small = dict(gate_cycles=8, circuits=2, purity_circuits=0, shots=40, lengths=[1, 20], passes=2)
    with pytest.raises(KeyboardInterrupt):
        run_clifford_rb(context(Transmon(t1_us=5.0), tmp_path), STEP | small)
    (file,) = tmp_path.rglob("*_data*.h5")
    with h5py.File(file) as f:
        d = {k: f[k][()] for k in f}
    shots, k, *order = d["played"].astype(int)
    assert shots == 20 and k == len(order) == len(d["sequence"])
    z = d["iq_played"].reshape(k, shots).mean(1)
    zero, one = (z[order.index(i)].real for i in (0, 1))
    assert one - zero > 1  # sequences 0 and 1 are the prepared |0> and |1>


def test_a_1_2_pulse_from_a_guess_is_named(tmp_path, monkeypatch):
    dev = Transmon(t1_us=10.0, noise=0.35)
    fit = quick(FastPlayer(dev), tmp_path, monkeypatch, purity_circuits=0)
    assert fit["leakage_ok"] and "within 3 MHz" in fit["conditional"]
    gate, ef = rb_gates(context(dev, tmp_path), STEP | dict(gate_cycles=10, drag=0.5))
    file = tmp_path / "gates.json"
    file.write_text(json.dumps({"gates": [asdict(gate[0])], "ef": asdict(ef)}), encoding="utf-8")
    step = dict(gates=str(file), gate_cycles=None, drag=0.0, anharm_mhz=None, purity_circuits=0)
    fit = quick(FastPlayer(dev), tmp_path, monkeypatch, **step)
    assert fit["leakage_ok"] and not fit["conditional"]


def test_one_record_per_setting_and_the_saved_shots_give_the_result_again(tmp_path):
    dev = Transmon(t1_us=5.0, noise=0.35)
    small = dict(circuits=4, purity_circuits=2, shots=40, lengths=[1, 20, 60], t1_us=5.0)
    out = run_clifford_rb(
        context(dev, tmp_path), STEP | small | dict(gate_cycles=[8, 12], idle_cycles=[0, 4])
    )
    assert [d["config"]["gate"]["gate_cycles"] for d in out] == [8, 8, 12, 12]
    files = sorted(tmp_path.rglob("*_data*.h5"))
    assert len(files) == 4
    with h5py.File(files[0]) as f:
        saved = {k: f[k][()] for k in f}
        cfg = json.loads(f.attrs["config"])
    again = CliffordRB.analyze(None, {"data": saved})
    assert again["error_per_gate"] == saved["error_per_gate"]
    assert cfg["gate"]["idle_cycles"] == 0 and len(saved["sequence"]) == 3 * 4 + 3 * 2 * 6


def test_shots_without_a_signal_are_saved_and_marked(tmp_path):
    dev = Transmon(t1_us=5.0, clouds=(0, 0, 0))
    fit, _ = measure(dev, tmp_path, gate_cycles=8, circuits=4, purity_circuits=2, shots=40,
                     lengths=[1, 20, 60])  # fmt: skip
    assert not (fit["rb_ok"] or fit["purity_ok"] or fit["coherence_ok"])
    assert not fit["leakage_ok"] and "not told apart" in fit["notes"]
    assert len(list(tmp_path.rglob("*_data*.h5"))) == 1


def test_gates_from_the_tuneup(tmp_path):
    ctx = context(Transmon(), tmp_path)
    gate, ef = make_gate(9, drag=0.7, vz_deg=1.0), make_gate(20)
    file = tmp_path / "gates.json"
    file.write_text(json.dumps({"gates": [asdict(gate)], "ef": asdict(ef)}), encoding="utf-8")
    step = STEP | dict(anharm_mhz=None)
    assert rb_gates(ctx, step | dict(gates=str(file))) == ([gate], ef)
    assert rb_gates(ctx, step | dict(gates=[asdict(gate)])) == ([gate], None)
    for more in (dict(anharm_mhz=-200), dict(idle_cycles=(0, 4)), dict(gain=9000), dict(vz_deg=1)):
        with pytest.raises(ValueError, match="would be ignored"):
            rb_gates(ctx, step | dict(gates=str(file)) | more)
    for wrong in (dict(), dict(gates=[asdict(gate)], gate_cycles=9),
                  dict(gate_cycles=9, drag=0.5, anharm_mhz=None)):  # fmt: skip
        with pytest.raises(ValueError, match="clifford_rb"):
            rb_gates(ctx, STEP | wrong)
    # without a tune-up: the area of the calibrated Gaussian, the same for every length
    (short, long), ef = rb_gates(ctx, STEP | dict(gate_cycles=[8, 16]))
    assert short.gain == pytest.approx(make_gate(8).gain, rel=2e-3)
    assert short.gain == pytest.approx(2 * long.gain, rel=1e-3)
    assert ef.freq_mhz == 2400.0
    assert ef.gain == pytest.approx(2**0.5 * make_gate(20).gain, rel=2e-3)
    # a line on which the usual 1-2 pulse does not fit but the gate does: the 1-2 pulse gets longer
    weak = context(Transmon(), tmp_path)
    weak.pi2_gain *= 28000 / make_gate(16).gain
    (gate,), ef = rb_gates(weak, STEP | dict(gate_cycles=16))
    assert gate.gain == pytest.approx(28000, rel=2e-3)
    assert ef.gate_cycles > 16 * 28000 / 32767 * 1.4 and 30000 < ef.gain <= 32767
    assert ef.gain * ef.gate_cycles == pytest.approx(2**0.5 * gate.gain * 16, rel=1e-3)
    ctx.pi2_gain = 30 * ctx.pi2_gain  # a line with 30 dB too much attenuation for short pulses
    with pytest.raises(ValueError, match="dB more drive"):
        rb_gates(ctx, STEP | dict(gate_cycles=8))
    assert isinstance(Gate(**asdict(ef)), Gate)
