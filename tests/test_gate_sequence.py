"""The fast-gate player (qicklab.experiments.gate_sequence) and the simulated transmon behind it.

Every pulse checked here is one the compiled program plays on the tProc emulator. The transmon
(tests/sim/transmon.py) is checked against known limits: Rabi rate, T1, T2, the leakage of a short
pulse from an independent integration of the Schroedinger equation, the coherence limit.
"""

import copy
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from qicklab.core.limits import FirmwareLimitError
from qicklab.experiments import gate_sequence as gs
from qicklab.experiments.gate_sequence import Gate, GateSequenceProgram, play_sequences
from qicklab.hardware.board import BaseConfig
from tests.sim.device import SimSoc
from tests.sim.tproc_v1 import CYCLES, QUEUE_DEPTH
from tests.sim.transmon import Transmon, gate_errors

CYCLE_NS = 1e3 / 430.08
FGE, ANHARM = 2600.0, -200.0


def base_cfg(**overrides):
    cfg = copy.deepcopy(BaseConfig)
    cfg.update(length=2.3, readout_length=2.0, adc_trig_offset=0.3, pulse_freq=7000.0,
               pulse_gain=1500, relax_delay=500, shots=20)  # fmt: skip
    return cfg | overrides


def area_gain(cycles, rabi_mhz=100.0):
    """Gain at which a raised cosine of this length has the area of a pi/2 pulse."""
    return 2**15 * 430.08 / (2 * cycles) / rabi_mhz


def make_gate(cycles=10, scale=1.0, **kwargs):
    return Gate(FGE, round(scale * area_gain(cycles)), cycles, anharm_mhz=ANHARM, **kwargs)


def run(device, sequences, shots=20, cfg=None, **kwargs):
    soc = SimSoc(device, seed=1)
    out, info = play_sequences(soc, soc.soccfg, cfg or base_cfg(), sequences, shots, **kwargs)
    return soc, out, info


def populations(device, gate, sequences, **kwargs):
    """Exact level populations after each sequence from |0>, through the compiled program."""
    device.reset = True
    _, _, info = run(device, [(gate, s) for s in sequences], **kwargs)
    out = np.empty((len(sequences), device.n))
    played = list(info["played"])
    for p in device.last_populations[-len(info["programs"]) :]:
        k = played[1]
        out[played[2 : 2 + k]], played = p, played[2 + k :]
    return out


class Record:
    """Keeps every repetition the board would play."""

    def __init__(self):
        self.blocks = []

    def shots(self, block, rng):
        self.blocks.append(block)
        return np.zeros((block.n, len(block.readouts)), dtype=complex)


def random_names(n, rng, p_idle=0.1):
    p = [p_idle] + [(1 - p_idle) / 4] * 4
    return [str(x) for x in rng.choice(gs.GATE_NAMES, n, p=p)]


# --- the pulse -------------------------------------------------------------------------------


def test_costs_are_the_emulators():
    ours = (gs.SET_CYCLES, gs.SYNCI_CYCLES, gs.MATHI_CYCLES, gs.QUEUE_DEPTH)
    assert ours == (CYCLES["set"], CYCLES["synci"], CYCLES["mathi"], QUEUE_DEPTH)


def test_envelope_is_the_conjugate_of_gates1q():
    """gates1q.pulses.drag: A (g - i beta g' / alpha) exp(-i 2 pi delta t), alpha = 2 pi anharm."""
    tau = 9 / 430.08
    t = (np.arange(144) + 0.5) * tau / 144
    g = (1 - np.cos(2 * np.pi * t / tau)) / 2
    dg = np.pi / tau * np.sin(2 * np.pi * t / tau)
    theirs = (g - 1j * 0.7 * dg / (2 * np.pi * ANHARM)) * np.exp(-2j * np.pi * 4.0 * (t - tau / 2))
    mine = make_gate(9, drag=0.7, detuning_mhz=4.0).pulse()
    assert np.allclose(mine, theirs.conj() / g.max(), atol=1e-12)
    two = replace(make_gate(9), shape=(0.7, 0.3)).pulse()
    h = 0.7 * g + 0.3 * (1 - np.cos(4 * np.pi * t / tau)) / 2
    assert np.allclose(two, h / h.max(), atol=1e-12)


@pytest.mark.parametrize(
    "gate",
    [
        make_gate(10),
        make_gate(4, drag=0.8),
        make_gate(9, idle_cycles=5, drag=1.0, detuning_mhz=-6.0, vz_deg=7.0),
        make_gate(11, detuning_mhz=3.0, vz_deg=-4.0),
    ],
)
def test_every_pulse_is_played_in_its_slot_with_its_phase(gate):
    """The field in the frame of the gate, pulse by pulse, against the definition of `Gate`."""
    rng = np.random.default_rng(3)
    names = ["I", "I", *random_names(160, rng), "I"]
    device = Record()
    run(device, [(gate, names)])
    block = device.blocks[-1]
    played = [p for p in block.pulses if p.gen == 1]
    slot = gate.slot_cycles / 430.08
    t_end = next(p.t_us for p in block.pulses if p.gen == 0)
    t0 = t_end - len(names) * slot
    n = gate.gate_cycles * 16
    ideal = replace(gate, vz_deg=0.0).pulse()
    phase0, k = None, 0
    for s, name in enumerate(names):
        t = t0 + s * slot
        inside = [p for p in played if p.t_us - 1e-7 <= t < p.end_us - 1e-7]
        if name == "I":
            if inside:  # an idle is only ever inside a word as its silent end
                raise AssertionError(f"slot {s} is an idle, but a pulse is played")
            continue
        (p,) = inside
        first = round((t - p.t_us) * 6881.28)
        ts = p.t_us + (first + np.arange(n) + 0.5) / 6881.28
        field = p.envelope[first : first + n] * p.gain
        field = field * np.exp(1j * (2 * np.pi * (p.freq_mhz - FGE) * ts + np.deg2rad(p.phase_deg)))
        want = (
            ideal * gate.gain * np.exp(1j * np.deg2rad(gs.PULSE_PHASE_DEG[name] + k * gate.vz_deg))
        )
        if phase0 is None:  # the frame starts with the first pulse
            phase0 = np.vdot(want, field) / abs(np.vdot(want, field))
        assert np.abs(field / phase0 - want).max() < 1.5  # DAC units
        k += 1
    # nothing else is played
    assert sum(p.length_us for p in played) <= k * slot + 1e-6


def test_the_envelope_memory_is_used_to_its_maximum():
    device = Record()
    # low anharmonicity: the derivative part exceeds the in-phase part
    gate = replace(make_gate(5, drag=2.0, scale=0.5), anharm_mhz=-60.0)
    run(device, [(gate, ["X", "Y"])])
    p = device.blocks[-1].pulses[0]
    top = np.abs(p.envelope).max()
    assert top == pytest.approx(1.0, abs=1e-4)
    assert np.abs(gate.pulse()).max() > 1.2
    assert p.gain * np.abs(p.envelope.real[:80]).max() == pytest.approx(gate.gain, rel=1e-3)


# --- limits of the processor -----------------------------------------------------------------


@pytest.mark.parametrize("cycles", [4, 5, 7, 10])
def test_the_queue_never_runs_dry(cycles):
    """The longest sequence that fits one program, with no wait between repetitions."""
    rng = np.random.default_rng(cycles)
    soc = SimSoc(Record())
    gate = make_gate(cycles)
    n = gs.max_gates(soc.soccfg, gate)
    names = random_names(n, rng, 1 / 53)
    prog = GateSequenceProgram(soc.soccfg, base_cfg(shots=5, relax_delay=0), [(gate, names)])
    assert 0.98 * 8192 < len(prog.binprog) <= 8192
    assert len(prog.binprog) <= gs.sequence_cost(gate, names)[0] + gs._OVERHEAD_WORDS
    prog.acquire(soc)
    line = soc.timelines[-1]
    assert line.max_late_cycles == 0
    assert line.min_lead_cycles >= gs.processor_margin(gate, names) >= 0


def test_a_sequence_the_processor_cannot_follow_is_refused(monkeypatch):
    """Phase writes for many idles at a 4-cycle slot: the check raises, and without it the
    emulator finds the pulses late."""
    soc = SimSoc(Record())
    gate = make_gate(4, vz_deg=5.0)
    names = ["X", "I"] * 200
    with pytest.raises(FirmwareLimitError, match="behind"):
        GateSequenceProgram(soc.soccfg, base_cfg(), [(gate, names)])
    monkeypatch.setattr(gs, "processor_margin", lambda *a: 0)
    prog = GateSequenceProgram(soc.soccfg, base_cfg(relax_delay=0.1), [(gate, names)])
    with pytest.raises(AssertionError, match="late"):
        prog.acquire(soc)
    with pytest.raises(ValueError, match="too short"):
        make_gate(3)


def test_too_long_or_too_many_envelopes_is_refused():
    soc = SimSoc(Record())
    with pytest.raises(FirmwareLimitError, match="program words"):
        gs.pack_sequences(soc.soccfg, 1, [(make_gate(), ["X"] * 9000)])
    names = random_names(200, np.random.default_rng(0))
    with pytest.raises(FirmwareLimitError, match="envelope"):
        gs.pack_sequences(soc.soccfg, 1, [(make_gate(20, idle_cycles=300), names)])
    with pytest.raises(ValueError, match="EF only at the end"):
        gs.split_words(["X", "EF", "X"])


def test_packing_mixes_lengths_and_repeats_the_calibration():
    soc = SimSoc(Record())
    rng = np.random.default_rng(5)
    gate = make_gate()
    lengths = [0, 2, 5000, 3000, 1500, 300, 10, 4000]
    sequences = [(gate, random_names(n, rng)) for n in lengths]
    programs = gs.pack_sequences(soc.soccfg, 1, sequences, rng=1, every=(0, 1))
    assert all({0, 1} <= set(p) for p in programs)
    assert sorted(k for p in programs for k in p if k > 1) == list(range(2, len(lengths)))
    for p in programs:
        words = len(GateSequenceProgram(soc.soccfg, base_cfg(), [sequences[k] for k in p]).binprog)
        assert words <= 8192
    out, info = play_sequences(soc, soc.soccfg, base_cfg(), sequences, 7, passes=2, every=(0, 1))
    n = len(info["programs"])
    assert [len(z) for z in out] == [7 * n] * 2 + [7] * (len(lengths) - 2)
    # the order of play accounts for every shot
    order, count = list(info["played"]), np.zeros(len(lengths), int)
    while order:
        shots, k = order[:2]
        assert sorted(order[2 : 2 + k]) in [sorted(p) for p in info["programs"]]
        count[order[2 : 2 + k]] += shots
        order = order[2 + k :]
    assert count.tolist() == [len(z) for z in out]


def test_names_are_saved_as_text():
    names = ["I", "X", "-X", "Y", "-Y", "EF"]
    assert gs.encode_sequence(names) == "IXxYy2"
    assert gs.decode_sequence("IXxYy2") == names


# --- the simulated transmon ------------------------------------------------------------------


def test_rabi_rate_and_axes():
    """Area theorem for a long pulse, and the signs of X and Y against a tomography pulse."""
    dev = Transmon()
    slow = make_gate(40)
    angles = np.array([0.25, 0.5, 1.0, 1.5, 2.0])
    p1 = [populations(dev, replace(slow, gain=round(a * slow.gain)), [["X"]])[0, 1] for a in angles]
    assert np.allclose(p1, np.sin(angles * np.pi / 4) ** 2, atol=1e-3)
    # X then Y leaves the state along x: a -Y brings it to |0>, a Y to |1>
    p = populations(dev, slow, [["Y", "-Y"], ["Y", "Y"], ["X", "X"], ["X", "Y", "-Y", "-X"]])
    assert np.allclose(p[:, 1], [0, 1, 1, 0], atol=1e-3)
    p = populations(dev, slow, [["Y", "X", "-Y"], ["-X", "Y", "X"]])  # Y leaves +x, X keeps it
    assert p[0, 1] == pytest.approx(0, abs=1e-3)


def test_t1_t2_and_thermal_population():
    dev = Transmon(t1_us=20.0, tphi_us=30.0)
    gate = make_gate(10)
    slot = 10 / 430.08
    k = np.array([0, 100, 300, 800])
    p = populations(dev, gate, [["X", "X", *["I"] * n] for n in k])
    assert np.allclose(p[:, 1] / p[0, 1], np.exp(-k * slot / 20.0), atol=1e-6)
    # Ramsey: the last pulse along +x or -x, so that T1 drops out of the difference
    p = populations(dev, gate, [["X", *["I"] * n, x] for x in ("X", "-X") for n in k])
    contrast = p[:4, 1] - p[4:, 1]
    t2 = 1 / (1 / 40.0 + 1 / 30.0)
    assert np.allclose(contrast / contrast[0], np.exp(-k * slot / t2), atol=1e-3)
    # thermal population without a reset, and heating out of |1> into |2>
    dev = Transmon(t1_us=20.0, p_th=0.05)
    run(dev, [(gate, []), (gate, ["X", "X", *["I"] * 200])])
    p = dev.last_populations[-1]
    p = p[np.argsort(p[:, 1])]  # the program order is random
    assert np.allclose(p[0], 0.05 ** np.arange(4) / np.sum(0.05 ** np.arange(4)), atol=1e-5)
    up = 0.05 / 10.0 / 1.05 * 200 * slot
    assert p[1, 2] / p[1, 1] == pytest.approx(up, rel=0.1)


def test_quasi_static_detuning_gives_a_gaussian_ramsey_decay():
    sigma = 0.05
    dev = Transmon(detuning_sigma_mhz=sigma)
    k = np.array([0, 60, 120])
    p = populations(dev, make_gate(10), [["X", *["I"] * n, "X"] for n in k])
    t = (k + 1) * 10 / 430.08
    want = np.exp(-((2 * np.pi * sigma * t) ** 2) / 2)
    assert np.allclose(2 * p[:, 1] - 1, want, atol=0.01)


def fine_step_leakage(cycles, drag, amplitude):
    """Population above |1> from |0> and |1>, mean, by an ODE solver on the smooth pulse. Written
    from the definitions, without the package's envelope or the emulator."""
    tau = cycles / 430.08
    j = np.arange(4)
    energy = ANHARM * j * (j - 1) / 2
    a = np.diag(np.sqrt(j[1:]), 1)

    def rhs(t, psi):
        g = (1 - np.cos(2 * np.pi * t / tau)) / 2
        dg = np.pi / tau * np.sin(2 * np.pi * t / tau)
        w = amplitude * (g + 1j * drag * dg / (2 * np.pi * ANHARM))
        H = np.diag(energy) + 0.5 * (w * a + np.conj(w) * a.T)
        return -2j * np.pi * H @ psi

    out = []
    for start in (0, 1):
        psi = np.eye(4, dtype=complex)[start]
        sol = solve_ivp(rhs, (0, tau), psi, rtol=1e-10, atol=1e-12, method="DOP853")
        out.append(np.sum(np.abs(sol.y[2:, -1]) ** 2))
    return np.mean(out)


@pytest.mark.parametrize(("cycles", "drag"), [(4, 0.0), (5, 0.0), (5, 0.5), (8, 0.0), (5, -1.0)])
def test_leakage_of_a_short_pulse_is_the_fine_step_value(cycles, drag):
    gate = make_gate(cycles, drag=drag)
    want = fine_step_leakage(cycles, drag, gate.gain / 2**15 * 100.0)
    got = gate_errors(Transmon(), base_cfg(), gate, [["X"]])[0]["leakage"]
    assert got == pytest.approx(want, rel=0.02)
    assert want > 1e-5


def test_positive_drag_removes_leakage_and_half_of_it_the_phase_error():
    errors = {
        d: gate_errors(Transmon(), base_cfg(), make_gate(6, drag=d), [["X"]])[0]
        for d in (-1.0, 0.0, 0.5, 1.0)
    }
    leak = {d: e["leakage"] for d, e in errors.items()}
    assert leak[1.0] < 0.02 * leak[0.0] < leak[-1.0]
    assert errors[0.5]["coherent"] < 0.01 * errors[0.0]["coherent"]


@pytest.mark.parametrize(
    "fix", [dict(scale=1.0032, vz_deg=-6.0), dict(scale=0.98219, detuning_mhz=-5.066)]
)
def test_a_phase_error_is_removed_by_either_knob(fix):
    """drag = 1 leaves a phase error of 6 deg per 8-cycle pulse; vz_deg or the detuning of the
    pulse (with its own amplitude) takes it out, in long sequences with idles too."""
    dev = Transmon()
    good = make_gate(8, drag=1.0, **fix)
    assert populations(dev, make_gate(8, drag=1.0), [["X", "-X"] * 8])[0, 0] < 0.9
    e = gate_errors(dev, base_cfg(), good, [["X"], ["Y"], ["X", "I", "Y"]])
    assert max(x["total"] for x in e) < 1e-6
    names = random_names(400, np.random.default_rng(2))
    back = {"I": "I", "X": "-X", "-X": "X", "Y": "-Y", "-Y": "Y"}
    assert populations(dev, good, [names + [back[n] for n in names[::-1]]])[0, 0] > 0.998


def test_coherence_limit():
    """T1 and white dephasing alone: 1 - F = (3 - exp(-t/T1) - 2 exp(-t/T2)) / 6 per slot."""
    dev = Transmon(t1_us=30.0, tphi_us=80.0)
    gate = make_gate(10, drag=0.5, scale=1.0008, idle_cycles=4)
    t = gate.slot_cycles / 430.08
    t2 = 1 / (1 / 60.0 + 1 / 80.0)
    want = (3 - np.exp(-t / 30.0) - 2 * np.exp(-t / t2)) / 6
    idle, x = gate_errors(dev, base_cfg(), gate, [["I"], ["X"]])
    assert idle["total"] == pytest.approx(want, rel=2e-3)
    assert x["incoherent"] == pytest.approx(want, rel=0.05)
    assert x["coherent"] < 0.02 * want


def test_line_tail_reaches_the_next_pulses():
    """The cached word-by-word evolution against one unbroken waveform convolved with the tail."""
    tail = (0.008, 0.03 - 0.02j)
    dev = Transmon(tail=tail)
    gate = make_gate(6, drag=0.5)
    names = ["X", "Y", "I", "-X", "I", "I", "Y", "Y", "X"]
    p = populations(dev, gate, [names])[0]
    n = 6 * 16
    wave = np.zeros(n * len(names) + 800, dtype=complex)
    for k, name in enumerate(names):
        if name != "I":
            phase = np.exp(1j * np.deg2rad(gs.PULSE_PHASE_DEG[name]))
            wave[k * n : (k + 1) * n] = gate.pulse() * phase * gate.gain / 2**15
    d = np.exp(-dev.dt / tail[0])
    kernel = tail[1] * (1 - d) * d ** np.arange(1500)
    line = np.convolve(wave, kernel)[: len(wave)]
    line = wave + (line + np.concatenate([[0], line[:-1]])) / 2
    psi = dev.unitaries(line)[0][:, 0]
    assert np.allclose(np.abs(psi) ** 2, p, atol=2e-4)
    assert np.abs(p - populations(Transmon(), gate, [names])[0]).max() > 0.01


def test_compression_lowers_the_angle():
    p = populations(Transmon(compression=0.3), make_gate(6, scale=1.4), [["X"], ["X", "X"]])
    q = populations(Transmon(), make_gate(6, scale=1.4), [["X"], ["X", "X"]])
    assert q[0, 1] - p[0, 1] > 0.005


def test_state_two_is_prepared_and_read():
    dev = Transmon(noise=0.2)
    gate = make_gate(10, drag=0.5)
    ef = Gate(FGE + ANHARM, round(2 * area_gain(20) / np.sqrt(2)), 20)
    names = [[], ["X", "X"], ["X", "X", "EF"]]
    p = populations(dev, gate, names, ef=ef)
    assert np.allclose(p[:, :3], np.eye(3), atol=0.01)
    _, iq, _ = run(dev, [(gate, s) for s in names], shots=400, ef=ef)
    assert np.allclose([z.mean() for z in iq], dev.clouds, atol=0.08)


def test_a_wrong_frequency_is_seen():
    """The device knows only what is played: 20 MHz off, a slow pi/2 pulse does little."""
    gate = replace(make_gate(40), freq_mhz=FGE + 40.0)
    assert populations(Transmon(), gate, [["X"]])[0, 1] < 0.02
