"""The tProc v1 emulator (tests/sim) against programs whose schedule is known.

It is the base of every "simulated device gives its parameters back" test, so it is checked on
existing programs first: decoding, sweeps, loops, conditional jumps, fast-forward against
instruction-by-instruction execution, late pulses, and one full T1 through the real T1FF class.
"""

import copy

import numpy as np
import pytest
from qick import AveragerProgram
from qick.asm_v1 import QickProgram

from qicklab.core import fakes
from qicklab.core.schedule import GAUSS_STD_PER_SIGMA, realised_wait_axis_us
from qicklab.experiments.single_shot import SingleShotProgram
from qicklab.experiments.t1 import T1FF, T1Program
from qicklab.experiments.t2_echo import T2EProgram
from qicklab.experiments.undriven_single_shot import (
    UndrivenSingleShotPiRefProgram,
    UndrivenSingleShotProgram,
    _with_event_trigger,
)
from qicklab.hardware.board import BaseConfig
from tests.sim.device import SimSoc, telegraph
from tests.sim.tproc_v1 import CYCLES, Emulator, decode


def base_cfg(**overrides):
    cfg = copy.deepcopy(BaseConfig)
    cfg.update(
        length=5.3, readout_length=5.0, adc_trig_offset=0.3, pulse_freq=7095.4, pulse_gain=1500,
        f_ge=2651.0, sigma=0.08, qubit_gain=4200, pi_gain=4200, pi2_gain=2100,
        flattop_length=None, relax_delay=300, reps=20, rounds=1, shots=20, Pulse=True,
        number_of_pulses=1,
    )  # fmt: skip
    cfg.update(overrides)
    return cfg


def compiled(prog):
    prog.compile()
    return prog.binprog


def emulate(prog, soccfg, **kwargs):
    binprog = compiled(prog)
    envelopes = {
        ch: {
            e["addr"]: (e["data"][:, 0] + 1j * e["data"][:, 1]) / soccfg["gens"][ch]["maxv"]
            for e in held["envs"].values()
        }
        for ch, held in enumerate(prog.envelopes)
    }
    lengths = {ch: ro["length"] for ch, ro in prog.ro_chs.items()}
    return Emulator(soccfg, binprog, envelopes=envelopes, ro_length=lengths, **kwargs).run()


class PulseLoopProgram(AveragerProgram):
    """Two loops of pulses inside each shot, one with more turns than there are shots."""

    def initialize(self):
        ch = self.cfg["qubit_ch"]
        self.declare_gen(ch=ch, nqz=1)
        self.set_pulse_registers(ch=ch, style="const", freq=self.freq2reg(1000, gen_ch=ch), phase=0,
                                 gain=1000, length=20)  # fmt: skip
        self.sync_all(200)

    def body(self):
        for turns in (30, 3):
            self.regwi(0, 5, turns - 1)
            self.label(f"turns_{turns}")
            self.pulse(ch=self.cfg["qubit_ch"])
            self.sync_all(20)
            self.loopnz(0, 5, f"turns_{turns}")
        self.sync_all(2000)


PROGRAMS = {
    "single_shot": (SingleShotProgram, {}),
    "t1": (T1Program, dict(start=0, step=5.0, expts=7)),
    "t2e": (T2EProgram, dict(start=0, step=0.4, expts=5, num_pi_pulses=3)),
    "pulse_loops": (PulseLoopProgram, {}),
    "undriven": (UndrivenSingleShotProgram, {}),
    "pi_reference": (UndrivenSingleShotPiRefProgram, {}),
    "event": (
        _with_event_trigger(UndrivenSingleShotProgram),
        dict(event_trigger_shot=3, event_trigger_every=5, event_trigger_pin=1,
             event_trigger_width_us=1.0),
    ),
}  # fmt: skip


@pytest.mark.parametrize("variant", fakes.VARIANTS)
@pytest.mark.parametrize("name", PROGRAMS)
def test_decode_inverts_the_qick_assembler(name, variant):
    cls, extra = PROGRAMS[name]
    prog = cls(fakes.FakeSocCfg(variant), base_cfg(**extra))
    words = compiled(prog)
    listing = [i for i in prog.prog_list if i["name"] != "comment"]
    assert len(words) == len(listing)
    labels = {i["label"]: n for n, i in enumerate(listing) if "label" in i}
    codes = QickProgram.op_codes
    for word, inst in zip(words, listing, strict=True):
        got_name, got = decode(word)
        want = [codes.get(a, labels.get(a, a)) if isinstance(a, str) else a for a in inst["args"]]
        assert got_name == inst["name"]
        assert list(got) == [int(a) for a in want], inst


@pytest.mark.parametrize("variant", fakes.VARIANTS)
@pytest.mark.parametrize("name", PROGRAMS)
def test_fast_forward_equals_every_instruction(name, variant):
    cls, extra = PROGRAMS[name]
    soccfg = fakes.FakeSocCfg(variant)
    fast = emulate(cls(soccfg, base_cfg(**extra)), soccfg)
    slow = emulate(cls(soccfg, base_cfg(**extra)), soccfg, fast_forward=False)
    assert [b.n for b in fast.blocks] == [b.n for b in slow.blocks]
    for a, b in zip(fast.blocks, slow.blocks, strict=True):
        assert a.t0_us == pytest.approx(b.t0_us, abs=1e-6)
        assert a.period_us == pytest.approx(b.period_us, abs=1e-6)
        assert a.pulses == b.pulses and a.readouts == b.readouts and a.pins == b.pins
    assert fast.max_late_cycles == slow.max_late_cycles
    if name != "event":  # a conditional jump in the loop is never skipped
        assert fast.n_instructions < slow.n_instructions


def test_t1_sweep_plays_the_wait_axis_the_analysis_uses():
    soccfg = fakes.FakeSocCfg()
    cfg = base_cfg(start=0, step=5.0, expts=7)
    line = emulate(T1Program(soccfg, cfg), soccfg)
    # T1Program leaves 50 ns between its setup and the first pulse, less than the setup takes:
    # in the timing model the pi pulse of the very first shot is late (one shot of the run).
    assert [b.n for b in line.blocks] == [1, 19] + [20] * 6
    assert line.blocks[0].pulses[0].late_cycles == line.max_late_cycles == 34
    waits = []
    for block in line.blocks[1:]:
        pi, tone = block.pulses
        assert pi.gen == cfg["qubit_ch"] and tone.gen == cfg["res_ch"]
        assert pi.is_near(2651.0, 6881.28, 0.01) and pi.gain == 4200
        assert pi.phase_deg == pytest.approx(90, abs=1e-6)
        assert tone.is_near(7095.4, 6881.28, 0.01)
        waits.append(tone.t_us - pi.end_us)
        read = block.readouts[0]
        assert read.t_us - tone.t_us == pytest.approx(0.3, abs=0.003)
        assert read.t_us + read.length_us <= tone.end_us + 1e-9
    axis = realised_wait_axis_us(soccfg, 0, 5.0, 7)
    assert np.allclose(waits, axis, atol=1e-6)


def test_envelope_is_the_gaussian_qick_plays():
    """The pulse has standard deviation sigma / sqrt(2) (GAUSS_BUG), seen in what is played."""
    soccfg = fakes.FakeSocCfg()
    block = emulate(SingleShotProgram(soccfg, base_cfg()), soccfg).blocks[0]
    env = np.abs(block.pulses[0].envelope)
    t = np.arange(len(env)) / 6881.28
    half = t[env >= env.max() / 2]  # width at half maximum: the tails are cut at 2.8 std
    std = (half[-1] - half[0]) / np.sqrt(8 * np.log(2))
    assert block.pulses[0].length_us == pytest.approx(4 * 0.08, rel=0.01)
    assert std == pytest.approx(0.08 * GAUSS_STD_PER_SIGMA, rel=0.02)


def test_event_trigger_pin_fires_on_its_shots():
    soccfg = fakes.FakeSocCfg()
    cls, extra = PROGRAMS["event"]
    line = emulate(cls(soccfg, base_cfg(**extra)), soccfg)
    fired, shot = [], 0
    for block in line.blocks:
        for _ in range(block.n):
            if block.pins:
                assert [p.bit for p in block.pins] == [1]
                assert block.pins[0].width_us == pytest.approx(1.0, abs=0.003)
                fired.append(shot)
            shot += 1
    assert fired == [3, 8, 13, 18]


class _Train(AveragerProgram):
    """n back-to-back constant pulses; `per_gate` extra register writes slow the processor."""

    def initialize(self):
        self.declare_gen(ch=1, nqz=1)
        self.declare_gen(ch=0, nqz=1)
        self.declare_readout(ch=0, length=100, freq=100.0, gen_ch=0)
        self.set_pulse_registers(ch=1, style="const", freq=0, phase=0, gain=100, length=9)
        self.sync_all(self.us2cycles(1.0))

    def body(self):
        page, rt = self.ch_page(1), self.sreg(1, "t")
        regs = self._gen_mgrs[1].next_pulse["regs"][0]
        self.regwi(page, rt, 0)
        for _ in range(self.cfg["n_gates"]):
            for _ in range(self.cfg["per_gate"]):
                self.regwi(page, 20, 5)
            self.set(self.soccfg["gens"][1]["tproc_ch"], page, *regs, rt)
            self.synci(9)
        self.trigger(adcs=[0], adc_trig_offset=0)
        self.wait_all()
        self.sync_all(self.us2cycles(1.0))


@pytest.mark.parametrize(("per_gate", "late"), [(0, False), (1, False), (2, True)])
def test_a_train_the_processor_cannot_keep_up_with_is_reported_late(per_gate, late):
    """9 cycles per gate: set + synci take 7, one regwi more 9, two 11. The 1 us lead is
    used up after ~430 / 2 gates, so 400 gates show it."""
    soccfg = fakes.FakeSocCfg()
    cost = CYCLES["set"] + CYCLES["synci"] + per_gate * CYCLES["regwi"]
    assert (cost > 9) is late
    prog = _Train(soccfg, dict(reps=2, n_gates=400, per_gate=per_gate))
    assert (emulate(prog, soccfg).max_late_cycles > 0) is late


def test_sim_soc_refuses_a_late_program():
    soc = SimSoc(device=None)
    prog = _Train(soc.soccfg, dict(reps=2, n_gates=400, per_gate=2))
    with pytest.raises(AssertionError, match="late"):
        prog.acquire(soc, progress=False)


class T1Device:
    """A qubit that decays: P(e) after a pi pulse, read after a delay, two IQ clouds."""

    def __init__(self, t1_us, f_ge=2651.0, pi_gain=4200, sigma_us=0.08, p_th=0.0, noise=1.0):
        self.t1_us, self.f_ge, self.pi_gain, self.p_th = t1_us, f_ge, pi_gain, p_th
        self.sigma_us, self.noise = sigma_us, noise
        self.g, self.e = -1.0 - 0.5j, 1.5 + 0.7j

    def shots(self, block, rng):
        area = 0.0  # drive area in units of the calibrated pi pulse, resonant pulses only
        end = 0.0
        for p in block.pulses:
            if p.gen == 1 and p.is_near(self.f_ge, 6881.28, 0.5):
                full = self.sigma_us * GAUSS_STD_PER_SIGMA * np.sqrt(2 * np.pi)
                area += p.gain / self.pi_gain * np.abs(p.envelope).sum() / 6881.28 / full
                end = p.end_us
        p_e = np.sin(np.pi * area / 2) ** 2
        out = np.empty((block.n, len(block.readouts)), dtype=complex)
        for k, read in enumerate(block.readouts):
            wait = read.t_us - 0.3 - end
            p = self.p_th + (p_e - self.p_th) * np.exp(-wait / self.t1_us)
            excited = rng.random(block.n) < p
            noise = rng.normal(0, self.noise, (block.n, 2)) @ np.array([1, 1j])
            out[:, k] = np.where(excited, self.e, self.g) + noise
        return out


@pytest.mark.parametrize("t1_us", [60.0, 200.0])
def test_t1_of_a_simulated_qubit_comes_back(tmp_path, t1_us):
    """The pattern of every device test here: the real class, the compiled program, a device
    that sees only what is played."""
    soc = SimSoc(T1Device(t1_us), seed=3, allow_late_cycles=34)  # the first shot, see above
    cfg = base_cfg(start=0, step=t1_us / 10, expts=50, reps=400, relax_delay=1000,
                   Qubit_number=1, min_max=None)  # fmt: skip
    inst = T1FF(soc=soc, soccfg=soc.soccfg, path="T1", outerFolder=f"{tmp_path}/", cfg=cfg)
    data = inst.acquire()
    inst.display(data)
    assert inst.fit["ok"]
    assert abs(inst.fit["T"] - t1_us) < 4 * inst.fit["T_err"]
    assert inst.fit["T_err"] < 0.1 * t1_us


def test_no_decay_without_a_resonant_pi_pulse(tmp_path):
    """The device sees the played frequency: detuned by 50 MHz there is nothing to fit."""
    soc = SimSoc(T1Device(60.0), seed=4, allow_late_cycles=34)
    cfg = base_cfg(start=0, step=6.0, expts=50, reps=400, f_ge=2701.0, Qubit_number=1,
                   min_max=None)  # fmt: skip
    inst = T1FF(soc=soc, soccfg=soc.soccfg, path="T1", outerFolder=f"{tmp_path}/", cfg=cfg)
    data = inst.acquire()
    z = data["data"]["avgi"][0][0] + 1j * data["data"]["avgq"][0][0]
    assert np.ptp(z.real) < 6 / np.sqrt(400) * 2
    assert np.allclose(z.mean(), T1Device(60.0).g, atol=0.05)


def test_telegraph_rates():
    rng = np.random.default_rng(1)
    s = telegraph(300.0, 100.0, 1e-4, 400_000, rng)
    up = np.sum((s[1:] == 1) & (s[:-1] == 0)) / np.sum(s[:-1] == 0) / 1e-4
    down = np.sum((s[1:] == 0) & (s[:-1] == 1)) / np.sum(s[:-1] == 1) / 1e-4
    # flips per interval of the exact chain: rate * (1 - exp(-G dt)) / (G dt)
    f = (1 - np.exp(-0.04)) / 0.04
    assert up / f == pytest.approx(300, rel=0.06) and down / f == pytest.approx(100, rel=0.06)
    assert s.mean() == pytest.approx(0.75, abs=0.02)
