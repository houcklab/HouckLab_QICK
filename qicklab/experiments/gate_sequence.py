"""Fast pi/2 gates and the player of long gate sequences (randomized benchmarking, tune-up trains).

A sequence is a list of the gate names of `next-qubit/gates-1q` (commit dfbb6b2, src/gates1q):
"I", "X", "-X", "Y", "-Y" are pi/2 pulses (or an idle) in one slot each, and "EF" is an optional
pi pulse on the 1-2 transition at the end. `Gate` holds the pulse, `GateSequenceProgram` plays a
few sequences per repetition, `play_sequences` splits any number of them over programs and
returns the raw IQ of every shot: the `execute(sequences, shots)` of gates1q, one step earlier.

How a sequence is played. Two pulses that follow each other are one envelope ("word"), so at most
16 pairs and 4 single pulses are loaded per gate, and a word costs `set` + `synci` = 7 tProc
cycles for at least two slots. Addresses, lengths, frequency, gain and phase sit in registers of a
page no generator uses. An idle only lengthens the `synci` before it.

Conventions (tested in tests/test_gate_sequence.py). The board plays
Re[(I + iQ) gain exp(i (2 pi f t + phase))], so
  in-phase part    g(t), a cosine series (gates1q.pulses.cos_series), peak 1 at `gain`
  derivative part  Q = drag * g'(t) / (2 pi anharm): negative Q on the rising edge for a transmon
                   (anharm < 0) and drag > 0; drag = 1 is first-order DRAG. This is the complex
                   conjugate of gates1q, which writes the field as exp(-i 2 pi f t).
                   qick's add_DRAG(delta=anharm, alpha > 0) has the opposite sign.
  detuning         the pulse tone sits at freq_mhz + detuning_mhz, idles stay in the frame freq_mhz
  vz_deg           added to the generator phase of every later pulse after each pulse (idles add none)
"""

import functools
from collections import deque
from dataclasses import dataclass, replace

import numpy as np
from qick import AveragerProgram

from qicklab.core.acquisition import acquire_with_retry, raw_shot_buffers
from qicklab.core.config import GAIN_MAX
from qicklab.core.limits import FirmwareLimitError, check_program, program_word_limit
from qicklab.core.readout import cover_readout_window

# generator phase of each pi/2 pulse [deg]: a rotation about +x, -x, +y, -y of the Bloch sphere
PULSE_PHASE_DEG = {"X": 0.0, "-X": 180.0, "Y": -90.0, "-Y": 90.0}
GATE_NAMES = ("I", *PULSE_PHASE_DEG)
_CODE = {"I": "I", "X": "X", "-X": "x", "Y": "Y", "-Y": "y", "EF": "2"}
_NAME = {c: n for n, c in _CODE.items()}

# tProc v1 costs [cycles] and queue depth, read off the firmware source (tests/sim/tproc_v1.py)
SET_CYCLES, SYNCI_CYCLES, MATHI_CYCLES, QUEUE_DEPTH = 4, 3, 5, 15
MIN_SLOT_CYCLES = 4  # two slots >= set + synci, so the processor never falls behind
_LEAD_CYCLES = 60  # margin between the end of a sequence's register writes and its first pulse
_OVERHEAD_WORDS = 60  # program words outside the sequences (setup, loop, end), an upper bound


@dataclass(frozen=True)
class Gate:
    """One setting of the pi/2 pulse family. Lengths in generator cycles (2.325 ns)."""

    freq_mhz: float  # drive frequency = frame of the sequence
    gain: int  # DAC units at the peak of the in-phase part
    gate_cycles: int  # pulse length, >= 3
    idle_cycles: int = 0  # idle after every pulse, part of the slot
    drag: float = 0.0  # derivative weight (beta of gates1q)
    anharm_mhz: float = -200.0  # f_12 - f_01, scales the derivative part
    detuning_mhz: float = 0.0  # of the pulse only
    vz_deg: float = 0.0  # phase added to every later pulse, after each pulse
    shape: tuple = (1.0,)  # cosine-series coefficients; (1,) is the raised cosine

    def __post_init__(self):
        for name in ("gain", "gate_cycles", "idle_cycles"):
            value = getattr(self, name)
            if isinstance(value, bool) or int(value) != value:
                raise ValueError(f"Gate.{name} must be a whole number, got {value!r}")
            object.__setattr__(self, name, int(value))
        object.__setattr__(self, "shape", tuple(float(c) for c in self.shape))
        if not 0 <= self.gain <= GAIN_MAX:
            raise ValueError(f"Gate.gain = {self.gain} is outside 0..{GAIN_MAX}")
        if self.gate_cycles < 3 or self.idle_cycles < 0:
            raise ValueError("Gate needs gate_cycles >= 3 and idle_cycles >= 0")
        if self.slot_cycles < MIN_SLOT_CYCLES:
            raise ValueError(
                f"a slot of {self.slot_cycles} cycles is too short: the tProc needs "
                f"{SET_CYCLES + SYNCI_CYCLES} cycles per pair of pulses, so >= {MIN_SLOT_CYCLES}"
            )
        if self.drag and not self.anharm_mhz:
            raise ValueError("Gate.drag needs anharm_mhz")
        if abs(self.vz_deg) > 80:
            raise ValueError(f"Gate.vz_deg = {self.vz_deg}: more than 80 deg per pulse")

    @property
    def slot_cycles(self):
        return self.gate_cycles + self.idle_cycles

    @property
    def carrier_offset_cycles(self):
        """Offset of the generator from freq_mhz [1/generator cycle] that advances its phase by
        vz_deg per slot, so that only idles need a phase write; the envelope takes it out again."""
        return self.vz_deg / 360.0 / self.slot_cycles

    def pulse(self, per_cycle=16, cycles_per_us=430.08):
        """Complex envelope I + iQ of one pulse about +x, at the sample midpoints; peak of I = 1."""
        n = self.gate_cycles * per_cycle
        t = (np.arange(n) + 0.5) / n  # in units of the pulse length
        g, dg = np.zeros(n), np.zeros(n)
        for k, c in enumerate(self.shape, 1):
            g += c * (1 - np.cos(2 * np.pi * k * t)) / 2
            dg += c * np.pi * k * np.sin(2 * np.pi * k * t)
        top = g.max()
        tau_us = self.gate_cycles / cycles_per_us
        w = g / top
        if self.drag:
            w = w + 1j * self.drag * dg / top / (tau_us * 2 * np.pi * self.anharm_mhz)
        turns = self.detuning_mhz * tau_us * (t - 0.5)
        turns = turns - self.carrier_offset_cycles * self.gate_cycles * t
        return w * np.exp(2j * np.pi * turns)

    def word(self, names, per_cycle=16, cycles_per_us=430.08):
        """Envelope of one or two pulses, the second one slot after the first."""
        pulse = self.pulse(per_cycle, cycles_per_us)
        slot = self.slot_cycles * per_cycle
        out = np.zeros((len(names) - 1) * slot + len(pulse), dtype=complex)
        for k, name in enumerate(names):
            phase = np.exp(1j * np.pi / 180 * PULSE_PHASE_DEG[name])
            out[k * slot : k * slot + len(pulse)] = pulse * phase
        return out

    def word_cycles(self, names):
        return (len(names) - 1) * self.slot_cycles + self.gate_cycles

    @property
    def waveform_key(self):
        """Gates with the same key share their envelopes."""
        return replace(self, gain=0, freq_mhz=0.0)


def encode_sequence(names):
    """Gate names -> one character each (I X x Y y, 2 for EF), the form that is saved."""
    return "".join(_CODE[n] for n in names)


def decode_sequence(text):
    return [_NAME[c] for c in text]


def split_words(names):
    """(idle slots before the first pulse, [(pulse names of the word, slots until the next word,
    idle slots among them)])."""
    lead, words, k = 0, [], 0
    while k < len(names):
        if names[k] == "I":
            if words:
                w, slots, idles = words[-1]
                words[-1] = (w, slots + 1, idles + 1)
            else:
                lead += 1
            k += 1
            continue
        if names[k] not in PULSE_PHASE_DEG:
            raise ValueError(f"unknown gate {names[k]!r}; use {GATE_NAMES}, EF only at the end")
        pair = k + 1 < len(names) and names[k + 1] in PULSE_PHASE_DEG
        word = tuple(names[k : k + 2]) if pair else (names[k],)
        words.append((word, len(word), 0))
        k += len(word)
    return lead, words


def _body(names):
    """(gate names without a closing EF, whether there is one)."""
    ef = bool(names) and names[-1] == "EF"
    return (names[:-1] if ef else names), ef


def _phase_steps(gate, idles):
    """Immediates (32-bit phase, each below 2^30) that take vz_deg of `idles` idle slots back."""
    step = int(round(gate.vz_deg / 360.0 * 2**32)) * idles
    step = (step + 2**31) % 2**32 - 2**31
    return [] if not step else [step] if abs(step) < 2**30 else [step // 2, step - step // 2]


def sequence_cost(gate, names, ef=None):
    """(program words, {envelope key: cycles}) one sequence needs, words as an upper bound."""
    names, has_ef = _body(names)
    _, words = split_words(names)
    key = gate.waveform_key
    held = {(key, w): gate.word_cycles(w) for w in {w for w, _, _ in words}}
    n = 2 * len(words) + len(held) + 26
    n += sum(len(_phase_steps(gate, idles)) for _, _, idles in words)
    if has_ef:
        held[(ef.waveform_key, ("X",))] = ef.gate_cycles
        n += 12
    return n, held


def processor_margin(gate, names, lead=_LEAD_CYCLES):
    """Smallest time [tProc cycles] between the processor issuing a pulse of the sequence and the
    pulse playing. Negative: the queue ran dry and the board would play late, silently."""
    _, words = split_words(_body(names)[0])
    clock, start, starts, margin = -lead, 0, deque(maxlen=QUEUE_DEPTH), np.inf
    for _, slots, idles in words:
        clock += SET_CYCLES
        if len(starts) == QUEUE_DEPTH:
            clock = max(clock, starts[0])  # the queue is full: wait for its oldest pulse
        margin = min(margin, start - clock)
        starts.append(start)
        clock += SYNCI_CYCLES + MATHI_CYCLES * len(_phase_steps(gate, idles))
        start += slots * gate.slot_cycles
    return margin


class GateSequenceProgram(AveragerProgram):
    """Each repetition plays every sequence once, each followed by a readout and relax_delay.

    `sequences` is a list of (Gate, gate names); `ef` is the Gate of the "EF" pulse.
    Reads cfg: shots, the readout keys, qubit_ch, qubit_nqz, relax_delay.
    """

    def __init__(self, soccfg, cfg, sequences, ef=None):
        self.sequences = [(gate, list(names)) for gate, names in sequences]
        self.ef = ef
        self._loaded = {}
        super().__init__(soccfg, dict(cfg, reps=int(cfg["shots"]), rounds=1))
        check_program(self, "use fewer or shorter sequences per program")

    def initialize(self):
        cfg = self.cfg
        self.q_ch = cfg["qubit_ch"]
        gen = self.soccfg["gens"][self.q_ch]
        f_time = self.soccfg["tprocs"][0]["f_time"]
        if gen["f_fabric"] != f_time:
            raise ValueError(
                f"generator {self.q_ch} runs at {gen['f_fabric']} MHz and the tProc at {f_time} "
                "MHz: gates are whole cycles of both, so the two clocks must be equal"
            )
        taken = {self.ch_page(ch) for ch in range(len(self.soccfg["gens"]))} | {0}
        self.page = min(set(range(8)) - taken)
        cfg = dict(cfg, ro_chs=[cfg["ro_chs"][0]])
        self.declare_gen(ch=self.q_ch, nqz=cfg["qubit_nqz"])
        self.declare_gen(ch=cfg["res_ch"], nqz=cfg["nqz"])
        cover_readout_window(self, cfg)
        ro = cfg["ro_chs"][0]
        self.declare_readout(
            ch=ro,
            length=self.readout_window_cycles[ro],
            freq=cfg["pulse_freq"],
            gen_ch=cfg["res_ch"],
        )
        self.set_pulse_registers(
            ch=cfg["res_ch"],
            style="const",
            freq=self.freq2reg(cfg["pulse_freq"], gen_ch=cfg["res_ch"], ro_ch=ro),
            phase=cfg["res_phase"],
            gain=cfg["pulse_gain"],
            length=self.readout_tone_cycles,
        )
        self.relax_cycles = self.us2cycles(cfg["relax_delay"])
        self.sync_all(200)

    def _load(self, gate, names):
        """(address in cycles, mode word, scale) of a word; its envelope is loaded once."""
        key = (gate.waveform_key, names)
        if key not in self._loaded:
            gen = self.soccfg["gens"][self.q_ch]
            wave = gate.word(names, gen["samps_per_clk"], gen["f_fabric"])
            scale = max(1.0, np.abs(wave).max())  # the envelope memory is used to its maximum
            data = wave / scale * self.soccfg.get_maxv(self.q_ch)
            name = f"w{len(self._loaded)}"
            self.add_envelope(self.q_ch, name, idata=data.real, qdata=data.imag)
            addr = self.envelopes[self.q_ch]["envs"][name]["addr"] // gen["samps_per_clk"]
            mode = self._gen_mgrs[self.q_ch].get_mode_code(length=gate.word_cycles(names))
            self._loaded[key] = (addr, mode, scale)
        return self._loaded[key]

    def _write(self, reg, value):
        self.safe_regwi(self.page, reg, int(value))

    def _gain(self, gate, scale):
        gain = int(round(gate.gain * scale))
        if gain > GAIN_MAX:
            raise ValueError(f"gain {gate.gain} with drag {gate.drag} needs {gain} > {GAIN_MAX}")
        return gain

    def _play(self, gate, names):
        """Emit one sequence; the reference time ends after its last slot."""
        names, ef = _body(names)
        lead, words = split_words(names)
        margin = processor_margin(gate, names)
        if margin < 0:
            raise FirmwareLimitError(
                f"the tProc falls {-margin:.0f} cycles behind in this sequence of "
                f"{len(names)} gates: use a longer slot than {gate.slot_cycles} cycles, or vz_deg = 0"
            )
        n0 = len(self.prog_list)
        # registers of the free page: 1 frequency, 2 gain, 3 phase, then lengths and addresses
        f_mhz = (
            gate.freq_mhz + gate.carrier_offset_cycles * self.soccfg["gens"][self.q_ch]["f_fabric"]
        )
        regs = {}
        loaded = {word: self._load(gate, word) for word in dict.fromkeys(w for w, _, _ in words)}
        for addr, mode, _ in loaded.values():
            for item in (("mode", mode), ("addr", addr)):
                regs.setdefault(item, 4 + len(regs))
        if words:
            self._write(1, self.freq2reg(f_mhz, gen_ch=self.q_ch))
            self._write(2, self._gain(gate, max(scale for _, _, scale in loaded.values())))
            self._write(3, 0)
        if ef:
            addr, mode, scale = self._load(self.ef, ("X",))
            regs["ef"] = 4 + len(regs)  # frequency, gain, length, address
            top = regs["ef"] + 3
            self._write(regs["ef"], self.freq2reg(self.ef.freq_mhz, gen_ch=self.q_ch))
            self._write(regs["ef"] + 1, self._gain(self.ef, scale))
            self._write(regs["ef"] + 2, mode)
            self._write(top, addr)
        else:
            top = 3 + len(regs)
        if top > 31:
            raise FirmwareLimitError(f"the sequence needs {top + 1} registers of one page (32)")
        for item, reg in regs.items():
            if item != "ef":
                self._write(reg, item[1])
        n_writes = len(self.prog_list) - n0
        self.synci(_LEAD_CYCLES + MATHI_CYCLES * n_writes + lead * gate.slot_cycles)
        ch = self.soccfg["gens"][self.q_ch]["tproc_ch"]
        for word, slots, idles in words:
            addr, mode, _ = loaded[word]
            self.set(ch, self.page, 1, 3, regs["addr", addr], 2, regs["mode", mode], 0)
            for step in _phase_steps(gate, idles):
                self.mathi(self.page, 3, 3, "-", step)
            self.synci(slots * gate.slot_cycles)
        if ef:
            r = regs["ef"]
            self.set(ch, self.page, r, 0, r + 3, r + 1, r + 2, 0)
            self.synci(self.ef.slot_cycles)

    def body(self):
        for gate, names in self.sequences:
            self._play(gate, names)
            self.measure(
                pulse_ch=self.cfg["res_ch"],
                adcs=[self.cfg["ro_chs"][0]],
                adc_trig_offset=self.adc_trig_offset_cycles,
                wait=True,
                syncdelay=self.relax_cycles,
            )

    def acquire(self, soc, progress=False):
        """Complex IQ (a.u., per readout sample) of every shot, shape (sequences, shots)."""
        super().acquire(soc, load_pulses=True, progress=progress)
        i, q = (
            buf[0].reshape(self.cfg["reps"], len(self.sequences)) for buf in raw_shot_buffers(self)
        )
        return (i + 1j * q).T / self.readout_window_cycles[self.cfg["ro_chs"][0]]


def pack_sequences(soccfg, qubit_ch, sequences, ef=None, rng=None, every=()):
    """Split sequences over programs: lists of indices into `sequences`.

    Longest first into the first program with room, so every program holds long and short ones;
    the order inside each program and of the programs is random. The sequences `every` (indices,
    e.g. the readout calibration) are in every program.
    """
    rng = np.random.default_rng(rng)
    gen = soccfg["gens"][qubit_ch]
    room = program_word_limit(soccfg) - _OVERHEAD_WORDS
    memory = gen["maxlen"] // gen["samps_per_clk"]
    cost = [sequence_cost(gate, names, ef) for gate, names in sequences]
    base_words = sum(cost[k][0] for k in every)
    base_held = {key: c for k in every for key, c in cost[k][1].items()}
    programs = []  # [indices, words, held envelopes]
    for k in sorted(set(range(len(sequences))) - set(every), key=lambda k: -cost[k][0]):
        words, held = cost[k]
        for p in programs:
            if p[1] + words <= room and sum((p[2] | held).values()) <= memory:
                break
        else:
            p = [list(every), base_words, dict(base_held)]
            programs.append(p)
            both = base_held | held
            if base_words + words > room or sum(both.values()) > memory:
                raise FirmwareLimitError(
                    f"sequence {k} ({len(sequences[k][1])} gates) needs about {base_words + words} "
                    f"program words of {room} and {sum(both.values())} envelope cycles of {memory}"
                )
        p[0].append(k)
        p[1] += words
        p[2] |= held
    if not programs and every:
        programs = [[list(every), base_words, base_held]]
    return [rng.permutation(programs[i][0]).tolist() for i in rng.permutation(len(programs))]


def max_gates(soccfg, gate, every=(), ef=None):
    """Longest sequence (gates) that fits one program next to the sequences `every`."""
    room = program_word_limit(soccfg) - _OVERHEAD_WORDS
    room -= sum(sequence_cost(g, names, ef)[0] for g, names in every)
    return room - 20 - 26  # one word per gate, at most 20 different words


def play_sequences(
    soc,
    soccfg,
    cfg,
    sequences,
    shots,
    *,
    ef=None,
    passes=1,
    seed=0,
    every=(),
    progress=False,
    kept=None,
):
    """Play every (Gate, names) of `sequences`; return (list of complex IQ arrays, info).

    `shots` per sequence are split over `passes` passes through all programs. Programs and the
    sequences in them are in a new random order each time, so that a drift hits every sequence
    alike. A sequence listed in `every` is in every program and gets shots * (number of programs).
    info: programs, their words, passes, and `played`, the order of play: shots, number of sequences, their indices, for one run after the other.
    kept: a dict that holds `played` and the shots in that order (`iq_played`, a list of flat arrays)
    while this function runs, for a caller that wants to save them when it is interrupted.
    """
    rng = np.random.default_rng(seed)
    programs = pack_sequences(soccfg, cfg["qubit_ch"], sequences, ef, rng, every)
    n = [shots // passes + (p < shots % passes) for p in range(passes)]
    out, words, played = [[] for _ in sequences], {}, []
    kept = {} if kept is None else kept
    kept.update(played=played, iq_played=[])
    for n_shots in n:
        if not n_shots:
            continue
        for k in rng.permutation(len(programs)):
            order = rng.permutation(programs[k]).tolist()
            make = functools.partial(
                GateSequenceProgram,
                soccfg,
                dict(cfg, shots=n_shots),
                [sequences[i] for i in order],
                ef,
            )
            iq = acquire_with_retry(make, soc, label="gate_sequence", progress=progress)
            for i, z in zip(order, iq, strict=True):
                out[i].append(z)
            words[int(k)] = sum(sequence_cost(*sequences[i], ef)[0] for i in programs[k])
            played += [n_shots, len(order), *order]
            kept["iq_played"].append(np.ravel(iq))
    info = {"programs": programs, "words": [words[k] for k in sorted(words)], "passes": passes,
            "played": np.array(played)}  # fmt: skip
    return [np.concatenate(z) for z in out], info
