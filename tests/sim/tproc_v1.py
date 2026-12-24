"""Emulator of the tProc v1 instruction set: a compiled program -> what the board would play.

`Emulator(soccfg, binprog).run()` decodes the 64-bit machine words qick sends to the board and
executes them: registers, data memory, loops, conditional jumps, the reference clock, the timed
output queues. The result is a list of `Block`s. A Block is a run of identical shots: the pulses
(generator, time, frequency, phase, gain, envelope), the ADC triggers and the marker pins of one
shot, the number of repetitions and the shot period. `tests/sim/device.py` turns Blocks into IQ
data, so a test of an experiment goes through the program the board would run.

Timing model. Instruction costs and queue depth are read off the public firmware source
(openquantumhardware/qick, firmware/ip/axis_tproc64x32_x8_v1/src: ctrl.sv state machine,
timed_ictrl.vhd, fifo.vhd N = 16 with 15 usable entries; read 2026-12-24). They are derived from
the state transitions, not from a documented figure, and were not measured on a board. The
processor stalls while the queue of the channel it writes to is full, and an instruction whose
time has passed is played at once: the board plays it late and reports nothing. The emulator
records how late in `Pulse.late_cycles`; `Timeline.max_late_cycles` is the figure to assert on.
"""

from collections import deque
from dataclasses import dataclass, field

import numpy as np
from qick.asm_v1 import QickProgram

# tProc clock cycles from the DECODE of an instruction to the DECODE of the next one
CYCLES = {
    "regwi": 2,
    "mathi": 5,
    "bitwi": 5,
    "math": 5,
    "bitw": 5,
    "memwi": 2,
    "memw": 2,
    "memri": 4,
    "memr": 4,
    "synci": 3,
    "sync": 3,
    "seti": 4,
    "set": 4,
    "waiti": 4,
    "wait": 4,
    "read": 4,
    "end": 1,
}
LOOPNZ_CYCLES = {True: 6, False: 3}  # taken, not taken
CONDJ_CYCLES = {True: 5, False: 4}
QUEUE_DEPTH = 15

_OPS = {v["bin"]: (k, v["type"], v["fmt"]) for k, v in QickProgram.instructions.items() if v["fmt"]}
_OPS[QickProgram.instructions["end"]["bin"]] = ("end", "J1", ())
_WIDTH = {  # field width by (instruction type, shift)
    53: 3,
    50: 3,
    46: 4,
    41: 5,
    36: 5,
    31: 5,
    26: 5,
    21: 5,
    16: 5,
    11: 5,
}


class ProgramError(RuntimeError):
    """The program does something the emulator (or the board) cannot do."""


def _signed(value, bits=32):
    value &= (1 << bits) - 1
    return value - (1 << bits) if value >> (bits - 1) else value


def decode(word):
    """(name, args) of one 64-bit machine word; args in the order of the assembly arguments."""
    op = word >> 56
    if op not in _OPS:
        raise ProgramError(f"unknown opcode {op:#x}")
    name, kind, fmt = _OPS[op]
    args = {}
    for index, shift in fmt:
        if shift == 0:  # an immediate (31 bit, signed) or a jump address (16 bit)
            raw = word & (0xFFFF if kind.startswith("J") else 0x7FFFFFFF)
            value = raw if kind.startswith("J") else _signed(raw, 31)
        else:
            value = (word >> shift) & ((1 << _WIDTH[shift]) - 1)
        args[index] = value
    return name, tuple(args[i] for i in range(len(args)))


@dataclass
class Pulse:
    """One generator pulse of a shot. Times in us from the start of the shot."""

    gen: int
    t_us: float
    length_us: float
    freq_mhz: float  # register frequency, 0..fs (alias of the played tone)
    phase_deg: float
    gain: int
    addr: int | None  # envelope address in samples; None: constant pulse
    n_samples: int
    periodic: bool = False
    phrst: bool = False
    stdysel_last: bool = False
    late_cycles: float = 0.0
    envelope: np.ndarray | None = field(default=None, repr=False, compare=False)  # complex, +-1

    @property
    def end_us(self):
        return self.t_us + self.length_us

    def is_near(self, freq_mhz, fs, tol_mhz=1.0):
        """The pulse frequency is freq_mhz modulo the DAC rate fs, within tol_mhz."""
        d = (self.freq_mhz - freq_mhz) % fs
        return min(d, fs - d) <= tol_mhz


@dataclass
class Readout:
    """One ADC trigger of a shot: window start (us from the start of the shot) and length."""

    ro: int
    t_us: float
    length_us: float


@dataclass
class Pin:
    port: int
    bit: int
    t_us: float
    width_us: float


@dataclass
class Block:
    """`n` consecutive shots with the same timeline, `period_us` apart; the first at `t0_us`."""

    n: int
    t0_us: float
    period_us: float
    pulses: list
    readouts: list
    pins: list


@dataclass
class Timeline:
    blocks: list
    max_late_cycles: float  # worst (dispatch - scheduled) over every pulse and trigger
    n_instructions: int
    min_lead_cycles: float  # smallest (scheduled - issue) over every pulse: the margin

    @property
    def n_shots(self):
        return sum(b.n for b in self.blocks)


class Emulator:
    """Run a compiled tProc v1 program. `envelopes[gen]` is {address: complex array in +-1};
    `ro_length[ro]` is the readout window in readout cycles; `read_input(ro, t_us)` answers a
    `read` instruction (feedback) with the accumulated (I, Q) integers."""

    def __init__(
        self,
        soccfg,
        binprog,
        envelopes=None,
        ro_length=None,
        read_input=None,
        counter_addr=1,
        fast_forward=True,
        max_instructions=20_000_000,
    ):
        self.soccfg = soccfg
        self.prog = [decode(int(w)) for w in binprog]
        self.envelopes = envelopes or {}
        self.ro_length = ro_length or {}
        self.read_input = read_input
        self.counter_addr = counter_addr
        self.fast_forward = fast_forward
        self.max_instructions = max_instructions
        self.f_time = float(soccfg["tprocs"][0]["f_time"])
        self.gen_of = {g["tproc_ch"]: i for i, g in enumerate(soccfg["gens"])}
        self.ro_of = {(r["trigger_port"], r["trigger_bit"]): i
                      for i, r in enumerate(soccfg["readouts"])}  # fmt: skip

    # registers ------------------------------------------------------------------------------
    def _r(self, page, reg):
        return 0 if reg == 0 else self.reg[page][reg]

    def _w(self, page, reg, value):
        if reg != 0:
            self.reg[page][reg] = _signed(value)

    @staticmethod
    def _alu(op, a, b):
        code = QickProgram.op_codes
        if op == code["+"]:
            return a + b
        if op == code["-"]:
            return a - b
        if op == code["*"]:
            return a * b
        raise ProgramError(f"unknown math op {op}")

    @staticmethod
    def _bit(op, a, b):
        code = QickProgram.op_codes
        ua, ub = a & 0xFFFFFFFF, b & 0xFFFFFFFF
        if op == code["&"]:
            return ua & ub
        if op == code["|"]:
            return ua | ub
        if op == code["^"]:
            return ua ^ ub
        if op == code["~"]:
            return ~ub
        if op == code["<<"]:
            return ua << (ub & 31)
        if op == code[">>"]:
            return ua >> (ub & 31)
        raise ProgramError(f"unknown bitwise op {op}")

    @staticmethod
    def _cmp(op, a, b):
        code = QickProgram.op_codes
        return {
            code[">"]: a > b,
            code[">="]: a >= b,
            code["<"]: a < b,
            code["<="]: a <= b,
            code["=="]: a == b,
            code["!="]: a != b,
        }[op]

    # timed outputs --------------------------------------------------------------------------
    def _issue(self, ch, scheduled):
        """Put one timed instruction in the queue of `ch`; return its dispatch time (cycles)."""
        self._open_shot()
        q = self.queue[ch]
        while q and q[0] <= self.clock:
            q.popleft()
        if len(q) >= QUEUE_DEPTH:  # the processor stalls until the head is dispatched
            self.clock = q.popleft()
        dispatch = max(scheduled, self.clock)
        if q:
            dispatch = max(dispatch, q[-1])  # a queue is first in, first out
        q.append(dispatch)
        late = dispatch - scheduled
        self.max_late = max(self.max_late, late)
        return dispatch, late

    def _set(self, ch, page, regs, t_reg):
        scheduled = self.t_off + self._r(page, t_reg)
        self.min_lead = min(self.min_lead, scheduled - self.clock)
        dispatch, late = self._issue(ch, scheduled)
        if ch not in self.gen_of:
            raise ProgramError(f"set on tProc channel {ch}, which has no generator")
        gen = self.gen_of[ch]
        g = self.soccfg["gens"][gen]
        freq, phase, addr, gain, mode = (self._r(page, r) for r in regs)
        length = mode & 0xFFFF
        code = (mode >> 16) & 0xFF
        outsel, periodic = code & 0b11, bool(code & 0b100)
        per_clk = g["samps_per_clk"]
        start = max(dispatch, self.gen_busy.get(gen, 0.0))
        dur = length * self.f_time / g["f_fabric"]
        self.gen_busy[gen] = start if periodic else start + dur
        self.events.append(
            Pulse(
                gen=gen,
                t_us=(start - self.shot_ref) / self.f_time,
                length_us=length / g["f_fabric"],
                freq_mhz=(freq & 0xFFFFFFFF) * g["fs"] / 2 ** g["b_dds"],
                phase_deg=(phase & 0xFFFFFFFF) * 360.0 / 2 ** g["b_phase"],
                gain=0 if outsel == 3 else _signed(gain, 16),
                addr=None if outsel == 1 else addr * per_clk,
                n_samples=length * per_clk,
                periodic=periodic,
                phrst=bool(code & 0b10000),
                stdysel_last=not code & 0b1000,
                late_cycles=late,
            )
        )

    def _seti(self, port, page, r_out, t_imm):
        dispatch, _ = self._issue(port, self.t_off + t_imm)
        new = self._r(page, r_out) & 0xFFFF
        old = self.port_state.get(port, 0)
        self.port_state[port] = new
        t_us = (dispatch - self.shot_ref) / self.f_time
        for bit in range(16):
            mask = 1 << bit
            if new & mask and not old & mask:
                if (port, bit) in self.ro_of:
                    ro = self.ro_of[(port, bit)]
                    f_out = self.soccfg["readouts"][ro]["f_output"]
                    self.events.append(Readout(ro, t_us, self.ro_length.get(ro, 0) / f_out))
                else:
                    pin = Pin(port, bit, t_us, np.nan)
                    self.open_pins[(port, bit)] = (pin, dispatch)
                    self.events.append(pin)
            elif old & mask and not new & mask and (port, bit) in self.open_pins:
                pin, t_on = self.open_pins.pop((port, bit))
                pin.width_us = (dispatch - t_on) / self.f_time

    # shots ----------------------------------------------------------------------------------
    def _signature(self):
        return tuple(
            (e.gen, round(e.t_us, 7), e.length_us, e.freq_mhz, e.phase_deg, e.gain, e.addr,
             e.periodic, e.phrst)
            if isinstance(e, Pulse)
            else (type(e).__name__, getattr(e, "ro", getattr(e, "bit", None)), round(e.t_us, 7))
            for e in self.events
        )  # fmt: skip

    def _open_shot(self):
        """A shot starts at the reference time its first timed instruction is issued with (the
        sync before the first shot belongs to the program's setup, not to the shot)."""
        if self.shot_ref is None:
            self.shot_ref = self.t_off

    def _close_shot(self):
        ref = self.t_off if self.shot_ref is None else self.shot_ref
        gap = None if self.last_ref is None else ref - self.last_ref
        sig = self._signature()
        block = self.blocks[-1] if self.blocks else None
        if block is not None and block.n == 1:
            block.period_us = gap / self.f_time
        same = (
            block is not None
            and self.last_sig == sig
            and (block.n == 1 or abs(gap - block.period_us * self.f_time) < 0.5)
        )
        if same:
            block.n += 1
            self.repeats += 1
        else:
            ev = self.events
            self.blocks.append(
                Block(
                    n=1,
                    t0_us=ref / self.f_time,
                    period_us=(self.t_off - ref) / self.f_time,
                    pulses=[e for e in ev if isinstance(e, Pulse)],
                    readouts=[e for e in ev if isinstance(e, Readout)],
                    pins=[e for e in ev if isinstance(e, Pin)],
                )
            )
            self.repeats = 0
        self.last_sig, self.last_ref = sig, ref
        self.events, self.shot_ref = [], None

    def _can_skip(self, start, end, page, reg):
        """The loop [start, end] changes nothing but its counters between iterations.

        True when the registers that differ from the last visit are read only by their own
        increment, by the shot-counter memwi and by the loopnz itself, and the body has no
        conditional jump and no read: then every further iteration is the one just seen. Only a loop
        over shots counts (its body writes the shot counter). Loops inside the shot are fine when
        their counter is set anew in every shot.
        """
        body = self.prog[start:end]
        if not any(name == "memwi" and a[2] == self.counter_addr for name, a in body):
            return False
        fresh = {a[:2] for name, a in body if name == "regwi"}
        now = [list(p) for p in self.reg]
        before = self.loop_snapshot.get(end)
        self.loop_snapshot[end] = now
        if before is None or self.repeats < 2:
            return False
        moving = {(p, r) for p in range(8) for r in range(32) if now[p][r] != before[p][r]}
        moving.add((page, reg))
        for name, a in body:
            if name == "loopnz" and a[:2] in fresh:
                continue
            if name in ("condj", "read", "loopnz", "memri", "memr", "memw", "pushi", "popi"):
                return False
            if name == "mathi" and (a[0], a[1]) in moving and a[1] == a[2]:
                continue
            if name == "memwi" and a[2] == self.counter_addr:
                continue
            read = {
                "mathi": lambda a: [(a[0], a[2])],
                "bitwi": lambda a: [(a[0], a[2])],
                "math": lambda a: [(a[0], a[2]), (a[0], a[4])],
                "bitw": lambda a: [(a[0], a[2]), (a[0], a[4])],
                "memwi": lambda a: [(a[0], a[1])],
                "sync": lambda a: [(a[0], a[1])],
                "wait": lambda a: [(a[1], a[2])],
                "set": lambda a: [(a[1], r) for r in a[2:]],
                "seti": lambda a: [(a[1], a[2])],
            }.get(name, lambda a: [])(a)
            if moving & {x for x in read if x[1] != 0}:
                return False
        return True

    def _skip(self, start, end, page, reg):
        """Repeat the last shot for every remaining iteration but one."""
        k = self.reg[page][reg] - 1
        if k <= 0:
            return
        block = self.blocks[-1]
        period = round(block.period_us * self.f_time)
        block.n += k
        self.t_off += k * period
        self.last_ref += k * period
        self.clock += k * period
        for gen in self.gen_busy:
            self.gen_busy[gen] += k * period
        for q in self.queue.values():
            for i in range(len(q)):
                q[i] += k * period
        for name, a in self.prog[start:end]:
            if name == "mathi" and a[1] == a[2]:
                step = self._alu(a[3], 0, a[4])
                self._w(a[0], a[1], self._r(a[0], a[1]) + k * step)
        self.reg[page][reg] -= k
        count = self.mem.get(self.counter_addr)
        if count is not None:
            self.mem[self.counter_addr] = count + k

    # main loop ------------------------------------------------------------------------------
    def run(self):
        self.reg = [[0] * 32 for _ in range(8)]
        self.mem = {}
        self.clock = 0.0  # tProc clock: when the next instruction is decoded
        self.t_off = 0  # reference time (synci adds to it)
        self.shot_ref = self.last_ref = None
        self.queue = {ch: deque() for ch in range(8)}
        self.gen_busy, self.port_state, self.open_pins = {}, {}, {}
        self.events, self.blocks = [], []
        self.last_sig, self.repeats, self.loop_snapshot = None, 0, {}
        self.max_late, self.min_lead = 0.0, np.inf
        pc = n = 0
        while True:
            if pc >= len(self.prog):
                raise ProgramError("ran past the end of the program (no `end`)")
            n += 1
            if n > self.max_instructions:
                raise ProgramError(f"more than {self.max_instructions} instructions")
            name, a = self.prog[pc]
            pc += 1
            self.clock += CYCLES.get(name, 0)
            if name == "regwi":
                self._w(a[0], a[1], a[2])
            elif name == "mathi":
                self._w(a[0], a[1], self._alu(a[3], self._r(a[0], a[2]), a[4]))
            elif name == "math":
                self._w(a[0], a[1], self._alu(a[3], self._r(a[0], a[2]), self._r(a[0], a[4])))
            elif name == "bitwi":
                self._w(a[0], a[1], self._bit(a[3], self._r(a[0], a[2]), a[4]))
            elif name == "bitw":
                self._w(a[0], a[1], self._bit(a[3], self._r(a[0], a[2]), self._r(a[0], a[4])))
            elif name == "synci":
                self.t_off += a[0]
            elif name == "sync":
                self.t_off += self._r(a[0], a[1])
            elif name == "waiti":
                self.clock = max(self.clock, self.t_off + a[1])
            elif name == "wait":
                self.clock = max(self.clock, self.t_off + self._r(a[1], a[2]))
            elif name == "set":
                self._set(a[0], a[1], a[2:7], a[7])
            elif name == "seti":
                self._seti(a[0], a[1], a[2], a[3])
            elif name == "memwi":
                self.mem[a[2]] = self._r(a[0], a[1])
                if a[2] == self.counter_addr:
                    self._close_shot()
            elif name == "memw":
                self.mem[self._r(a[0], a[1])] = self._r(a[0], a[2])
            elif name == "memri":
                self._w(a[0], a[1], self.mem.get(a[2], 0))
            elif name == "memr":
                self._w(a[0], a[1], self.mem.get(self._r(a[0], a[2]), 0))
            elif name == "read":
                if self.read_input is None:
                    raise ProgramError("the program reads an ADC result: pass read_input")
                ch, page, half, reg = a
                ro = next(i for i, r in enumerate(self.soccfg["readouts"]) if r["tproc_ch"] == ch)
                iq = self.read_input(ro, self.clock / self.f_time, self)
                upper = half == QickProgram.op_codes["upper"]
                self._w(page, reg, int(iq[1 if upper else 0]))
            elif name == "loopnz":
                page, reg, target = a
                taken = self._r(page, reg) != 0
                self.clock += LOOPNZ_CYCLES[taken]
                if taken:
                    if self.fast_forward and self._can_skip(target, pc - 1, page, reg):
                        self._skip(target, pc - 1, page, reg)
                    self.reg[page][reg] -= 1
                    pc = target
            elif name == "condj":
                page, r1, op, r2, target = a
                taken = self._cmp(op, self._r(page, r1), self._r(page, r2))
                self.clock += CONDJ_CYCLES[taken]
                if taken:
                    pc = target
            elif name == "end":
                break
            else:
                raise ProgramError(f"instruction {name} is not emulated")
        if self.events:  # a program without a shot counter (CW tones)
            self._close_shot()
        self._attach_envelopes()
        return Timeline(self.blocks, self.max_late, n, self.min_lead)

    def _attach_envelopes(self):
        for block in self.blocks:
            for p in block.pulses:
                if p.addr is None:
                    continue
                for addr, env in self.envelopes.get(p.gen, {}).items():
                    if addr <= p.addr and p.addr + p.n_samples <= addr + len(env):
                        p.envelope = env[p.addr - addr : p.addr - addr + p.n_samples]
                        break
                else:
                    raise ProgramError(
                        f"generator {p.gen} plays samples {p.addr}..{p.addr + p.n_samples}, "
                        "where no envelope was loaded"
                    )
