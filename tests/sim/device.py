"""SimSoc: a board stand-in that runs the compiled program and asks a simulated device for IQ.

`SimSoc(device)` is a `qicklab.core.fakes.FakeSoc`: pass it as `soc` to an experiment (or patch
`qicklab.core.context.makeProxy` with `sim_make_proxy(device)` and run a PLAN). When a program
starts, its machine code goes through `tests.sim.tproc_v1.Emulator` and the device is called
with what the board would play. A device implements what its experiment uses:

    shots(block, rng) -> complex array (block.n, len(block.readouts))
        length-normalized IQ (what qicklab saves) of every readout of every shot of the block;
    decimated(block, readout, n_samples, dt_us, rng) -> complex array (n_samples,)
        one capture of the decimated buffer.

`block` is a `tests.sim.tproc_v1.Block`. Accumulated values are scaled by the window and rounded
to integers, as the board returns them. A device knows only the emulated timeline: it never sees
the experiment's cfg, so a pulse the program does not play, or plays at the wrong time or
frequency, changes the simulated data.
"""

import numpy as np

from qicklab.core import fakes
from tests.sim.tproc_v1 import Emulator


class SimSoc(fakes.FakeSoc):
    def __init__(self, device, soccfg=None, seed=0, allow_late_cycles=0.0, fast_forward=True):
        super().__init__()
        self.device = device
        self.soccfg = soccfg if soccfg is not None else fakes.FakeSocCfg()
        self.rng = np.random.default_rng(seed)
        self.allow_late_cycles = allow_late_cycles
        self.fast_forward = fast_forward
        self.timelines = []  # one per program run, oldest first
        self._binprog, self._envelopes, self._nqz = None, {}, {}
        self._chunks = []

    # what the program loads -------------------------------------------------------------------
    def load_bin_program(self, binprog, **kwargs):
        self._binprog = [int(w) for w in binprog]
        self._record("load_bin_program", binprog, **kwargs)

    def load_pulse_data(self, ch, data, addr):
        iq = np.asarray(data, dtype=float)
        maxv = self.soccfg["gens"][ch]["maxv"]
        end = addr + len(iq)
        held = self._envelopes.setdefault(ch, {})
        for other in [a for a, e in held.items() if a < end and addr < a + len(e)]:
            del held[other]  # overwritten
        held[addr] = (iq[:, 0] + 1j * iq[:, 1]) / maxv
        self._record("load_pulse_data", ch, data=data, addr=addr)

    def set_nyquist(self, ch, nqz, **kwargs):
        self._nqz[ch] = nqz
        self._record("set_nyquist", ch, nqz, **kwargs)

    # runs -------------------------------------------------------------------------------------
    def _emulate(self):
        read_input = getattr(self.device, "read_input", None)
        emulator = Emulator(
            self.soccfg,
            self._binprog,
            envelopes=self._envelopes,
            ro_length=self._ro_len,
            read_input=read_input,
            fast_forward=self.fast_forward and read_input is None,
        )
        timeline = emulator.run()
        if timeline.max_late_cycles > self.allow_late_cycles:
            raise AssertionError(
                f"the program is {timeline.max_late_cycles:.0f} tProc cycles late: the board "
                "would play that pulse late and report nothing"
            )
        self.timelines.append(timeline)
        return timeline

    def start_readout(self, total_count, counter_addr, ch_list, reads_per_shot, **kwargs):
        self._record("start_readout", total_count, counter_addr=counter_addr, ch_list=ch_list,
                     reads_per_shot=reads_per_shot, **kwargs)  # fmt: skip
        timeline = self._emulate()
        if timeline.n_shots != total_count:
            raise AssertionError(f"{timeline.n_shots} shots played, {total_count} expected")
        self._chunks = []
        for block in timeline.blocks:
            iq = np.asarray(self.device.shots(block, self.rng), dtype=complex)
            if iq.shape != (block.n, len(block.readouts)):
                raise AssertionError(
                    f"device.shots returned {iq.shape}, block has {block.n} shots of "
                    f"{len(block.readouts)} reads"
                )
            data = []
            for ch, n in zip(ch_list, reads_per_shot, strict=True):
                columns = [i for i, r in enumerate(block.readouts) if r.ro == ch]
                if len(columns) != n:
                    raise AssertionError(f"readout {ch}: {len(columns)} triggers, {n} expected")
                z = iq[:, columns].ravel() * self._ro_len[ch]
                data.append(np.stack([np.round(z.real), np.round(z.imag)], 1).astype(np.int64))
            self._chunks.append(
                (block.n, (data, (block.n * block.period_us * 1e-6, block.n, 0, 0)))
            )

    def poll_data(self, *args, **kwargs):
        chunks, self._chunks = self._chunks, []
        return chunks

    def start_tproc(self):
        self._record("start_tproc")
        self._emulate()

    def get_accumulated(self, ch, address=0, length=1):
        return np.zeros((int(length), 2), dtype=np.int64)

    def get_decimated(self, ch, address=0, length=1):
        f_out = self.soccfg["readouts"][ch]["f_output"]
        out = []
        for block in self.timelines[-1].blocks:
            for _ in range(block.n):
                for r in block.readouts:
                    if r.ro == ch:
                        n = self._ro_len[ch]
                        out.append(self.device.decimated(block, r, n, 1.0 / f_out, self.rng))
        z = np.concatenate(out)[: int(length)]
        return np.stack([z.real, z.imag], axis=1)


def sim_make_proxy(device, **kwargs):
    """Replacement for `makeProxy`: every connect gets a SimSoc on `device` (kept as .socs)."""

    def make(*args, **ignored):
        soccfg = fakes.FakeSocCfg()
        soc = SimSoc(device, soccfg=soccfg, **kwargs)
        make.socs.append(soc)
        return soc, soccfg

    make.socs = []
    return make


def telegraph(rate01, rate10, dt_s, n, rng, start=None):
    """Exact two-state telegraph record of `n` samples `dt_s` apart (0/1 integers)."""
    total = rate01 + rate10
    if total <= 0:
        return np.full(n, 0 if start is None else start, dtype=int)
    p1 = rate01 / total
    decay = np.exp(-total * dt_s)
    p01, p10 = p1 * (1 - decay), (1 - p1) * (1 - decay)
    state = int(rng.random() < p1) if start is None else int(start)
    out = np.empty(n, dtype=int)
    i = 0
    while i < n:  # dwell by dwell: geometric in units of samples
        stay = rng.geometric(p10 if state else p01) if (p10 if state else p01) > 0 else n
        out[i : i + stay] = state
        i += stay
        state = 1 - state
    return out
