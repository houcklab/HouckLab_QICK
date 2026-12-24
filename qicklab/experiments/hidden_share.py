"""Share of parity switches hidden in a short read, against read length and readout gain.

Undriven single shots (UndrivenSingleShotProgram) at every setting of a read length x readout gain
grid, in short blocks: each round takes one block of every setting in a new random order, so a slow
drift of the offset charge or of the blobs reaches all settings alike. The raw I/Q is written to the
file before the analysis starts; qicklab.analysis.hidden_parity then fits every setting.
docs/experiments/hidden_share.md
"""

import time

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.hidden_parity import BURSTS_US, LIMIT_SHIFTS, analyze_hidden_share
from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.experiment import ExperimentClass, h5_array, write_h5_provenance
from qicklab.core.limits import check_program
from qicklab.experiments.undriven_single_shot import UndrivenSingleShotProgram

_LOG = "[HiddenShare]"


class HiddenShareProgram(UndrivenSingleShotProgram):
    """UndrivenSingleShotProgram under its own name: one block at one read length and gain."""


class HiddenShare(ExperimentClass):
    """Read length x readout gain series of undriven shots with the hidden-state analysis.

    `plan`: read_lengths [us], gains [DAC], rounds, shots (per block). The cfg is the regime-B
    working config; each block is a copy with its own readout_length / length / pulse_gain / shots.
    """

    def __init__(self, plan=None, **kwargs):
        super().__init__(**kwargs)
        self.plan = plan

    def _program(self, length_us, gain):
        cfg = dict(self.cfg)
        cfg["readout_length"], cfg["pulse_gain"] = float(length_us), int(gain)
        cfg["length"] = cfg["adc_trig_offset"] + cfg["readout_length"]
        cfg["shots"] = int(self.plan["shots"])
        return HiddenShareProgram(self.soccfg, cfg)

    def acquire(self, progress=False):
        p = self.plan
        lengths, gains = np.asarray(p["read_lengths"], float), np.asarray(p["gains"], int)
        shape = (lengths.size, gains.size)
        d = {"read_lengths_us": lengths, "gains": gains}
        for key in ("window_us", "period_us"):
            d[key] = np.empty(shape)
        for n, m in np.ndindex(shape):  # every setting compiles before the first block is taken
            prog = self._program(lengths[n], gains[m])
            check_program(prog)
            ro = self.cfg["ro_chs"][0]
            f_out = float(self.soccfg["readouts"][ro]["f_output"])
            d["window_us"][n, m] = prog.readout_window_cycles[ro] / f_out
            d["period_us"][n, m] = prog.scheduled_rep_period_us()
        block = (*shape, p["rounds"], p["shots"])
        d["shots_i"], d["shots_q"] = (np.full(block, np.nan, np.float32) for _ in range(2))
        d["t_s"] = np.full(block[:3], np.nan)
        rng, t0 = np.random.default_rng(0), time.time()
        reads_s = p["rounds"] * p["shots"] * d["period_us"].sum() * 1e-6
        print(f"{_LOG} {shape[0]} read lengths x {shape[1]} gains, {p['rounds']} rounds of "
              f"{p['shots']} reads: {reads_s / 60:.1f} min of reads")  # fmt: skip
        self.data = {"config": self.cfg, "data": d}
        try:
            for r in range(p["rounds"]):
                for k in rng.permutation(lengths.size * gains.size):
                    n, m = divmod(int(k), gains.size)
                    d["t_s"][n, m, r] = time.time() - t0
                    i, q = acquire_with_retry(
                        lambda n=n, m=m: self._program(lengths[n], gains[m]),
                        self.soc,
                        label="HiddenShare",
                    )
                    d["shots_i"][n, m, r], d["shots_q"][n, m, r] = i[0][0], q[0][0]
                print(f"  round {r + 1}/{p['rounds']} done, {time.time() - t0:.0f} s")
        finally:
            self.save_data()  # the raw reads are on disk before the analysis, also after an error
        return self.data

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (data or self.data)["data"]
        shape = d["period_us"].shape
        results = np.empty(shape, dtype=object)
        n_reads = d["shots_i"][0, 0].size
        print(f"\n{_LOG} fitting {results.size} settings of {n_reads} reads")
        for n, m in np.ndindex(shape):
            done = np.isfinite(d["t_s"][n, m]) & np.isfinite(d["shots_i"][n, m]).all(axis=1)
            results[n, m] = res = analyze_hidden_share(
                d["shots_i"][n, m][done],
                d["shots_q"][n, m][done],
                d["window_us"][n, m],
                d["period_us"][n, m],
            )
            self._report(d["window_us"][n, m], d["gains"][m], res)
        for key in results[0, 0]:
            stack = np.array([results[k][key] for k in np.ndindex(shape)])
            d[key] = stack.reshape(*shape, *stack.shape[1:])
        self._plot(d, plotDisp, figNum)

    @staticmethod
    def _report(length, gain, r):
        head = f"  {length:6.2f} us, gain {gain}: "
        if r["verdict"] == "failed":
            print(head + f"no result: {r['reason']}")
            return
        cost = ", ".join(f"{c:.2g} at {t:g} us" for c, t in zip(r["burst_cost"], BURSTS_US))
        text = {
            "hidden": f"fH {r['fh']:.3f} [{r['fh_lo']:.3f}, {r['fh_hi']:.3f}], visible B to hidden "
            f"{r['exchange_hz']:.0f} +/- {r['exchange_err_hz']:.0f} /s, dwell in H "
            f"{r['dwell_us']:.0f} +/- {r['dwell_err_us']:.0f} us",
            "none": "no hidden state; 95 % limits on fH "
            + ", ".join(f"{f:.2g} at {s:g} sigma" for f, s in zip(r["fh_limit"], LIMIT_SHIFTS)),
            "level": f"a third state that leaves to A {r['exit_ratio']:.0f} times faster than the "
            f"parity switches (dwell {r['dwell_us']:.0f} us): an excited level, no fH given",
        }[r["verdict"]]
        print(head + f"separation {r['separation_sigma']:.1f} sigma, {text}")
        if np.isfinite(r["burst_cost"]).any():
            print(f"{'':12}switches needed per burst, relative to an ideal read: {cost}")
        if r["warnings"]:
            print(f"{'':12}WARNING: {r['warnings']}")

    def _plot(self, d, plot_disp, fig_num):
        while plt.fignum_exists(num=fig_num):
            fig_num += 1
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), num=fig_num, sharex=True)
        length = d["window_us"][:, 0]
        for m, gain in enumerate(d["gains"]):
            color, label = f"C{m}", f"gain {gain}"
            fh, lo, hi = (d[k][:, m] for k in ("fh", "fh_lo", "fh_hi"))
            axs[0, 0].errorbar(
                length, fh, yerr=[fh - lo, hi - fh], fmt="o-", color=color, label=label
            )
            limit = d["fh_limit"][:, m, LIMIT_SHIFTS.index(0.5)]
            axs[0, 0].plot(length, limit, "v", mfc="none", color=color)
            axs[0, 1].errorbar(length, d["exchange_hz"][:, m], yerr=d["exchange_err_hz"][:, m],
                               fmt="o-", color=color, label=label)  # fmt: skip
            axs[1, 0].plot(length, d["separation_sigma"][:, m], "o-", color=color, label=label)
            axs[1, 1].plot(length, d["burst_cost"][:, m, 0], "o-", color=color, label=label)
            axs[1, 1].plot(length, d["burst_cost"][:, m, -1], "s--", mfc="none", color=color)
        axs[0, 0].set_ylabel("hidden share fH (triangles: 95 % limit)")
        axs[0, 1].set_ylabel("visible B to hidden (1/s)")
        axs[1, 0].set_ylabel("blob separation (sigma)")
        axs[1, 1].set_ylabel("switches needed / ideal read")
        axs[1, 1].set_title(
            f"bursts of {BURSTS_US[0]:g} us (solid) and {BURSTS_US[-1]:g} us (dashed)"
        )
        axs[0, 0].set_ylim(-0.02, 1.02)
        for ax in axs[1]:
            ax.set_xlabel("read length (us)")
        axs[0, 0].legend(fontsize=8)
        fig.suptitle(f"{self.titlename}: parity switches hidden in a read")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plot_disp:
            plt.show(block=True)
        plt.close(fig)

    def save_data(self, data=None):
        """Results via h5_array; the raw reads once, as float32."""
        print(f"Saving {self.fname}")
        arrays = (data or self.data)["data"]
        with self.datafile() as f:
            for key, value in arrays.items():
                if not key.startswith("shots_"):
                    f.add(key, h5_array(key, value))
                elif key not in f:
                    f.create_dataset(key, data=value)
            write_h5_provenance(f, self)
