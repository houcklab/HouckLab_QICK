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

from qicklab.analysis.hidden_parity import (
    BURSTS_US,
    LIMIT_DWELLS,
    LIMIT_SHIFTS,
    LR_HIDDEN,
    analyze_hidden_share,
)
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
        head, indent = f"  {length:6.2f} us, gain {gain}: ", " " * 12
        if r["verdict"] == "failed":
            print(head + f"no result: {r['reason']}")
            return
        times = r["exit_ratio"]
        how = f"{times:.2g} times faster" if times > 1 else f"{1 / times:.2g} times more slowly"
        limits = zip(r["fh_limit"], LIMIT_SHIFTS)
        share = f"fH {r['fh']:.3f} [{r['fh_lo']:.3f}, {r['fh_hi']:.3f}]"
        flow = (
            f"visible B to hidden {r['exchange_hz']:.0f} +/- {r['exchange_err_hz']:.0f} /s, dwell in "
            f"H {r['dwell_us']:.0f} +/- {r['dwell_err_us']:.0f} us"
        )
        found = f"HIDDEN state: a share {share} of the switches out of A; {flow}"
        if r["fh_lo"] < 5e-4:  # printed as 0.000
            found = (
                f"a third state next to A, but NO hidden parity switches: the share {share} reaches 0. "
                f"It is entered from B, its own parity; {flow}. An excited level of B that lies near A "
                "looks like this"
            )
        text = {
            "hidden": found,
            "none": "no hidden state seen; 95 % limits on fH for an H that lives "
            f"{LIMIT_DWELLS[0]:g} read periods or longer: "
            + ", ".join(f"{f:.2g} at {x:g} sigma from its blob" for f, x in limits),
            "level": f"a third state that leaves to A {how} than the parity switches (2 ln L "
            f"+{r['exit_lr']:.0f}), dwell {r['dwell_us']:.0f} us: a LEVEL, not a hidden parity. No fH",
            "third": f"a THIRD state that leaves to A {how} than the parity switches (2 ln L "
            f"+{r['exit_lr']:.0f}), dwell {r['dwell_us']:.0f} us: a level, or a hidden parity with a rate of its "
            f"own (then fH {r['free_fh']:.3f} +/- {r['free_fh_err']:.3f}). The rates do not tell which",
            "unclear": f"UNCLEAR, no fH: {r['reason']}. A third state gains {r['lr']:.0f} in 2 ln L "
            f"({LR_HIDDEN:g} needed). Below: the fit without one",
        }[r["verdict"]]
        rates = (
            "no switching rates: the fit without a third state gives {:.0f} /s out of A and {:.0f} /s "
            "out of B, wrong if the third state is real"
        ).format(*r["two_state_hz"])
        if r["verdict"] == "third":
            rates = (
                "parity switches out of A: {:.0f} /s if it is a level, {:.0f} /s if it is a hidden parity; "
                "{:.0f} +/- {:.0f} /s out of B"
            ).format(*r["range_ab_hz"], r["rate_ba_hz"], r["rate_ba_err_hz"])
        if np.isfinite(r["rate_ab_hz"]):
            rates = (
                f"parity switches {r['rate_ab_hz']:.0f} +/- {r['rate_ab_err_hz']:.0f} /s out of A, "
                f"{r['rate_ba_hz']:.0f} +/- {r['rate_ba_err_hz']:.0f} /s out of B"
            )
        print(head + text)
        print(
            f"{indent}separation {r['separation_sigma']:.1f} sigma, blob B {r['width_ratio']:.2f} "
            f"times as wide as A; {rates}"
        )
        print(
            f"{indent}taken out: blob motion of {r['block_motion_sigma']:.2g} sigma rms from block to "
            f"block, distance change of {100 * r['block_stretch']:.2g} % rms"
        )
        if r["warnings"]:
            print(f"{indent}WARNING: {r['warnings']}")
        if np.isfinite(r["burst_cost"]).any():
            cost = ", ".join(f"{c:.2g} at {t:g} us" for c, t in zip(r["burst_cost"], BURSTS_US))
            print(f"{indent}switches needed per burst, relative to an ideal read: {cost}")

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
