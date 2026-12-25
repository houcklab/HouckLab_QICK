"""Two charge-parity detectors on one line, read in turn for hours (docs/experiments/two_qubit_parity.md)."""

import time

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram

from qicklab.analysis import two_qubit_parity as tp
from qicklab.core.acquisition import acquire_with_retry, raw_shot_buffers
from qicklab.core.experiment import ExperimentClass
from qicklab.core.limits import check_program
from qicklab.core.readout import cover_readout_window
from qicklab.core.schedule import RepPeriodMixin

_LOG = "[TwoQubitParity]"
# largest tolerable share of episodes that both qubits have (next-detector report, section 6)
NEEDED = ((0.006, "all kinds of episodes"), (0.02, "bursts only"))
NEARLY_BLIND = 10  # percent of the common bursts of one length found in both qubits


def _names(lengths_us):
    return [f"{x:g} us" if x < 1000 else f"{x / 1000:g} ms" for x in lengths_us]


class TwoQubitParityProgram(RepPeriodMixin, AveragerProgram):
    """Per shot one undriven read of each qubit: one generator, a readout channel for each.

    A readout has one downconversion frequency for the whole program; the generator takes a new
    frequency with every pulse, and its phase counter runs on, so both tones keep their phase.
    """

    def initialize(self):
        cfg = self.cfg
        cfg["reps"], cfg["rounds"] = cfg["shots"], 1  # rounds > 1 would keep the last round only
        gen = cfg["res_ch"]
        self.declare_gen(ch=gen, nqz=cfg["nqz"])
        cover_readout_window(self, cfg)
        qubits = (
            (cfg["pulse_freq"], cfg["pulse_gain"]),
            (cfg["partner_freq"], cfg["partner_gain"]),
        )
        self.reads = []
        for ro, (freq, gain) in zip(cfg["ro_chs"], qubits, strict=True):
            window = self.readout_window_cycles[ro]
            self.declare_readout(ch=ro, length=window, freq=freq, gen_ch=gen)
            self.reads.append((ro, self.freq2reg(freq, gen_ch=gen, ro_ch=ro), gain))
        self.synci(200)  # time to write the first registers

    def body(self):
        cfg = self.cfg
        for ro, freq, gain in self.reads:
            last = ro == cfg["ro_chs"][-1]
            self.set_pulse_registers(
                ch=cfg["res_ch"],
                style="const",
                freq=freq,
                phase=cfg["res_phase"],
                gain=gain,
                length=self.readout_tone_cycles,
            )
            self.measure(
                pulse_ch=cfg["res_ch"],
                adcs=[ro],
                adc_trig_offset=self.adc_trig_offset_cycles,
                wait=last,
                syncdelay=self.us2cycles(cfg["relax_delay"]) if last else 0,
            )

    def read_lag_us(self):
        """From the ADC window of the first qubit to that of the second: the first sync of a shot."""
        start = next(i for i, x in enumerate(self.prog_list) if x.get("label") == "LOOP_J")
        lag = next(x["args"][0] for x in self.prog_list[start:] if x["name"] == "synci")
        return lag / float(self.soccfg["tprocs"][0]["f_time"])

    def acquire(self, soc, progress=False):
        """Complex reads (2, shots), normalized by the window."""
        super().acquire(soc, progress=progress)
        out = []
        for ro, i, q in zip(self.cfg["ro_chs"], *raw_shot_buffers(self), strict=True):
            out.append((i + 1j * q) / self.readout_window_cycles[ro])
        return np.array(out)


class TwoQubitParity(ExperimentClass):
    """Shared parity switches and episodes of two qubits. docs/experiments/two_qubit_parity.md"""

    def acquire(self, progress=False):
        cfg = self.cfg
        prog = TwoQubitParityProgram(self.soccfg, dict(cfg))
        check_program(prog)
        period_us, lag_us = prog.scheduled_rep_period_us(), prog.read_lag_us()
        ro = cfg["ro_chs"][0]
        window_us = prog.readout_window_cycles[ro] / self.soccfg["readouts"][ro]["f_output"]
        record_s = cfg["shots"] * period_us * 1e-6
        if record_s < tp.MIN_RECORD_S:
            raise ValueError(
                f"shots: a record of {cfg['shots']} shots lasts {record_s:.1f} s, the analysis needs "
                f"{tp.MIN_RECORD_S:.0f} s: {int(np.ceil(tp.MIN_RECORD_S / period_us * 1e6))} shots"
            )
        n_records = max(1, int(np.ceil(cfg["duration_s"] / record_s - 1e-9)))
        data = {"window_us": window_us, "period_us": period_us, "read_lag_us": lag_us}
        print(
            f"{_LOG} {n_records} records of {record_s:.0f} s; each qubit is read every "
            f"{period_us:.2f} us for {window_us:.2f} us, the second one {lag_us:.2f} us after the "
            f"first; {16e-9 * cfg['shots'] * n_records:.1f} GB. Ctrl-C stops and keeps the data"
        )
        self.save_config()  # a run that is killed is still a complete record
        super().save_data(data)
        t0, self.stopped_by, told = time.time(), None, False
        self.data = {"config": cfg, "data": data}
        try:
            for r in range(n_records):
                begin = time.time() - t0
                z = acquire_with_retry(
                    lambda: TwoQubitParityProgram(self.soccfg, dict(cfg)),
                    self.soc,
                    label="TwoQubitParity",
                )
                self._append(z, begin)
                self._report_blobs(r, n_records, z)
                told = told or self._report_visibility(z)
        except (Exception, KeyboardInterrupt) as err:  # what is in the file is still a measurement
            print(f"{_LOG} stopped by {err!r}")
            self.stopped_by = err
        data["stopped_by"] = "" if self.stopped_by is None else repr(self.stopped_by)
        data["t_s"] = self._complete_records()
        if self.stopped_by is not None and not len(data["t_s"]):
            raise self.stopped_by
        return self.data

    def _append(self, z, begin):
        """The raw reads of one record go to the file at once, (records, qubits, shots), float32.

        The start time is written last: a record without one was interrupted.
        """
        with self.datafile() as f:
            for key, x in (("shots_i", z.real), ("shots_q", z.imag), ("t_s", np.array(begin))):
                x = x.astype(float if key == "t_s" else np.float32)[None]
                if key not in f:
                    f.create_dataset(key, data=x, maxshape=(None, *x.shape[1:]), chunks=x.shape)
                else:
                    f[key].resize(len(f[key]) + 1, axis=0)
                    f[key][-1] = x[0]

    def _complete_records(self):
        """Start times of the complete records; a part of one that was interrupted is taken off."""
        with self.datafile() as f:
            keys = ("shots_i", "shots_q", "t_s")
            done = min(len(f[key]) if key in f else 0 for key in keys)
            for key in keys:
                if key in f:
                    f[key].resize(done, axis=0)
            return f["t_s"][()] if done else np.empty(0)

    def _report_blobs(self, r, n_records, z):
        """Blob separation of both qubits at the bias of this record, with a warning near a node."""
        text, warn, d = [], False, self.data["data"]
        z = z[:, :100_000]
        lost = tp.lost_reads(z)
        for name, x in zip("AB", z):
            try:
                part = tp.decode(x, d["window_us"], d["period_us"], lost)
                text.append(f"{name} {part['separation']:.1f} sigma, {part['rate_hz']:.0f} /s")
                warn |= part["separation"] < tp.WARN_SEPARATION
            except ValueError:
                text.append(f"{name} one blob")
                warn = True
        print(f"  record {r + 1}/{n_records}: " + "; ".join(text))
        if warn:
            print("  WARNING: a qubit is near its node (or its readout is off): move the charge bias "
                  "to where both show two blobs")  # fmt: skip

    def _report_visibility(self, z):
        """Which common bursts the run can see, while there is still time to change it. Returns True
        when it has been said. An error here is printed and does not stop the acquisition."""
        d = self.data["data"]
        try:
            seen = tp.burst_visibility(z, d["window_us"], d["period_us"], d["read_lag_us"])
        except Exception as err:
            print(f"  which common bursts can be seen is not known: {err!r}")
            return True
        if seen is None:  # a qubit without two blobs: the next record may have them
            return False
        names, both = np.array(_names(tp.BURSTS_US)), 100 * seen[:, 2]
        print(f"  common bursts of {tp.BURST_SWITCHES} switches in each qubit that would be found in both: "
              + ", ".join(f"{name} {x:.0f} %" for name, x in zip(names, both)))  # fmt: skip
        if (both < NEARLY_BLIND).any():
            print(f"  WARNING: nearly blind to common bursts of {', '.join(names[both < NEARLY_BLIND])}: "
                  "few pairs of episodes will say nothing about them. A lower switching rate, a "
                  "shorter period or more separation helps")  # fmt: skip
        return True

    def records(self):
        """The records in the file, one (z_a, z_b) at a time."""
        with self.datafile() as f:
            for r in range(len(f["t_s"])):
                z = f["shots_i"][r] + 1j * f["shots_q"][r].astype(float)
                yield z[0], z[1]

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        print(f"\n{_LOG} analyzing {len(d['t_s'])} records")
        result = tp.analyze(self.records(), d["window_us"], d["period_us"], d["read_lag_us"])
        d.update(result)
        if not result["ok"]:
            print(f"{_LOG} no result: {result['reason']}")
        else:
            self._report(d)
        self._plot(d, plotDisp, figNum)

    def _report(self, d):
        def percent(key, k):
            h, lo, hi = (100 * d[f"{key}_{x}"][k] for x in ("h", "lo", "hi"))
            return f"{h:.2g} [{lo:.2g}, {hi:.2g}] %" if lo > 0 else f"below {hi:.2g} %"

        print(f"  {d['live_s'] / 3600:.2f} h of data after cuts; 95 % intervals and limits")
        for k, name in enumerate(("A (readout qubit)", f"B (qubit {self.cfg['partner']})")):
            (rise, fall), mean = d["mean_gains_hz"][k], d["mean_rate_hz"][k]
            print(f"  {name}: {rise:.3g} per second one way, {fall:.3g} back, mean "
                  f"{(rise + fall) / 2:.3g}; {mean:.3g} switches per second of record")  # fmt: skip
        print(
            "    the rates below count switches per second of record, both ways together, 2ab/(a + b)"
        )
        w = d["best_window_us"]
        if d["seen"]:
            print(
                f"  {'SIMULTANEOUS' if d['doubt'] else 'SHARED'} switches: {d['shared_h_hz']:.3g} "
                f"[{d['shared_lo_hz']:.3g}, {d['shared_hi_hz']:.3g}] per second within {w:.0f} us "
                f"({d['z']:.1f} sigma)"
            )
            if d["doubt"]:
                print(f"    NOT shown to be shared parity switches: {d['doubt']}")
            print(f"    B after A by {d['order_us']:.1f} +- {d['order_err_us']:.1f} us")
        else:
            print(
                f"  no shared switches seen ({d['z']:.1f} sigma): below {d['shared_hi_hz']:.2g} per "
                f"second within {w:.0f} us"
            )
        if np.isfinite(d["later_hz"]):
            print(
                f"  within {d['later_window_us']:.0f} us there are more: {d['later_hz']:.3g} +- "
                f"{d['later_err_hz']:.2g} per second. The two qubits do not switch at the same moment: "
                "a delay, or bursts. Use this rate"
            )
        for k, (mine, other) in enumerate(("AB", "BA")):
            print(f"    switches of {mine} that {other} makes too, beyond chance: "
                  f"{percent('best_share', k)}")  # fmt: skip
        s, err = d["corr_shared_hz"], d["corr_shared_err_hz"]
        text = f"{s:.3g} +- {err:.2g} per second"
        if np.isnan(s):
            text = f"not used, the two rates of a qubit differ by more than {tp.MAX_RATIO} times"
        print(f"  without a threshold: {text}")
        print(f"  within +-{d['windows_us'][-1] / 1e3:.0f} ms chance alone gives a partner to "
              f"{100 * d['chance'][0, -1]:.0f} % / {100 * d['chance'][1, -1]:.0f} % of the switches")  # fmt: skip
        for k, (mine, other) in enumerate(("AB", "BA")):
            head = f"  episodes of {mine}: {d['episodes_per_hour'][k]:.3g} per hour"
            if not d["episode_valid"][k]:
                print(head)
                continue
            print(f"{head}; found in {other} too within 10 ms: {percent('episode_share', k)}; around "
                  f"one, {other} makes {d['extra_switches'][k]:.2g} +- {d['extra_switches_err'][k]:.1g} "
                  "additional switches")  # fmt: skip
        print(f"  found in both at once: {d['pairs_per_hour']:.3g} per hour, 95 % interval "
              f"[{d['pairs_per_hour_lo']:.2g}, {d['pairs_per_hour_hi']:.2g}], chance included; "
              "bursts that the search misses (next lines) are not in this number")  # fmt: skip
        self._report_bursts(d)
        if d["cut_pairs"]:
            print(f"  {d['cut_pairs']} simultaneous switches were taken for glitches; "
                  f"{100 * np.nanmean(d['cut_share']):.2g} % of the time is cut out")  # fmt: skip
        if d["warnings"]:
            print(f"  WARNING: {d['warnings']}")

    @staticmethod
    def _report_bursts(d):
        """What the run says about common bursts of each length, with what the search misses."""
        print(
            f"  common bursts of {tp.BURST_SWITCHES} switches in each qubit, put into the simulated twin:"
        )
        names = _names(d["burst_us"])
        for k, name in enumerate(names):
            a, b, both = 100 * d["burst_seen"][k]
            text = f"found in A {a:.0f} %, in B {b:.0f} %, in both {both:.0f} %"
            text += ", nearly blind" if both < NEARLY_BLIND else ""
            h, lo, hi = (d[f"burst_per_hour_{x}"][k] for x in ("h", "lo", "hi"))
            rate = f"at most {d['burst_limit_per_hour'][k]:.2g} per hour in this run"
            if d["seen"] and np.isfinite(h):
                rate = f"{h:.2g} [{lo:.2g}, {hi:.2g}] per hour would leave as many shared switches as seen"
            print(f"    {name}: {text}; {rate}")
        for need, what in NEEDED:
            shown = np.all(d["burst_share_hi"] < need, axis=1)  # a limit that is NaN shows nothing
            text = "not shown for any length"
            if shown.any():
                text = "shown for bursts of " + ", ".join(np.array(names)[shown])
                if not shown.all():
                    text += "; not shown for " + ", ".join(np.array(names)[~shown])
            print(f"    share of common episodes below {100 * need:g} % ({what}): {text}")

    def _plot(self, d, plot_disp, fig_num):
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), num=fig_num, clear=True)
        hours = d["t_s"] / 3600
        twin = axs[0, 0].twinx()
        for k, name in enumerate("AB"):
            axs[0, 0].plot(hours, d["separation"][:, k], "o-", ms=3, color=f"C{k}", label=name)
            twin.plot(hours, d["rate_hz"][:, k], "s--", ms=3, mfc="none", color=f"C{k}")
        axs[0, 0].axhline(tp.WARN_SEPARATION, color="gray", lw=0.8)
        axs[0, 0].set(xlabel="time (h)", ylabel="blob separation (sigma)")
        twin.set_ylabel("switches per second (dashed)")
        axs[0, 0].legend()
        if not np.isfinite(d["separation"]).any():
            self._say(axs[0, 0], "no record with two blobs")
        if d["ok"]:
            self._plot_result(axs, d)
        else:
            empty = ("share with a partner", "time differences", "estimate without a threshold")
            for ax, what in zip((axs[0, 1], axs[1, 0], axs[1, 1]), empty):
                self._say(ax, f"{what}: no result")
        fig.suptitle(f"{self.titlename}: parity switches shared by two qubits")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plot_disp:
            plt.show(block=True)
        plt.close(fig)

    @staticmethod
    def _say(ax, text):
        ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center", va="center", color="gray")

    def _plot_result(self, axs, d):
        w = d["windows_us"] / 1e3
        for k, name in enumerate("AB"):
            h, lo, hi = (100 * d[f"share_{x}"][k] for x in ("h", "lo", "hi"))
            shift = 1.03 ** (2 * k - 1)
            axs[0, 1].errorbar(w * shift, h, yerr=[np.maximum(h - lo, 0), np.maximum(hi - h, 0)],
                               fmt="o", ms=4, color=f"C{k}", label=f"switches of {name}")  # fmt: skip
        axs[0, 1].axhline(0, color="gray", lw=0.8)
        axs[0, 1].axvline(d["best_window_us"] / 1e3, color="gray", ls=":")
        axs[0, 1].set(xscale="log", xlabel="coincidence window +-w (ms)",
                      ylabel="share with a partner, beyond chance (%)")  # fmt: skip
        top = 2 * 100 * np.max(d["best_share_hi"])
        if np.isfinite(top) and top > 0:
            axs[0, 1].set_ylim(-0.5 * top, top)
        elif not np.isfinite(d["share_h"]).any():
            self._say(axs[0, 1], "no result")
        axs[0, 1].legend()
        lag = d["lag_us"]
        axs[1, 0].step(lag, d["lag_counts"], where="mid", color="C2", label="measured")
        axs[1, 0].step(lag, d["lag_chance"], where="mid", color="gray", label="by chance (shifted)")
        axs[1, 0].set(xlabel="nearest switch of B after one of A (us)", ylabel="switches")
        axs[1, 0].legend()
        x, y = d["corr_lags_us"] / 1e3, 100 * d["corr_ln_ratio"]
        axs[1, 1].errorbar(x, y, yerr=100 * d["corr_ln_ratio_err"], fmt="o", ms=4, color="C3")
        axs[1, 1].plot(x, 100 * d["corr_fit"], color="C3", lw=1)
        if np.isnan(d["corr_shared_hz"]):
            self._say(axs[1, 1], "not used: unequal rates 0 to 1 and 1 to 0")
        axs[1, 1].set(
            xlabel="time w between the reads (ms)", ylabel="100 x ln R(w), fit: shared rate"
        )

    def save_data(self, data=None):
        """Results and settings; the raw reads are in the file since they were taken."""
        print(f"Saving {self.fname}")
        super().save_data((self.data if data is None else data)["data"])
