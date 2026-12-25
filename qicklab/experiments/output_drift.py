"""Bench loopback: slow drift of an RFSoC output against reference outputs (docs/experiments/output_drift.md)."""

import time

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram

from qicklab.analysis import drift
from qicklab.analysis import phase_noise as pn
from qicklab.core.config import check_gain
from qicklab.core.experiment import ExperimentClass
from qicklab.core.limits import check_program

LEAD_US = 0.5  # tone on before and after the ADC window
GAP_US = 1.0  # between two outputs: the next one starts on a silent line
MAX_FAILED = 5  # points lost in a row before the run stops
ROW_KEYS = ("t_s", "z", "rel_err")  # appended to the file point by point
NEEDS = (5e-5, 1e-4, 1.8e-4, 2.8e-4, 1e-3)  # amplitude drifts of interest
QUESTIONS = {  # baseband output? gates-2q as of 2026-12-25 (3ff9c9d), section 7 item 2
    True: "is a flux pulse steady enough for the symmetric coupler (gates-2q: another coupler leads above "
    "0.018 % rms, or 0.028 % if the phases follow the drift; 240 MHz apart 0.005 % rms costs 1e-5)?",
    False: "how long is the amplitude of a one-qubit pulse good (gates-1q: 0.1 % costs 1e-6)?",
}


class InterleavedOutputsProgram(AveragerProgram):
    """Per shot one constant tone on each output in turn, each with an ADC window inside it.

    All tones and the readouts are at one frequency, rounded to the grid common to all of them.
    """

    def initialize(self):
        cfg = self.cfg
        gens, ros = cfg["gens"], cfg["ro_chs"]
        chans = [self.soccfg["gens"][g] for g in gens] + [self.soccfg["readouts"][r] for r in ros]
        self.freq_mhz = self.soccfg.roundfreq(cfg["out_freq"], chans)
        for r in ros:
            samples = self.us2cycles(cfg["window_us"], ro_ch=r)
            self.declare_readout(ch=r, length=samples, freq=self.freq_mhz, gen_ch=gens[0])
        for g in gens:
            self.declare_gen(ch=g, nqz=cfg["out_nqz"])
            length = self.us2cycles(cfg["window_us"] + 2 * LEAD_US, gen_ch=g)
            if length > 65535:
                raise ValueError(
                    f"window_us {cfg['window_us']}: the tone is longer than 65535 cycles"
                )
            self.set_pulse_registers(
                ch=g,
                style="const",
                freq=self.freq2reg(self.freq_mhz, gen_ch=g, ro_ch=ros[0]),
                phase=0,
                gain=cfg["out_gain"],
                length=length,
            )
        self.synci(200)

    def body(self):
        for g in self.cfg["gens"]:
            self.trigger(adcs=self.cfg["ro_chs"], adc_trig_offset=self.us2cycles(LEAD_US))
            self.pulse(ch=g, t=0)
            self.wait_all()
            self.sync_all(self.us2cycles(GAP_US))


class OutputDrift(ExperimentClass):
    """Amplitude and phase of one output relative to reference outputs, for hours.

    docs/experiments/output_drift.md."""

    def acquire(self, progress=False):
        cfg = self.cfg
        gens = [int(cfg["out_ch"]), *(int(g) for g in cfg["ref_chs"])]
        if len(gens) < 2 or len(set(gens)) < len(gens):
            raise ValueError(
                f"ref_chs: name other generators than out_ch {gens[0]} (got {gens[1:]})"
            )
        check_gain("out_gain", cfg["out_gain"])
        interval, duration = float(cfg["interval_s"]), float(cfg["duration_s"])
        n_points = int(duration // interval) + 1  # a count, so a dry run ends too
        if n_points < 10:
            raise ValueError(f"duration_s / interval_s gives {n_points} points, at least 10 needed")
        progs = []
        for f in cfg["out_freqs"]:
            prog_cfg = {k: cfg[k] for k in ("out_nqz", "out_gain", "ro_chs", "window_us", "reps")}
            prog_cfg |= {"gens": gens, "out_freq": float(f)}
            progs.append(InterleavedOutputsProgram(self.soccfg, prog_cfg))
            check_program(progs[-1])

        self.save_config()  # a run that is killed is still a complete record
        self._append({"gens": gens, "freq_mhz": [p.freq_mhz for p in progs]}, grow=False)
        rows = {k: [] for k in ROW_KEYS}
        t0, failed = time.time(), 0
        print(f"{n_points} points, one every {interval:g} s; Ctrl-C stops and keeps the data")
        try:
            for i in range(n_points):
                time.sleep(max(0.0, t0 + i * interval - time.time()))
                try:
                    point = self._point(progs)
                    failed = 0
                except Exception as exc:  # a lost connection must not end a run of a day
                    failed += 1
                    print(f"point {i} lost: {exc!r}")
                    if failed >= MAX_FAILED:
                        print(f"{failed} points lost in a row: stopping")
                        break
                    continue
                self._append(point)
                for k in ROW_KEYS:
                    rows[k].append(point[k])
                if i == 0:
                    self._report_level(gens, point["z"][0], point["rel_err"][0])
        except KeyboardInterrupt:
            print(f"stopped by hand after {len(rows['t_s'])} points")
        finally:
            self.soc.reset_gens()
        data = {k: np.array(v) for k, v in rows.items()}
        data |= {"gens": np.array(gens), "freq_mhz": np.array([p.freq_mhz for p in progs])}
        self.data = {"config": cfg, "data": data}
        return self.data

    def _point(self, progs):
        """One time point: mean IQ and its relative standard error, (frequency, output, readout)."""
        t, z, err = [], [], []
        for prog in progs:
            start = time.time()
            prog.acquire(self.soc, progress=False)
            t.append(0.5 * (start + time.time()))
            means, errors = [], []
            for raw, ro in zip(prog.get_raw(), prog.ro_chs.values(), strict=True):
                shots = raw.reshape(self.cfg["reps"], -1, 2) / ro["length"]
                iq = shots[..., 0] + 1j * shots[..., 1]
                means.append(iq.mean(0))
                along = (iq * np.exp(-1j * np.angle(means[-1]))).real
                errors.append(along.std(0, ddof=1) / np.sqrt(len(iq)) / np.abs(means[-1]))
            z.append(np.transpose(means))
            err.append(np.transpose(errors))
        return {"t_s": np.array(t), "z": np.array(z), "rel_err": np.array(err)}

    def _append(self, row, grow=True):
        """Add one point to the open-ended datasets of the h5 file and close it again."""
        with self.datafile() as f:
            for k, v in row.items():
                v = np.asarray(v)
                if not grow:
                    f.add(k, v)
                elif k not in f:
                    f.create_dataset(k, data=v[None], maxshape=(None, *v.shape), chunks=True)
                else:
                    f[k].resize(len(f[k]) + 1, axis=0)
                    f[k][-1] = v

    def _report_level(self, gens, z, rel_err):
        # scatter of the shots along the tone: half of the ADC noise in the bandwidth of the window
        shot = np.median((np.abs(z) * rel_err) ** 2) * self.cfg["reps"]
        noise = pn.db(2 * shot * self.cfg["window_us"] * 1e-6 / pn.ADC_FULL_SCALE**2)
        print(f"noise of a read {noise:.1f} dBFS/Hz (published: about {pn.ADC_NOISE_DBFS:.0f})")
        if text := pn.scale_warning(noise):
            print("  " + text)
        for g, row in zip(gens, z, strict=True):
            level = 2 * pn.db(np.abs(row) / pn.ADC_FULL_SCALE)
            print(f"output {g}: ADC level " + ", ".join(f"{x:.1f}" for x in level) + " dBFS")
            if np.max(level) > drift.CLIPS_DBFS:
                print(
                    "  WARNING: above -3 dBFS the ADC compresses and hides drift: add attenuation"
                )
            elif np.min(level) < -25:
                print("  WARNING: weak tone: no output, or too much attenuation")

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        self.results = drift.analyze(d)
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), num=figNum, clear=True)
        n = len(self.results)
        blank = np.full((n, len(drift.WINDOWS_S)), np.nan)
        for j, r in enumerate(self.results):
            self._print(r)
            keys = ("ok", "slope", "slope_err", "slope_upper", "white", "walk", "walk_upper")
            for key in (*keys, "flicker", "flicker_upper"):
                d.setdefault(f"fit_{key}", np.full(n, np.nan))[j] = r["fit"][key]
            for k, change in enumerate(r["changes"]):
                for key in ("fitted", "model", "seen", "rms", "most", "rms_most"):
                    d.setdefault(f"change_{key}", blank.copy())[j, k] = change[key]
            if r["ref"] is None:
                continue  # its drift contains the ADC's: it would set the scale of the figure
            row = 0 if r["quantity"] == "amplitude" else 1
            unit = 100 if row == 0 else 1
            label = f"{r['freq_mhz']:.0f} MHz, {r['gen']}/{r['ref']}"
            label += " (control)" if r["control"] else ""
            hours = (r["t_s"] - r["t_s"][0]) / 3600
            axes[row, 0].plot(hours, unit * (r["y"] - np.nanmean(r["y"])), lw=0.8, label=label)
            tau, dev, low, high = r["allan"]
            if len(tau):
                bars = [unit * (dev - low), unit * (high - dev)]
                axes[row, 1].errorbar(tau, unit * dev, yerr=bars, fmt="o-", ms=3, label=label)
        d["fit_pair"] = np.array(
            [
                f"{r['quantity']} {r['gen']}"
                + ("" if r["ref"] is None else f"/{r['ref']}")
                + f" at {r['freq_mhz']:.3f} MHz"
                for r in self.results
            ]
        )
        for ax, name in zip(axes[:, 0], ("Amplitude ratio (%)", "Phase (rad)"), strict=True):
            ax.set(xlabel="Time (h)", ylabel=name)
        for ax, name in zip(axes[:, 1], ("(%)", "(rad)"), strict=True):
            ax.set(xlabel="Averaging time (s)", ylabel=f"Allan deviation {name}", xscale="log")
            ax.set_yscale("log")
        axes[0, 0].legend(fontsize=7)
        fig.suptitle(self.titlename)
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=False)
            plt.pause(0.1)
        else:
            plt.close(fig)

    @staticmethod
    def _print(r):
        fit, amp = r["fit"], r["quantity"].startswith("amplitude")
        if r["ref"] is None:
            OutputDrift._print_alone(r)
            return
        scale, unit = (100, "%") if amp else (1000, "mrad")
        if amp and not r["control"]:
            print(f"question: {QUESTIONS[r['freq_mhz'] < pn.BASEBAND_MHZ]}")
        kind = "control, reference" if r["control"] else "output"
        print(
            f"--- {r['quantity']} of {kind} {r['gen']} against {r['ref']}, {r['freq_mhz']:.3f} MHz ---"
        )
        if not fit["ok"]:
            print(f"  no fit: {fit['error']}")
            return
        day = 86400 * scale
        if fit["slope_seen"]:
            print(
                f"  slope {fit['slope'] * day:.3g} +- {fit['slope_err'] * day:.1g} {unit} per day"
            )
        else:
            print(f"  slope not resolved: < {fit['slope_upper'] * day:.2g} {unit} per day (95 %)")
        hour = 60 * scale
        if fit["walk_seen"]:
            print(f"  random walk {fit['walk'] * hour:.2g} {unit} after one hour")
        elif fit["flicker_seen"]:
            only = drift.expected_change(fit | {"slope_seen": False}, 3600)
            print(f"  1/f noise, {only * scale:.2g} {unit} between two points one hour apart")
        else:
            print(
                f"  no random walk seen: < {fit['walk_upper'] * hour:.2g} {unit} after one hour (95 %)"
            )
        print(
            f"  scatter of a point {fit['white'] * scale:.2g} {unit}, "
            f"{r['shot'] * scale:.2g} {unit} of it from the shot noise"
        )
        if fit["white"] > 2 * r["shot"]:
            print("    the rest comes from the output, the reference or the bench between them")
        for c in r["changes"]:
            rms, most, seen = (scale * c[k] for k in ("rms", "rms_most", "seen"))
            print(
                f"  within {c['after_s'] / 3600:.0f} h of a calibration: {rms:.2g} {unit} rms, AT MOST "
                f"{most:.2g} {unit} rms (95 % limit of slope and slow noise included); largest "
                f"change seen {seen:.2g} {unit}"
            )
            if amp and r["level_dbfs"] > drift.CLIPS_DBFS:
                print(f"    not judged: at {r['level_dbfs']:.1f} dBFS the ADC hides drift")
            elif amp:
                below = [f"{100 * x:g} %" for x in NEEDS if most < 100 * x]
                text = ", ".join(below) or "none of 0.005, 0.01, 0.018, 0.028, 0.1 %"
                print(f"    rms RELATIVE TO THE REFERENCE stays below: {text}")

    @staticmethod
    def _print_alone(r):
        """The output without a reference: what the ratio hides is in here, with the ADC's drift."""
        print(f"--- amplitude of output {r['gen']} by itself, {r['freq_mhz']:.3f} MHz ---")
        print(
            "  a drift that output and reference share is in here and NOT in the ratios above; so"
        )
        print("  is the drift of the ADC and the attenuator. What decides is a meter (output_hold)")
        for c in r["changes"]:
            print(
                f"  within {c['after_s'] / 3600:.0f} h of a calibration: {100 * c['rms']:.2g} % rms, "
                f"largest change seen {100 * c['seen']:.2g} %"
            )

    def save_data(self, data=None):
        """Write the results next to the points, which are in the file since they were taken."""
        d = (self.data if data is None else data)["data"]
        print(f"Saving {self.fname}")
        super().save_data({k: v for k, v in d.items() if k not in ROW_KEYS})
