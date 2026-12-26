"""Bench loopback: noise of an RFSoC output against offset frequency (docs/experiments/output_noise.md)."""

import time

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram, obtain

from qicklab.analysis import phase_noise as pn
from qicklab.core.config import check_gain
from qicklab.core.experiment import ExperimentClass
from qicklab.core.limits import check_program
from qicklab.core.schedule import RepPeriodMixin

SETTLE_US = 20.0  # tone on before the first trigger
RECORD_SAMPLES = 1024  # decimated buffer of one readout
READS_PER_BLOCK = 16000  # below avg_maxlen (16384), so the streamer cannot fall behind
READ_GAP_US = 0.1  # between two accumulated reads: the loop overhead is about 30 tProc cycles
LONG_LOOP_US = 0.02  # above: a cable for low offsets, useless for the headline
SIDE_MHZ = 50.0  # held level: a tone this far above the readout gives the sign of the axis
SIDE_RECORDS = 4
RAW_KEYS = ("records", "reads", "side_records")  # complex64 in the file
TARGETS = (1e-6, 1e-5)  # errors per pi/2 pulse the one-qubit study asks about
PULSE_PHI0 = 0.20  # full scale of a flux pulse for which gates-2q quotes its white-noise marks
FLUX_TARGET = 6.0  # nPhi0/rtHz above which the symmetric coupler loses its lead: 147 dB Hz
FLUX_MARKS = "3.3 nPhi0/rtHz costs 1e-5 for qubits 120 MHz apart, 1.7 for 240 MHz"
HEIGHT_TARGET = 1.8e-4  # rms of full scale from 1 Hz up (gates-2q at 832349e, section 7 item 2)


class BenchToneProgram(RepPeriodMixin, AveragerProgram):
    """A continuous tone (or held level) on one output and equally spaced ADC windows.

    The generator repeats a constant pulse by itself, so nothing on the output depends on the
    loop. Tone and readout frequencies are rounded to the grid common to both, so the downconverted
    tone sits exactly at out_freq - ro_freq.
    """

    def initialize(self):
        cfg = self.cfg
        gen, ros = cfg["out_ch"], cfg["ro_chs"]
        self.declare_gen(ch=gen, nqz=cfg["out_nqz"])
        for ch in ros:
            self.declare_readout(ch=ch, length=cfg["read_samples"], freq=cfg["ro_freq"], gen_ch=gen)
        reg = self.freq2reg(cfg["out_freq"], gen_ch=gen, ro_ch=ros[0])
        self.set_pulse_registers(
            ch=gen,
            style="const",
            freq=reg,
            phase=0,
            gain=cfg["out_gain"],
            length=self.us2cycles(1.0, gen_ch=gen),
            mode="periodic",
            phrst=0,
        )
        self.synci(200)  # time to write the registers before the tone is due
        self.pulse(ch=gen, t=0)
        self.sync_all(self.us2cycles(SETTLE_US))
        self.out_mhz = self.soccfg.adcfreq(cfg["out_freq"], gen_ch=gen, ro_ch=ros[0])
        self.ro_mhz = self.soccfg.adcfreq(cfg["ro_freq"], gen_ch=gen, ro_ch=ros[0])

    def body(self):
        self.trigger(adcs=self.cfg["ro_chs"], adc_trig_offset=0)
        self.wait_all()
        self.sync_all(self.us2cycles(READ_GAP_US))


class RecordTap:
    """Forwards to soc and keeps every decimated record (acquire_decimated only returns the sum)."""

    def __init__(self, soc):
        self._soc = soc
        self.records = []

    def __getattr__(self, name):
        return getattr(self._soc, name)

    def get_decimated(self, *args, **kwargs):
        d = np.asarray(obtain(self._soc.get_decimated(*args, **kwargs)))
        self.records.append(d[:, 0] + 1j * d[:, 1])
        return d


class OutputNoise(ExperimentClass):
    """Phase and amplitude noise of one output from decimated records and series of short reads.

    docs/experiments/output_noise.md."""

    def acquire(self, progress=False):
        cfg = self.cfg
        freqs = [float(f) for f in cfg["out_freqs"]]
        level = [f == 0 for f in freqs]
        if any(level) and not all(level):
            raise ValueError("out_freqs: measure a held level (0) and tones in separate runs")
        gains = [int(g) for g in cfg["out_gains"]]
        for g in [cfg["out_gain"], *gains]:
            check_gain("out_gain / out_gains", g)
        if cfg["records"] < 2 or cfg["read_blocks"] == 1:
            raise ValueError("records and read_blocks: the error bars need two or more of each")
        if len(cfg["ro_chs"]) > 2:
            raise ValueError("ro_chs: one or two readouts")

        plans = [self._captures(f, gains) for f in freqs]
        ro0 = self.soccfg["readouts"][cfg["ro_chs"][0]]
        common = {
            "capture_kind": np.array([p[0] for p in plans[0]]),
            "dt_us": 1.0 / ro0["f_output"],
            "read_period_us": np.nan,
            "read_window_us": np.nan,
            "fs_adc_mhz": ro0["f_dds"],
            "fs_dac_mhz": self.soccfg["gens"][cfg["out_ch"]]["fs"],
            "cable_delay_us": cfg["cable_delay_us"],
            "gate_time_us": cfg["gate_time_us"],
            "alpha_mhz": cfg["alpha_mhz"],
        }
        if level[0] or not cfg["read_blocks"]:
            common["reads"] = np.zeros(0)
        self.save_config()  # a run that is killed is still a complete record
        rows, t0 = [], time.monotonic()
        try:
            for f, plan in zip(freqs, plans, strict=True):
                row, info = self._one_frequency(f, plan, common["dt_us"])
                common |= info | {"acquire_s": time.monotonic() - t0}
                rows.append(row)
                self._append(row, common)
        except KeyboardInterrupt:
            if not rows:
                raise
            print(f"stopped by hand: {len(rows)} of {len(freqs)} output frequencies are complete")
        finally:
            self.soc.reset_gens()  # the tone is periodic: only this stops it
        data = common | {k: np.array([r[k] for r in rows]) for k in rows[0]}
        n = np.prod(data["records"].shape[:3])
        print(f"acquired in {data['acquire_s']:.0f} s, {n} decimated records")
        self.data = {"config": cfg, "data": data}
        return self.data

    def _one_frequency(self, f_out, plan, dt_us):
        """Datasets of one output frequency (one entry each) and the timing of its reads."""
        n, records, realized, info = int(self.cfg["records"]), [], [], {}
        for kind, out, ro, gain in plan:
            z, prog = self._decimated(out, ro, gain, n)
            records.append(z.astype(np.complex64))
            realized.append((prog.out_mhz, prog.ro_mhz, gain))
            if kind == "near":
                self._report_level(prog.out_mhz, z)
            if kind == "off_near" and (text := pn.scale_warning(pn.noise_dbfs(z, dt_us))):
                print("  " + text)
        out, ro, gain = np.array(realized, dtype=float).T
        row = {"capture_out_mhz": out, "capture_ro_mhz": ro, "capture_gain": gain}
        row |= {"out_mhz": out[0] if f_out else 0.0, "records": np.array(records)}
        if not f_out:
            tone = plan[0][1] + SIDE_MHZ
            z, prog = self._decimated(tone, plan[0][2], plan[0][3], min(n, SIDE_RECORDS))
            row["side_records"] = z.astype(np.complex64)
            row["side_offset_mhz"] = prog.out_mhz - prog.ro_mhz
        elif self.cfg["read_blocks"]:
            z, info = self._read_series(f_out, int(self.cfg["read_blocks"]))
            row["reads"] = z.astype(np.complex64)
        return row, info

    def _append(self, row, common):
        """Add one output frequency to the h5 file and close it again."""
        with self.datafile() as f:
            for k, v in common.items():
                f.add(k, v)
            for k, v in row.items():
                v = np.asarray(v)
                if k not in f:
                    f.create_dataset(k, data=v[None], maxshape=(None, *v.shape))
                else:
                    f[k].resize(len(f[k]) + 1, axis=0)
                    f[k][-1] = v

    def _captures(self, f_out, gains):
        """[(kind, output MHz, readout MHz, gain), ...] of one output frequency."""
        cfg = self.cfg
        gain, step = cfg["out_gain"], cfg["far_detuning"]
        if f_out == 0:
            ro = cfg["level_ro_freq"]
            return [("near", ro, ro, gain), ("held", 0.0, ro, gain), ("off_near", ro, ro, 0)]
        far = f_out + step
        if far <= 0:
            raise ValueError(f"far_detuning {step} MHz puts the readout of {f_out} MHz below 0")
        return [
            ("near", f_out, f_out, gain),
            ("far", f_out, far, gain),
            ("off_near", f_out, f_out, 0),
            ("off_far", f_out, far, 0),
            *((f"gain {g}", f_out, far, g) for g in gains),
        ]

    def _program(self, out, ro, gain, reps, samples):
        keys = ("out_ch", "out_nqz", "ro_chs")
        cfg = {k: self.cfg[k] for k in keys}
        cfg |= {"out_freq": out, "ro_freq": ro, "out_gain": int(gain)}
        prog = BenchToneProgram(self.soccfg, cfg | {"reps": reps, "read_samples": samples})
        check_program(prog)
        return prog

    def _decimated(self, out, ro, gain, n_records):
        """Single decimated records, complex (records, readouts, samples)."""
        prog = self._program(out, ro, gain, 1, RECORD_SAMPLES)
        tap = RecordTap(self.soc)
        prog.soft_avgs = n_records
        prog.acquire_decimated(tap, progress=False)
        z = np.array(tap.records).reshape(n_records, len(self.cfg["ro_chs"]), -1)
        offsets = [self.soccfg["readouts"][ch]["iq_offset"] for ch in self.cfg["ro_chs"]]
        return z - np.array(offsets)[None, :, None] * (1 + 1j), prog

    def _read_series(self, f_out, n_blocks):
        """Series of short accumulated reads of the tone, complex (blocks, readouts, reads)."""
        cfg = self.cfg
        ro0 = self.soccfg["readouts"][cfg["ro_chs"][0]]
        window_us = cfg["read_period_us"] - READ_GAP_US
        if not 0.05 <= window_us <= 65535 / ro0["f_output"]:
            raise ValueError(
                f"read_period_us {cfg['read_period_us']} leaves a window of {window_us:.3f} us; "
                f"it has to be 0.05 .. {65535 / ro0['f_output']:.0f} us"
            )
        samples = int(round(window_us * ro0["f_output"]))
        n = min(READS_PER_BLOCK, *(self.soccfg["readouts"][c]["avg_maxlen"] for c in cfg["ro_chs"]))
        prog = self._program(f_out, f_out, cfg["out_gain"], n, samples)
        blocks = []
        for _ in range(n_blocks):
            prog.acquire(self.soc, progress=False)
            raw = [r.reshape(-1, 2) for r in prog.get_raw()]
            blocks.append([(r[:, 0] + 1j * r[:, 1]) / samples for r in raw])
        info = {
            "read_period_us": prog.scheduled_rep_period_us(),
            "read_window_us": samples / ro0["f_output"],
        }
        return np.array(blocks), info

    @staticmethod
    def _report_level(f_mhz, z):
        level = 2 * pn.db(np.abs(z.mean(-1)).mean(0) / pn.ADC_FULL_SCALE)
        text = ", ".join(f"{x:.1f}" for x in level)
        print(f"{f_mhz:.1f} MHz: ADC level {text} dBFS")
        if np.max(level) > -1:
            print("  WARNING: ADC close to or above full scale: add attenuation and start again")
        elif np.min(level) < -20:
            print("  WARNING: weak tone, the ADC noise will dominate: remove attenuation")

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        self.results = pn.analyze(d)
        required = pn.required_level(1e-6, d["gate_time_us"])
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), num=figNum, clear=True)
        for r in self.results:
            if text := pn.scale_warning(r["adc_floor_dbfs"]):
                print(text)
        if d["out_mhz"][0] == 0:
            self._show_level(d, axes)
        else:
            self._show_tones(d, axes, required)
        fig.suptitle(self.titlename)
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=False)
            plt.pause(0.1)
        else:
            plt.close(fig)

    def _show_tones(self, d, axes, required):
        n = len(self.results)
        table = {k: [] for k in ("pm", "ssb", "am")}
        for i, r in enumerate(self.results):
            f = d["out_mhz"][i]
            qubit = f > pn.BASEBAND_MHZ  # else the error of a gate means nothing
            if _print_loop(f, r):
                (_print_gate if qubit else _print_height)(r, d, required)
            for k in table:
                table[k].append(r[k])
            seen = pn.detected(r["pm"]) & r["two_channels"]
            _plot_spec(axes[0], r["pm"], seen, f"C{i}", f"{f:.0f} MHz")
            axes[1].semilogx(pn.GRID, pn.db(r["bound"]), color=f"C{i}", label=f"{f:.0f} MHz")
            values = dict(r["error"]) | {"most": r["most"]["r"]}
            values |= {f"most_{k}": r["most"][k] for k in ("noise", "lines", "additive", "open")}
            values |= {f"additive_{k}": v for k, v in r["error_additive"].items()}
            for key, value in values.items():
                store = d.setdefault(f"gate_error_{key}", np.full(n, np.nan))
                store[i] = value if qubit else np.nan
            d.setdefault("gate_error_ok", np.zeros(n))[i] = qubit and _measured(r)
        self._show_carriers(d)
        for ax, title in zip(
            axes,
            ("measured in the loop (triangles: 95 % limit)", "95 % bound with the shared clock"),
            strict=True,
        ):
            ax.axhline(required, color="gray", ls="--")
            ax.set(xlabel="Offset (Hz)", ylabel="L (dBc/Hz)", title=title)
            ax.legend()
        d["offset_hz"] = pn.GRID
        for k, specs in table.items():
            for key in ("L", "err", "source"):
                d[f"{k}_{key}"] = np.array([s[key] for s in specs])
        d["pm_bound"] = np.array([r["bound"] for r in self.results])
        for j, key in enumerate(("ms", "ms_err", "from_hz", "to_hz")):
            d[f"height_{key}"] = np.array([[part[j] for part in r["height"]] for r in self.results])
        d["level_dbfs"] = np.array([r["level_dbfs"] for r in self.results])
        for key in ("adc_floor_dbfs", "sign"):
            d[key] = np.array([r[key] for r in self.results])
        for key in ("gain", "level_dbfs", "dbc", "dbc_err", "compression_db"):
            d[f"gain_series_{key}"] = np.array([r["gain"][key] for r in self.results])
        lines = [(d["out_mhz"][i], x) for i, r in enumerate(self.results) for x in r["lines"]]
        d["line_carrier_mhz"] = np.array([f for f, _ in lines], dtype=float)
        d["line_offset_hz"] = np.array([x["f_hz"] for _, x in lines], dtype=float)
        for key in ("dbc", "error"):
            d[f"line_{key}"] = np.array([x[key] for _, x in lines], dtype=float)

    def _show_carriers(self, d):
        """Loop value against output frequency, beside timing noise scaled from the highest one."""
        top = int(np.argmax(d["out_mhz"]))
        r = self.results[top]
        args = (d["out_mhz"][top], d["out_mhz"], d["gate_time_us"], d["alpha_mhz"])
        d["gate_error_if_timing"] = pn.error_against_carrier(r["pm"], r["ssb"], *args)
        if not _measured(r):
            d["gate_error_if_timing"] = np.full(len(self.results), np.nan)
        if len(self.results) < 2 or d["out_mhz"][top] < pn.BASEBAND_MHZ:
            return
        print(
            "error seen in the loop against carrier (in brackets: scaled as f^2 from "
            f"{args[0]:.0f} MHz):"
        )
        for f, r, scaled in zip(d["out_mhz"], self.results, d["gate_error_if_timing"], strict=True):
            e = r["error"]
            value = f"{e['r']:.2g}" if _measured(r) else f"< {e['upper']:.2g} (95 %)"
            print(f"  {f:.0f} MHz  {value}  ({scaled:.2g})")

    def _show_level(self, d, axes):
        r = self.results[0]
        ro = float(d["capture_ro_mhz"][0][0])
        print(f"--- held level, seen around {ro:.1f} MHz ---")
        print("question: noise a baseband output adds to a flux pulse (gates-2q section 7 item 2);")
        target = pn.db(2 * (FLUX_TARGET * 1e-9 / PULSE_PHI0) ** 2)
        print(
            f"  its target, {FLUX_TARGET} nPhi0/rtHz for a full scale of {PULSE_PHI0} Phi0, is "
            f"{target:.0f} dBc/Hz here"
        )
        print(_axis(r["sign"]))
        if not r["tone_ok"]:
            print("no usable tone at the readout frequency: check the wiring. No result.")
            axes[0].axis("off")
            return
        if not r["sign"]:
            print(f"  WARNING: every frequency f below may really be {2 * ro:.0f} MHz - f")
        d |= {k: r[k] for k in ("sign", "level_dbfs", "adc_floor_dbfs")}
        for key, color in (("held", "C0"), ("off", "gray")):
            spec = r[key]
            seen = pn.detected(spec) & r["two_channels"]
            _plot_spec(axes[0], spec, seen, color, key)
            d[f"level_{key}_L"], d[f"level_{key}_err"] = spec["L"], spec["err"]
            print(
                f"output {'held at gain ' + str(self.cfg['out_gain']) if key == 'held' else 'off'}:"
            )
            for k in np.flatnonzero(np.isfinite(spec["L"])):
                print(f"  {pn.GRID[k] / 1e6:8.1f} MHz  {_value(spec, k, seen[k])}")
        axes[0].set(
            xlabel="Frequency (Hz)", ylabel="Noise relative to a tone of that gain (dBc/Hz)"
        )
        axes[0].legend()
        axes[1].axis("off")
        d["offset_hz"] = pn.GRID
        print(
            "Below the pass band of the baluns nothing is seen here: use an FFT analyzer or a "
            "DC-coupled amplifier for 1 Hz to about 10 MHz."
        )

    def save_data(self, data=None):
        """Raw records as complex64 (single precision holds them), everything else as usual."""
        d = dict((self.data if data is None else data)["data"])
        raw = {k: np.asarray(d.pop(k), dtype=np.complex64) for k in RAW_KEYS if k in d}
        print(f"Saving {self.fname}")
        super().save_data(d)
        with self.datafile() as f:
            for k, v in raw.items():
                if k in f and f[k].shape == v.shape:
                    continue  # written when it was measured
                if k in f:
                    del f[k]
                f.create_dataset(k, data=v)


def _plot_spec(ax, spec, seen, color, label):
    low = np.isfinite(spec["L"]) & ~seen
    ax.semilogx(pn.GRID[seen], pn.db(spec["L"][seen]), "o", ms=4, color=color, label=label)
    ax.semilogx(pn.GRID[low], pn.db(pn.upper95(spec)[low]), "v", ms=4, mfc="none", color=color)


def _measured(r):
    """The error per gate is a measured number: two channels, above twice its standard error."""
    return r["tone_ok"] and r["two_channels"] and r["error"]["r"] > 2 * r["error"]["err"]


def _value(spec, k, seen):
    if seen:
        plus = pn.db(1 + spec["err"][k] / spec["L"][k])
        return f"{pn.db(spec['L'][k]):7.1f} +- {plus:.1f} dBc/Hz"
    return f"< {pn.db(pn.upper95(spec)[k]):.1f} dBc/Hz (95 %)"


def _hz(f):
    for scale, unit in ((1e6, "MHz"), (1e3, "kHz")):
        if f >= scale:
            return f"{f / scale:.3g} {unit}"
    return f"{f:.3g} Hz"


def _axis(sign):
    """The sign of the baseband axis, as found."""
    if not sign:
        return "sign of the frequency axis not found: a tone beside the readout is on neither side"
    found = "f_ro - f, mirrored, as tProc v1 does" if sign < 0 else "f - f_ro, not mirrored"
    return f"frequency axis of the readout: a tone at f appears at {found} (found in the data)"


def _print_loop(f_mhz, r):
    """Level, checks and the noise as the loop shows it; False if there is no usable tone."""
    pm, bound = r["pm"], r["bound"]
    print(f"--- {f_mhz:.1f} MHz ---")
    level = ", ".join(f"{x:.1f}" for x in r["level_dbfs"])
    print(
        f"ADC level {level} dBFS; noise with the tone off {r['adc_floor_dbfs']:.1f} dBFS/Hz "
        f"(published for the ADC: about {pn.ADC_NOISE_DBFS:.0f}) = {r['adc_floor_dbc']:.1f} dBc/Hz"
    )
    if not r["tone_ok"]:
        print(
            "no usable tone: check the wiring, the output channel and the attenuation. No result."
        )
        return False
    print(_axis(r["sign"]))
    if not r["sign"]:
        print("the detuned capture does not show the tone where it has to be. No result.")
        return False
    if not r["two_channels"]:
        print("one readout: the ADC noise is in every number, all of them are upper limits")
    elif r["imaginary_bins"] > 1:
        print("the two readouts see different delays: make the splitter arms equal (within 5 cm)")
    seen = pn.detected(pm) & r["two_channels"]
    for k in np.flatnonzero(np.isfinite(pm["L"]))[::5]:
        limit = "" if bound[k] < 1 else " (no limit)"
        print(
            f"  {_hz(pn.GRID[k]):>9}  {_value(pm, k, seen[k]):32} {pm['source'][k]:16} "
            f"with the shared clock < {pn.db(min(bound[k], 1)):.0f}{limit}"
        )
    for x in r["lines"]:
        print(f"  line at {_hz(x['f_hz'])}: {x['dbc']:.1f} dBc {x['name']}")
    return True


def _print_gate(r, d, required):
    """What a qubit can suffer at most, what decides it, and below that what the loop shows."""
    e, a, most = r["error"], r["error_additive"], r["most"]
    delay = float(d["cable_delay_us"])
    gate, alpha = float(d["gate_time_us"]) * 1e3, abs(float(d["alpha_mhz"]))
    print("question: does the noise of this output allow a one-qubit gate of 1e-6, or of 1e-5?")
    clifford = pn.CLIFFORD_PULSES
    limit = f"at most {most['r']:.2g} (95 %, per Clifford {most['r'] * clifford:.2g})"
    limit = limit if most["r"] < 0.1 else "no limit from this loop"
    print(f"ERROR PER PI/2 PULSE of {gate:.1f} ns with |alpha| {alpha:.0f} MHz: {limit}")
    print(
        f"  made of: noise {most['noise']:.2g}, shared clock included; lines {most['lines']:.2g}; "
        f"noise with the tone off {most['additive']:.2g}, {pn.SHAPED:.0f} x for a shaped pulse; "
        f"offsets without data {most['open']:.2g}, if the last level goes on"
    )
    for target in TARGETS:
        if most["r"] < target:
            print(f"  {target:.0e}: settled, the noise costs less")
            continue
        offsets, lines, parts = pn.deciding(most, [x["error"] for x in r["lines"]], target)
        names = [f"{_hz(lo)} to {_hz(hi)}" for lo, hi in offsets]
        names += [f"the line at {_hz(r['lines'][k]['f_hz'])}" for k in lines]
        words = {"additive": "the noise with the tone off", "open": "offsets without data"}
        names += [words[k] for k in parts]
        print(f"  {target:.0e}: NOT settled, decided by {', '.join(names)}")
    print(
        f"  what the clock shared by output and ADC does cancels below {_hz(1 / (6e-6 * delay))} "
        f"in the {delay * 1e3:.3g} ns loop: a longer cable or an analyzer with its own reference tells"
    )
    if delay > LONG_LOOP_US:
        print(
            "  a loop this long serves the offsets it settles, the error comes from the short one"
        )
    else:
        print("  that delay has to be the one of cable, filter, splitter and board together, or a")
        print(f"  line near {_hz(1e6 / delay)} can be missed")
    if _measured(r):
        value = f"{e['r']:.2g} +- {e['err']:.1g} (per Clifford {e['r'] * clifford:.2g})"
    else:
        value = f"< {e['upper']:.2g} (95 %, per Clifford {e['upper'] * clifford:.2g})"
    print(f"  seen in the loop, without the lines (not the number of a qubit): {value}")
    if a["r"] > 2 * a["err"] and r["two_channels"]:
        value = f"{a['r']:.2g} +- {a['err']:.1g}"
    else:
        value = f"< {a['upper']:.2g} (95 %)"
    print(f"  noise with the tone off, for a constant tone: {value}")
    g = r["gain"]
    if len(g["gain"]) > 1:
        fixed, scaled = (
            pn.db(max(g[k], 0) + pn.Z95 * g[f"{k}_err"]) for k in ("additive", "scaled")
        )
        print(
            f"  80 to 200 MHz from the tone at gain {g['gain'][-1]:.0f}: {fixed:.1f} dBc/Hz at "
            f"most does not scale with the gain, {scaled:.1f} at most does; compression "
            f"{np.min(g['compression_db']):.2f} dB"
        )
    good = pn.settled_ranges(r["bound"], required)
    text = ", ".join(f"{_hz(lo)} to {_hz(hi)}" for lo, hi in good) or "no offset"
    print(f"  settled by the loop (bound below the {required:.0f} dBc/Hz that cost 1e-6): {text}")


def _print_height(r, d, required):
    """Tone on a baseband output: noise that multiplies the height of a flux pulse."""
    am = r["am"]
    print("question: how steady is the height of a flux pulse from this output (gates-2q section")
    print(
        f"  7 item 2: below {100 * HEIGHT_TARGET:.2g} % rms for qubits 120 MHz apart; 240 MHz apart"
    )
    print(
        "  0.005 % costs 1e-5 and 0.017 % costs 1e-4. The study counts to about 1 MHz, this step to"
    )
    print("  10 MHz, so it is on the safe side)?")
    print(
        "  Only noise that multiplies the level: noise added below about 10 MHz stops at the baluns,"
    )
    print("  so a pass here needs an FFT analyzer on a DC-coupled output beside it")
    low = [max(ms, 0) ** 0.5 if ms > 2 * err else 0.0 for ms, err, *_ in r["height"]]
    most = [np.sqrt(max(ms, 0) + pn.Z95 * err) for ms, err, *_ in r["height"]]
    for a, b, (*_, f0, f1) in zip(low, most, r["height"], strict=True):
        value = f"{100 * a:.2g} %, " if a and r["two_channels"] else ""
        print(f"  {_hz(f0)} to {_hz(f1)}: {value}at most {100 * b:.2g} % rms (95 %)")
    total = float(np.sqrt(np.sum(np.square(most))))
    if total < HEIGHT_TARGET:
        answer = "below the target at these offsets"
    elif r["two_channels"] and max(low) > HEIGHT_TARGET:
        answer = "ABOVE the target"
    else:
        answer = "not settled"
    print(f"RMS OF THE HEIGHT to 10 MHz: at most {100 * total:.2g} % together: {answer}")
    if r["height"][0][2] > 2:
        print("  slower noise: the same with read_period_us=100 (bench step noise_baseband_slow)")
    print(
        f"  amplitude noise by offset, and as flux noise for a full scale of {PULSE_PHI0} Phi0 "
        f"(limit {FLUX_TARGET} nPhi0/rtHz; {FLUX_MARKS}):"
    )
    seen = pn.detected(am) & r["two_channels"]
    gap = am["source"] == "interpolated"
    for lo, hi in pn._ranges(gap):
        print(f"  {_hz(lo)} to {_hz(hi)}: no spectrum there, only the rms above")
    for k in np.flatnonzero(np.isfinite(am["L"]) & ~gap)[::5]:
        flux = 1e9 * PULSE_PHI0 * np.sqrt(2 * (am["L"] if seen[k] else pn.upper95(am))[k])
        print(f"  {_hz(pn.GRID[k]):>9}  {_value(am, k, seen[k]):32} {flux:.2g} nPhi0/rtHz")
    use = np.isfinite(am["L"]) & ~gap & (pn.GRID > 1e6) & (pn.GRID < 110e6)
    if np.any(use):
        w = am["err"][use] ** -2.0
        mean, err = np.sum(w * am["L"][use]) / np.sum(w), np.sum(w) ** -0.5
        most = 1e9 * PULSE_PHI0 * np.sqrt(2 * max(mean + pn.Z95 * err, 0))
        value = 1e9 * PULSE_PHI0 * np.sqrt(2 * max(mean, 0))
        value = f"{value:.2g}, " if r["two_channels"] and mean > 2 * err else ""
        print(f"  MEAN DENSITY 1 to 110 MHz: {value}at most {most:.2g} nPhi0/rtHz (95 %)")
    added = r["additive"]["L"] + pn.Z95 * r["additive"]["err"]
    print(
        f"  noise with the tone off: < {pn.db(max(added, 1e-30)):.1f} dBc/Hz (95 %), "
        f"{1e9 * PULSE_PHI0 * np.sqrt(max(added, 0) / 2):.2g} nPhi0/rtHz"
    )
