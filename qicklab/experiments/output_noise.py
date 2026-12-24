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
        n_reads = 0 if level[0] else int(cfg["read_blocks"])
        records, reads, info = [], [], {}
        rows = {"out": [], "ro": [], "gain": []}
        t0 = time.monotonic()
        try:
            for f, plan in zip(freqs, plans, strict=True):
                got, realized = [], []
                for kind, out, ro, gain in plan:
                    z, prog = self._decimated(out, ro, gain, int(cfg["records"]))
                    got.append(z)
                    realized.append((prog.out_mhz, prog.ro_mhz, gain))
                    if kind == "near":
                        self._report_level(prog.out_mhz, z)
                records.append(got)
                for k, column in zip(rows, zip(*realized, strict=True), strict=True):
                    rows[k].append(column)
                if n_reads:
                    z, info = self._read_series(f, n_reads)
                    reads.append(z)
        finally:
            self.soc.reset_gens()  # the tone is periodic: only this stops it
        seconds = time.monotonic() - t0

        ro0 = self.soccfg["readouts"][cfg["ro_chs"][0]]
        data = {
            "out_mhz": np.array([r[0] for r in rows["out"]]) * (0 if level[0] else 1),
            "capture_kind": np.array([p[0] for p in plans[0]]),
            "capture_out_mhz": np.array(rows["out"]),
            "capture_ro_mhz": np.array(rows["ro"]),
            "capture_gain": np.array(rows["gain"]),
            "records": np.array(records, dtype=np.complex64),
            "reads": np.array(reads, dtype=np.complex64),
            "dt_us": 1.0 / ro0["f_output"],
            "read_period_us": info.get("period_us", np.nan),
            "read_window_us": info.get("window_us", np.nan),
            "fs_adc_mhz": ro0["f_dds"],
            "fs_dac_mhz": self.soccfg["gens"][cfg["out_ch"]]["fs"],
            "cable_delay_us": cfg["cable_delay_us"],
            "gate_time_us": cfg["gate_time_us"],
            "alpha_mhz": cfg["alpha_mhz"],
            "acquire_s": seconds,
        }
        print(
            f"acquired in {seconds:.0f} s, {np.prod(data['records'].shape[:3])} decimated records"
        )
        self.data = {"config": cfg, "data": data}
        return self.data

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
            "period_us": prog.scheduled_rep_period_us(),
            "window_us": samples / ro0["f_output"],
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
            _print_carrier(f, r, d, required)
            for k in table:
                table[k].append(r[k])
            seen = pn.detected(r["pm"]) & r["two_channels"]
            _plot_spec(axes[0], r["pm"], seen, f"C{i}", f"{f:.0f} MHz")
            axes[1].semilogx(pn.GRID, pn.db(r["bound"]), color=f"C{i}", label=f"{f:.0f} MHz")
            e = r["error"]
            for key in e:
                d.setdefault(f"gate_error_{key}", np.full(n, np.nan))[i] = e[key]
            d.setdefault("gate_error_ok", np.zeros(n))[i] = _measured(r)
            for key, value in r["error_additive"].items():
                d.setdefault(f"gate_error_additive_{key}", np.full(n, np.nan))[i] = value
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
        d["level_dbfs"] = np.array([r["level_dbfs"] for r in self.results])
        d["adc_floor_dbfs"] = np.array([r["adc_floor_dbfs"] for r in self.results])
        for key in ("gain", "level_dbfs", "dbc", "dbc_err", "compression_db"):
            d[f"gain_series_{key}"] = np.array([r["gain"][key] for r in self.results])
        lines = [(d["out_mhz"][i], x) for i, r in enumerate(self.results) for x in r["lines"]]
        d["line_carrier_mhz"] = np.array([f for f, _ in lines], dtype=float)
        d["line_offset_hz"] = np.array([x["f_hz"] for _, x in lines], dtype=float)
        d["line_dbc"] = np.array([x["dbc"] for _, x in lines], dtype=float)

    def _show_carriers(self, d):
        """Error against output frequency, next to what timing noise would give from the highest one."""
        top = int(np.argmax(d["out_mhz"]))
        r = self.results[top]
        args = (d["out_mhz"][top], d["out_mhz"], d["gate_time_us"], d["alpha_mhz"])
        d["gate_error_if_timing"] = pn.error_against_carrier(r["pm"], r["ssb"], *args)
        if not _measured(r):
            d["gate_error_if_timing"] = np.full(len(self.results), np.nan)
        if len(self.results) < 2:
            return
        print(f"error against carrier (in brackets: scaled as f^2 from {args[0]:.0f} MHz):")
        for f, r, scaled in zip(d["out_mhz"], self.results, d["gate_error_if_timing"], strict=True):
            e = r["error"]
            value = f"{e['r']:.2g}" if _measured(r) else f"< {e['upper']:.2g} (95 %)"
            print(f"  {f:.0f} MHz  {value}  ({scaled:.2g})")

    def _show_level(self, d, axes):
        r = self.results[0]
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
        raw = {k: np.asarray(d.pop(k), dtype=np.complex64) for k in ("records", "reads")}
        print(f"Saving {self.fname}")
        super().save_data(d)
        with self.datafile() as f:
            for k, v in raw.items():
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


def _print_carrier(f_mhz, r, d, required):
    """The result in words: what the loopback measured, what it bounds, what it cannot settle."""
    pm, bound = r["pm"], r["bound"]
    delay = float(d["cable_delay_us"])
    print(f"--- {f_mhz:.1f} MHz ---")
    level = ", ".join(f"{x:.1f}" for x in r["level_dbfs"])
    print(
        f"ADC level {level} dBFS; ADC noise {r['adc_floor_dbfs']:.1f} dBFS/Hz = "
        f"{r['adc_floor_dbc']:.1f} dBc/Hz of the tone"
    )
    if not r["tone_ok"]:
        print(
            "no usable tone: check the wiring, the output channel and the attenuation. No result."
        )
        return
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
    e, a = r["error"], r["error_additive"]
    gate, alpha = float(d["gate_time_us"]) * 1e3, abs(float(d["alpha_mhz"]))
    head = (
        f"error per pi/2 pulse of {gate:.1f} ns with |alpha| {alpha:.0f} MHz, from the loop noise:"
    )
    if _measured(r):
        print(
            f"{head} {e['r']:.2g} +- {e['err']:.1g} "
            f"(per Clifford {e['r'] * pn.CLIFFORD_PULSES:.2g})"
        )
    else:
        print(
            f"{head} < {e['upper']:.2g} (95 %, per Clifford {e['upper'] * pn.CLIFFORD_PULSES:.2g})"
        )
    print(f"  offsets without data would add {e['r_open']:.1g} if the last level went on")
    if a["r"] > 2 * a["err"] and r["two_channels"]:
        print(f"  noise present with the tone off costs {a['r']:.2g} +- {a['err']:.1g} by itself")
    else:
        print(f"  noise present with the tone off costs < {a['upper']:.2g} (95 %)")
    g = r["gain"]
    if len(g["gain"]) > 1:
        print(
            f"  80 to 200 MHz from the tone at gain {g['gain'][-1]:.0f}: "
            f"{pn.db(max(g['additive'] + pn.Z95 * g['additive_err'], 1e-30)):.1f} dBc/Hz at most does "
            f"not scale with the gain, {pn.db(max(g['scaled'] + pn.Z95 * g['scaled_err'], 1e-30)):.1f} "
            f"at most does; compression {np.min(g['compression_db']):.2f} dB"
        )
    good = pn.settled_ranges(bound, required)
    text = ", ".join(f"{_hz(lo)} to {_hz(hi)}" for lo, hi in good) or "no offset"
    print(f"  settled by the loop (bound below the {required:.0f} dBc/Hz that cost 1e-6): {text}")
    print(
        f"  every other offset needs an analyzer with its own reference: the clock noise shared by "
        f"output and ADC cancels below {_hz(1 / (6 * delay * 1e-6))} for the {delay * 1e3:.3g} ns "
        "loop"
    )
