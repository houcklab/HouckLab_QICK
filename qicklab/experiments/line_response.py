"""Bench loopback: what the drive chain does to a pulse (docs/experiments/line_response.md)."""

import time
from dataclasses import dataclass
from fractions import Fraction

import h5py
import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram

from qicklab.analysis import line_response as lr
from qicklab.analysis import phase_noise as pn
from qicklab.core.config import check_gain
from qicklab.core.experiment import ExperimentClass
from qicklab.core.limits import check_program
from qicklab.experiments.output_noise import READS_PER_BLOCK, RECORD_SAMPLES, RecordTap

EDGE_CYCLES = 4  # raised-cosine edge of the long pulse, 9.3 ns: within the readout band
FLAT_CYCLES = 56  # 130 ns at full height, so a 50 ns tail builds up to 93 %
BEFORE_US = 0.045  # ADC on before the pulse: the decimation filter rings for 24 ns on both sides
AFTER_US = 0.06  # ADC on after a gate pulse
REST_US = 0.23  # between two gate pulses, so that tails of the last one are gone
LEAD_PERIODS = 16  # sample periods common to tProc and readout before each repetition (0.26 us)
QUIET_US = 0.5  # after the arrival of the long pulse: it and its tail are over
MIN_CONTRAST = 8.0  # peak over median magnitude of the first capture that counts as a pulse


@dataclass(frozen=True)
class PulseTrain:
    """Pulses of one envelope, each with an ADC window. Times in tProc cycles.

    All windows start a whole number of `period` cycles apart, the time after which tProc and readout
    samples line up again, so every window sees the same sampling phase.
    """

    envelope: np.ndarray  # -1 .. 1
    shots: tuple  # (delay of the pulse, phase in deg, gain) of each window
    samples: int  # ADC window
    slot: int  # start to start
    pulse_t: int  # pulse start in the slot, delay not counted
    trig_t: int  # trigger in the slot
    window: int  # length of the ADC window
    period: int


class LinePulseProgram(AveragerProgram):
    """Plays a PulseTrain on one output, carrier and readout at one common frequency."""

    def initialize(self):
        cfg, train = self.cfg, self.cfg["pulse_train"]
        gen, ro = cfg["out_ch"], cfg["ro_chs"][0]
        self.declare_gen(ch=gen, nqz=cfg["out_nqz"])
        self.declare_readout(ch=ro, length=train.samples, freq=cfg["out_freq"], gen_ch=gen)
        self.add_envelope(gen, "line", idata=train.envelope * self.soccfg["gens"][gen]["maxv"])
        self.freq_reg = self.freq2reg(cfg["out_freq"], gen_ch=gen, ro_ch=ro)
        self.freq_mhz = self.soccfg.adcfreq(cfg["out_freq"], gen_ch=gen, ro_ch=ro)
        self.synci(200)

    def body(self):
        train, gen, ro = self.cfg["pulse_train"], self.cfg["out_ch"], self.cfg["ro_chs"][0]
        for delay, phase, gain in train.shots:
            self.set_pulse_registers(
                ch=gen,
                style="arb",
                waveform="line",
                freq=self.freq_reg,
                phase=self.deg2reg(phase, gen_ch=gen),
                gain=int(gain),
            )
            self.trigger(adcs=[ro], adc_trig_offset=train.trig_t)
            self.pulse(ch=gen, t=train.pulse_t + delay)
            self.synci(train.slot)
            self.reset_timestamps()
        periods = -(-max(0, train.trig_t + train.window - train.slot) // train.period)
        self.waiti(0, periods * train.period)  # last window over
        self.synci((periods + LEAD_PERIODS) * train.period)


def _read_file(path):
    with h5py.File(path, "r") as f:
        return {k: f[k][()] for k in f}


class LineResponse(ExperimentClass):
    """Tail and level dependence of a drive chain between one output and one readout.

    docs/experiments/line_response.md."""

    def acquire(self, progress=False):
        cfg = self.cfg
        gains = sorted(int(g) for g in cfg["out_gains"])
        for g in [cfg["out_gain"], *gains]:
            check_gain("out_gain / out_gains", g)
        if len(gains) < 4 or gains[0] < 1:
            raise ValueError("out_gains: four or more gains above 0")
        if len(cfg["ro_chs"]) != 1:
            raise ValueError("ro_chs: one readout")
        if cfg["records"] < 8 or cfg["read_blocks"] < 4:
            raise ValueError("records >= 8 and read_blocks >= 4: the error bars need them")
        ref = None if cfg["reference"] is None else _read_file(cfg["reference"])

        gen, ro = self.soccfg["gens"][cfg["out_ch"]], self.soccfg["readouts"][cfg["ro_chs"][0]]
        gate_cycles = max(3, round(cfg["gate_time_us"] * gen["f_fabric"]))
        gate_us = gate_cycles / gen["f_fabric"]
        realized = {"gen_ch": cfg["out_ch"], "ro_ch": cfg["ro_chs"][0]}
        same = {k: cfg[k] for k in ("out_ch", "out_nqz", "out_gain")}
        same |= {"dt_us": 1 / ro["f_output"], "gate_ns": 1e3 * gate_us}
        same["out_mhz"] = self.soccfg.adcfreq(cfg["out_freq"], **realized)
        if ref is not None:
            lr.check_reference(same, ref)  # before anything is measured
        f_time = self.soccfg["tprocs"][0]["f_time"]
        ratio = Fraction(f_time / ro["f_output"]).limit_denominator(64)
        self.period = ratio.numerator  # also the number of delays that interleave the samples
        per_cycle = gen["samps_per_clk"]
        t0 = time.monotonic()

        long_pulse = lr.flat_top(EDGE_CYCLES * per_cycle, FLAT_CYCLES * per_cycle)
        first = self._train(long_pulse, [(0, 0.0, cfg["out_gain"])], RECORD_SAMPLES, 0, 0.0)
        z, _ = self._decimated(first, 1)
        latency = self._find(z[0, 0], ro) - 0.5 * EDGE_CYCLES / gen["f_fabric"]

        n = -(-int(cfg["records"]) // 4)
        records, phases = [], []
        for block in range(4):  # quarter turns: whatever does not follow the drive averages out
            shots = [
                (k, 90.0 * ((k + block) % 4), int(cfg["out_gain"])) for k in range(self.period)
            ]
            train = self._train(long_pulse, shots, RECORD_SAMPLES // self.period, 0.1, latency)
            z, _ = self._decimated(train, n)
            records.append(z)
            phases.append([s[1] for s in shots])
        seconds = time.monotonic() - t0

        gate_pulse = lr.raised_cosine(gate_cycles * per_cycle)
        samples = int(np.ceil((BEFORE_US + gate_us + AFTER_US) * ro["f_output"]))
        shots = [(0, phase, g) for g in gains for phase in (0.0, 180.0)]
        level = self._train(gate_pulse, shots, samples, REST_US, latency)
        reads = self._accumulated(level, int(cfg["read_blocks"]))

        data = same | {
            "records": np.array(records, dtype=np.complex64),
            "phase_deg": np.array(phases),
            "tproc_cycle_us": 1 / f_time,
            "latency_us": latency,
            "long_envelope": long_pulse,
            "gate_envelope": gate_pulse,
            "envelope_dt_us": 1 / gen["fs"],
            "level_reads": reads,
            "level_gain": np.array(gains),
            "level_window_us": samples / ro["f_output"],
            "acquire_s": time.monotonic() - t0,
        }
        print(
            f"{4 * n} runs of the long pulse in {seconds:.0f} s, all in {data['acquire_s']:.0f} s"
        )
        self.reference = ref
        self.data = {"config": cfg, "data": data}
        return self.data

    def _train(self, envelope, shots, samples, rest_us, latency_us):
        """PulseTrain with the pulse BEFORE_US after the start of its window."""
        cycle = self.soccfg.us2cycles
        ro = self.soccfg["readouts"][self.cfg["ro_chs"][0]]
        lead = cycle(abs(latency_us - BEFORE_US)) if latency_us else 0
        window = int(np.ceil(samples / ro["f_output"] * self.soccfg["tprocs"][0]["f_time"]))
        slot = window + cycle(rest_us) + max(s[0] for s in shots)
        return PulseTrain(
            envelope=envelope,
            shots=tuple(shots),
            samples=samples,
            slot=-(-slot // self.period) * self.period,
            pulse_t=lead if latency_us < BEFORE_US else 0,
            trig_t=0 if latency_us < BEFORE_US else lead,
            window=window,
            period=self.period,
        )

    def _program(self, train, reps):
        cfg = {k: self.cfg[k] for k in ("out_ch", "out_nqz", "ro_chs", "out_freq")}
        prog = LinePulseProgram(self.soccfg, cfg | {"pulse_train": train, "reps": reps})
        check_program(prog)
        return prog

    def _decimated(self, train, runs):
        """Records of every run by itself, complex (runs, windows, samples)."""
        prog = self._program(train, 1)
        prog.soft_avgs = runs
        tap = RecordTap(self.soc)
        prog.acquire_decimated(tap, progress=False)
        offset = self.soccfg["readouts"][self.cfg["ro_chs"][0]]["iq_offset"]
        z = np.array(tap.records) - offset * (1 + 1j)
        return z.reshape(runs, len(train.shots), train.samples), prog

    def _accumulated(self, train, blocks):
        """Mean response of each window in every block, complex (blocks, gains, 2 phases)."""
        n = len(train.shots)
        reps = READS_PER_BLOCK // n
        prog = self._program(train, reps)
        out = []
        for _ in range(blocks):
            prog.acquire(self.soc, progress=False)
            raw = prog.get_raw()[0].reshape(reps, n, 2).mean(0) / train.samples
            out.append((raw[:, 0] + 1j * raw[:, 1]).reshape(-1, 2))
        return np.array(out)

    @staticmethod
    def _find(z, ro):
        """Arrival of the middle of the rising edge after the trigger, us; checks the level."""
        size = np.abs(z)
        peak = np.max(size)
        level = float(lr.amp_db(peak / lr.ADC_FULL_SCALE))
        if peak < MIN_CONTRAST * np.median(size):
            print("no pulse in the first capture: check the wiring and the output channel")
            return 0.0
        at = int(np.argmax(size > 0.5 * peak)) / ro["f_output"]
        print(f"pulse arrives {at:.3f} us after the trigger; ADC level {level:.1f} dBFS")
        if level > -3:
            print("  WARNING: above -3 dBFS the ADC may clip: add attenuation and start again")
        elif level < -25:
            print("  WARNING: weak signal: remove attenuation")
        quiet = z[int((at + QUIET_US) * ro["f_output"]) :]  # the output is silent here
        if len(quiet) >= 256:
            noise = pn.noise_dbfs(quiet, 1 / ro["f_output"])
            print(f"noise {noise:.1f} dBFS/Hz (published: about {pn.ADC_NOISE_DBFS:.0f})")
            if text := pn.scale_warning(noise):
                print("  " + text)
        return at

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        r = self.results = lr.analyze(d, self.reference)
        for text in r["remarks"]:
            print(f"NOTE: {text}")
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), num=figNum, clear=True)
        if r["ok"]:
            self._show_tail(d, r, axes[0])
            self._show_level(d, r, axes[1:])
            _print_verdict(r)
        else:
            print("no usable pulse: check the wiring, the output channel and the attenuation.")
            print("No result.")
        d["ok"] = r["ok"]
        fig.suptitle(self.titlename)
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=False)
            plt.pause(0.1)
        else:
            plt.close(fig)

    def _show_tail(self, d, r, ax):
        trace = r["trace"]
        t = trace["t_ns"] - trace["edges_ns"][1]
        ax.plot(t, lr.amp_db(trace["mean"]), color="0.7", label="as recorded, filter included")
        gate = r["gate_ns"]
        names = {
            "loop": "whole loop, converters and baluns included",
            "chain": "chain against the reference",
            "reference": "reference loop by itself",
        }
        for i, (key, name) in enumerate(names.items()):
            res = r[key]
            if res is None:
                continue
            print(f"--- {name} ---")
            _print_parts(res, gate)
            if key != "reference":
                ax.plot(res["after_ns"], lr.amp_db(res["remainder"]), color=f"C{i}", label=name)
            for part_key in ("lag_ns", "lag_err", "eps", "eps_err", "r", "r_err"):
                d[f"{key}_part_{part_key}"] = np.array([p[part_key] for p in res["parts"]])
            d[f"{key}_part_kind"] = np.array([p["kind"] for p in res["parts"]], dtype="U4")
            for part_key in ("after_ns", "remainder", "remainder_err", "settled_db", "slope_db"):
                d[f"{key}_{part_key}"] = res[part_key]
            d[f"{key}_r_total"], d[f"{key}_r_most"] = res["r"], res["r_most"]
            for part_key in ("kind", "lag_ns", "limit"):
                values = [p[part_key] for p in res["places"]]
                d[f"{key}_limit_{part_key}"] = np.array(values)
            if key != "reference":
                good, _ = lr.verdict(res["r_most"], r["level"], any(map(lr.too_long, res["parts"])))
                d[f"{key}_good"] = np.nan if good is None else good
        ax.axhline(-55, color="gray", ls="--")
        ax.axvspan(*lr.SETTLED, color="0.93", zorder=0)
        ax.set(xlim=(-10, 200), ylim=(-110, 5))
        ax.set(xlabel="Time after the falling edge (ns)", ylabel="Response (dB of the pulse)")
        ax.legend(fontsize=7)

    def save_data(self, data=None):
        """The raw records once, as complex64; everything else as usual."""
        d = dict((self.data if data is None else data)["data"])
        raw = d.pop("records")
        print(f"Saving {self.fname}")
        super().save_data(d)
        with self.datafile() as f:
            if "records" not in f:
                f.create_dataset("records", data=raw)

    @staticmethod
    def _show_level(d, r, axes):
        v = r["level"]
        who = "output" if v["separated"] else "output and ADC together"
        print(f"--- size and phase against gain, {d['gate_ns']:.1f} ns pulse, {who} ---")
        for k, g in enumerate(v["gain"]):
            print(
                f"  gain {g:6.0f}  ADC {v['adc_dbfs'][k]:6.1f} dBFS  compression "
                f"{v['compression_db'][k]:+.4f} +- {v['compression_err'][k]:.4f} dB  phase "
                f"{v['phase_deg'][k]:+.3f} +- {v['phase_err'][k]:.3f} deg"
            )
        if v["separated"]:
            print(
                f"  ADC alone: {v['adc_compression_db']:+.4f} +- {v['adc_compression_err']:.4f} dB "
                "at the highest ADC level"
            )
        else:
            print(
                "  output and ADC are not told apart: take the reference file with 6 dB or more "
                "difference in ADC level"
            )
        if v["chi2"] > 3:
            print(f"  the cubic model does not fit (chi-square {v['chi2']:.1f}); errors enlarged")
        for name, (most_db, most_deg) in lr.LEVEL_LIMITS.items():
            top = v["usable_gain"][name]
            text = f"good up to gain {top:.0f}" if top else "no gain is good enough"
            print(f"  {name}, limits {most_db} dB and {most_deg} deg: {text}")
            axes[0].axhline(most_db, color="gray", ls="--")
            axes[1].axhline(most_deg, color="gray", ls="--")
        for ax, key, err in (
            (axes[0], "compression_db", "compression_err"),
            (axes[1], "phase_deg", "phase_err"),
        ):
            ax.errorbar(v["gain"], v[key], yerr=v[err], fmt="o-", ms=4)
            ax.set_xlabel("Gain (DAC units)")
        axes[0].set(ylabel=f"Compression (dB), {who}")
        axes[1].set(ylabel=f"Phase shift (deg), {who}")
        for key, value in v.items():
            if key != "usable_gain":
                d[f"level_out_{key}"] = value
        d["level_usable_gain"] = np.array(list(v["usable_gain"].values()))


def _print_parts(res, gate):
    words = {"tail": "tail, time constant", "echo": "echo, delay", "leak": "leak past the chain,"}
    for p in res["parts"]:
        size = f"{p['db']:.1f} +- {p['db_err']:.1f} dB, {np.rad2deg(np.angle(p['eps'])):+.0f} deg"
        cost = f"error {p['r']:.2g} +- {p['r_err']:.1g}"
        if p["kind"] == "leak":
            cost = "never reaches a qubit"
        elif lr.too_long(p):
            cost = "LONGER than this step can resolve, size and time constant are wrong"
        print(f"  {words[p['kind']]} {p['lag_ns']:.2f} +- {p['lag_err']:.2f} ns: {size}: {cost}")
    if not res["parts"]:
        print("  no tail or echo found")
    if not res["complete"]:
        print("  WARNING: something is left that these parts do not describe; counted as not seen")
    lo, hi = lr.SETTLED
    print(f"  {lo:.0f} to {hi:.0f} ns after the pulse: below {res['settled_db']:.1f} dB (95 %)")
    print(f"  slope left: {res['slope_db']:+.2f} dB over 100 MHz (the derivative term takes it)")
    print(
        f"  error per {gate:.1f} ns pi/2 pulse after tuning: {res['r']:.2g} +- {res['r_err']:.1g}; "
        f"a part that was not seen adds < {res['r_unseen']:.1g}; together < {res['r_most']:.2g}"
    )


def _print_verdict(r):
    """Good enough for a gate of this length? In the terms of the one-qubit study."""
    gate = r["gate_ns"]
    limits = ", ".join(
        f"{lag} ns {kind} {lr.allowed_db(kind, lag, gate, 1e-6):.0f} dB"
        for kind, lag in (("tail", 10), ("echo", 20))
    )
    level = r["level"]
    print(f"--- {gate:.1f} ns gate at gain {level['play_gain']:.0f} (1e-6 allows: {limits}) ---")
    for key, name in (("chain", "chain"), ("loop", "whole loop")):
        if r[key] is None:
            continue
        most, slow = r[key]["r_most"], any(map(lr.too_long, r[key]["parts"]))
        print(
            f"  {name}: {lr.verdict(most, level, slow)[1]}"
            + ("" if slow else f" (tails and echoes below {most:.1g} per pulse)")
        )
    print(
        f"  covers tails and echoes up to {lr.LATEST_ECHO_NS:.0f} ns, size and phase at this gain; not "
        "later echoes, tails of microseconds, heating in long sequences, or the line inside the refrigerator"
    )
    source = r["chain"] or r["loop"]
    tails, echoes = lr.predistortion(source["parts"])
    if tails:
        text = ", ".join(f"({t:.2f}, {a.real:+.5f}{a.imag:+.5f}j)" for t, a in tails)
        print(f"  predistortion as find_tail gives it, (ns, area) on I + iQ: [{text}]")
    if echoes:
        text = ", ".join(f"({t:.2f}, {a.real:+.5f}{a.imag:+.5f}j)" for t, a in echoes)
        print(f"  echoes need a delayed copy in the envelope, (ns, size): [{text}]")
