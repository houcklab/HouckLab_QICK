"""Recovery of the parity switching rate after a quasiparticle pulse on the resonator line.

One shot holds three arms: the pulse, a far-detuned pulse of the same power, and the pulse at
amplitude zero. Each arm is a few reads, the pulse with a marker pin at its start, a train of reads
at a fixed period, and a long wait. The arms differ in nothing but the tone, so read errors, flips
caused by the reads and the steady switching rate cancel between them.
docs/experiments/parity_recovery.md
"""

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram

from qicklab.analysis.parity_recovery import ARMS, analyze_parity_recovery
from qicklab.core.acquisition import acquire_with_retry, raw_shot_buffers
from qicklab.core.config import GAIN_MAX, check_gain
from qicklab.core.experiment import ExperimentClass, h5_array, write_h5_provenance
from qicklab.core.limits import check_program, program_word_limit
from qicklab.core.readout import cover_readout_window

_LOG = "[ParityRecovery]"
PIN_WIDTH_US = 0.2
MAX_PULSE_CYCLES = 2**16 - 1  # 16-bit length register of the generator


def _number(r, name):
    """Switches with their 95 % interval, or the limit when none are seen."""
    lo, hi = (max(r[f"{name}_{end}"], 0.0) for end in ("lo", "hi"))
    if not r[f"{name}_seen"]:
        return f"at most {hi:.2g} (95 %)"
    if not np.isfinite(hi):
        return f"more than {lo:.2g} (95 %)"
    return f"{r[f'{name}_switches']:.2g} [{lo:.2g}, {hi:.2g}]"


class ParityRecoveryProgram(AveragerProgram):
    """[n_pre reads, pulse + marker pin, n_reads reads, wait] for each arm of ARMS, unrolled."""

    def initialize(self):
        cfg = self.cfg
        cfg["reps"], cfg["rounds"] = cfg["shots"], 1
        ch, ro = cfg["res_ch"], cfg["ro_chs"][0]
        if cfg["n_pre_reads"] < 1 or cfg["n_reads"] < 1:
            raise ValueError("n_pre_reads and n_reads must be at least 1")
        self.declare_gen(ch=ch, nqz=cfg["nqz"])
        cover_readout_window(self, cfg)
        self.declare_readout(
            ch=ro, length=self.readout_window_cycles[ro], freq=cfg["pulse_freq"], gen_ch=ch
        )
        self.read_registers = dict(
            style="const",
            freq=self.freq2reg(cfg["pulse_freq"], gen_ch=ch, ro_ch=ro),
            phase=cfg["res_phase"],
            gain=cfg["pulse_gain"],
            length=self.readout_tone_cycles,
        )
        # the generator plays one Nyquist zone: a pulse meant for another one comes out elsewhere
        half = self.soccfg["gens"][ch]["fs"] / 2
        for key in ("inject_freq", "inject_far_freq"):
            if cfg[key] // half != cfg["pulse_freq"] // half:
                raise ValueError(
                    f"{key} {cfg[key]} MHz is not in the Nyquist zone of the readout "
                    f"({cfg['pulse_freq']} MHz, zones of {half:.2f} MHz)"
                )
        check_gain("inject_gain", cfg["inject_gain"])
        self.inject_cycles = self.us2cycles(cfg["inject_length"], gen_ch=ch)
        if not 3 <= self.inject_cycles <= MAX_PULSE_CYCLES:
            longest = MAX_PULSE_CYCLES / self.soccfg["gens"][ch]["f_fabric"]
            raise ValueError(
                f"inject_length {cfg['inject_length']} us: one pulse lasts at most {longest:.1f} us"
            )
        self.period_cycles = self.us2cycles(cfg["read_period"])
        self.delay_cycles = self.us2cycles(cfg["inject_delay"])
        self.pin_cycles = self.us2cycles(PIN_WIDTH_US)
        # the pin shares its port with the ADC trigger, which rewrites the whole port
        if (
            self.pin_cycles
            >= self._inject_tproc() + self.delay_cycles + self.adc_trig_offset_cycles
        ):
            raise ValueError("the marker pin is still up at the first read: raise inject_delay")
        self.set_pulse_registers(ch=ch, **self.read_registers)
        self.sync_all(self.us2cycles(1.0))

    def _inject_tproc(self):
        gen = self.soccfg["gens"][self.cfg["res_ch"]]
        return self.inject_cycles * self.soccfg["tprocs"][0]["f_time"] / gen["f_fabric"]

    def _reads(self, n):
        for _ in range(n):
            self.trigger(adcs=self.cfg["ro_chs"][:1], adc_trig_offset=self.adc_trig_offset_cycles)
            self.pulse(ch=self.cfg["res_ch"], t=0)
            used = int(np.ceil(self.get_max_timestamp()))
            if used > self.period_cycles:
                raise ValueError(
                    f"read_period {self.cfg['read_period']} us is shorter than one read, "
                    f"{self.cycles2us(used):.3f} us"
                )
            self.sync_all(self.period_cycles - self.get_max_timestamp())

    def body(self):
        cfg, ch = self.cfg, self.cfg["res_ch"]
        for arm in ARMS:
            self._reads(cfg["n_pre_reads"])
            self.set_pulse_registers(
                ch=ch,
                style="const",
                freq=self.freq2reg(
                    cfg["inject_far_freq" if arm == "far" else "inject_freq"],
                    gen_ch=ch,
                    ro_ch=cfg["ro_chs"][0],
                ),
                phase=0,
                gain=0 if arm == "zero" else int(cfg["inject_gain"]),
                length=self.inject_cycles,
            )
            self.trigger(pins=[cfg["inject_pin"]], t=0, width=self.pin_cycles)
            self.pulse(ch=ch, t=0)
            self.sync_all(self.delay_cycles)
            self.set_pulse_registers(ch=ch, **self.read_registers)
            self._reads(cfg["n_reads"])
            self.wait_all()  # the shot counter must not run ahead of the reads
            self.sync_all(self.us2cycles(cfg["relax_delay"]))

    def read_centers_us(self):
        """Center of every ADC window of one arm, from the end of the pulse."""
        cfg, ro = self.cfg, self.cfg["ro_chs"][0]
        f_time = self.soccfg["tprocs"][0]["f_time"]
        window = self.readout_window_cycles[ro] / self.soccfg["readouts"][ro]["f_output"]
        center = self.adc_trig_offset_cycles / f_time + window / 2
        pulse = self.inject_cycles / self.soccfg["gens"][cfg["res_ch"]]["f_fabric"]
        first = int(self._inject_tproc() + self.delay_cycles) / f_time - pulse
        k = np.arange(-cfg["n_pre_reads"], cfg["n_reads"])
        return center + k * self.period_cycles / f_time + np.where(k < 0, -pulse, first)

    def shot_us(self):
        """Duration of one shot (all three arms)."""
        listing = [x for x in self.prog_list if x["name"] == "synci"][1:]  # without the setup's
        return sum(x["args"][0] for x in listing) / self.soccfg["tprocs"][0]["f_time"]

    def acquire(self, soc, load_pulses=True, progress=False):
        """{arm: complex I + iQ (shots, reads)}, normalized to the window."""
        super().acquire(soc, load_pulses=load_pulses, progress=progress)
        i, q = raw_shot_buffers(self)
        cfg = self.cfg
        shape = (cfg["reps"], len(ARMS), cfg["n_pre_reads"] + cfg["n_reads"])
        iq = (i[0] + 1j * q[0]).reshape(shape) / self.readout_window_cycles[cfg["ro_chs"][0]]
        return {arm: iq[:, k] for k, arm in enumerate(ARMS)}


class ParityRecovery(ExperimentClass):
    """Parity switching rate against the delay after a quasiparticle pulse (see the module doc)."""

    def acquire(self, progress=False):
        cfg = self.cfg
        prog = ParityRecoveryProgram(self.soccfg, dict(cfg))
        words = check_program(prog, hint="lower n_reads or n_pre_reads")
        shot_us, t_us = prog.shot_us(), prog.read_centers_us()
        reads = len(ARMS) * t_us.size
        gen = self.soccfg["gens"][cfg["res_ch"]]
        print(
            f"{_LOG} {cfg['shots']} shots of {shot_us * 1e-3:.2f} ms: "
            f"{cfg['shots'] * shot_us * 1e-6:.0f} s, {reads} reads per shot; program {words} of "
            f"{program_word_limit(self.soccfg)} words; pulse {cfg['inject_length']:g} us at gain "
            f"{cfg['inject_gain']} (at most {MAX_PULSE_CYCLES / gen['f_fabric']:.0f} us, {GAIN_MAX}); "
            f"first read centered {t_us[cfg['n_pre_reads']]:.2f} us after it, one read every "
            f"{t_us[1] - t_us[0]:.2f} us"
        )
        iq = acquire_with_retry(
            lambda: ParityRecoveryProgram(self.soccfg, dict(cfg)), self.soc, label="ParityRecovery"
        )
        z = np.stack([iq[arm] for arm in ARMS])
        d = {"arms": np.array(ARMS), "t_read_us": t_us, "n_pre_reads": cfg["n_pre_reads"]}
        d.update(shot_us=shot_us, program_words=words)
        d.update(shots_i=z.real.astype(np.float32), shots_q=z.imag.astype(np.float32))
        self.data = {"config": cfg, "data": d}
        self.save_data()  # the raw reads are on disk before the analysis
        return self.data

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (data or self.data)["data"]
        z = d["shots_i"].astype(float) + 1j * d["shots_q"]
        r = analyze_parity_recovery(dict(zip(ARMS, z)), d["t_read_us"], int(d["n_pre_reads"]))
        d.update(r)
        self._report(r)
        if not r["ok"]:
            return
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), num=figNum)
        t = r["t_mid_us"]
        axs[0].errorbar(t, r["excess_hz"], yerr=r["excess_err_hz"], fmt="o", ms=3, label="pulse")
        axs[0].errorbar(t, r["far_excess_hz"], yerr=r["excess_err_hz"], fmt="s", ms=2, color="0.7",
                        label="far-detuned pulse", zorder=0)  # fmt: skip
        if np.isfinite(r["a_hz"]):
            axs[0].plot(t, r["fit_excess_hz"], "k-", lw=1, label=r["verdict"])
        axs[0].axhline(0, color="0.5", lw=0.8)
        axs[0].set_xscale("log")
        axs[0].set_xlabel("time after the pulse (us)")
        axs[0].set_ylabel("excess switching rate,\nmean of both directions (1/s)")
        axs[0].legend(fontsize=8)
        closer = (1 - r["distance_ratio"]) * r["separation_sigma"]
        axs[1].plot(r["t_us"][:-1], r["shift_sigma"], "o-", ms=3, label="common shift")
        axs[1].plot(r["t_us"][:-1], closer, "s-", ms=3, label="loss of distance")
        axs[1].set_xlabel("time after the pulse (us)")
        axs[1].set_ylabel("change of the blobs (sigma)")
        if r["n_skipped"]:
            axs[1].axvspan(0, r["t_us"][r["n_skipped"]], color="0.9", label="reads left out")
        axs[1].legend(fontsize=8)
        fig.suptitle(f"{self.titlename}: parity switching after a pulse")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    @staticmethod
    def _report(r):
        if not r["ok"]:
            print(f"{_LOG} no result: {r['reason']}")
            return
        blob = [f"the blob at ({i:.3g}, {q:.3g})" for i, q in zip(r["blobs_i"], r["blobs_q"])]
        rate, err = r["background_blob_hz"], r["background_blob_err_hz"]
        print(
            f"{_LOG} separation {r['separation_sigma']:.1f} sigma. Steady switching, flips caused "
            f"by the reads included: {rate[0]:.0f} +/- {err[0]:.0f} /s out of {blob[0]}, "
            f"{rate[1]:.0f} +/- {err[1]:.0f} /s out of {blob[1]}\n"
            f"  Every other rate or number of switches is the mean of the two directions (steady: "
            f"{r['background_hz']:.0f} +/- {r['background_err_hz']:.0f} /s)"
        )
        if r["n_skipped"]:
            print(f"  {r['n_skipped']} reads left out after the pulse, changed: {r['disturbed']}")
        until = f"the first read used, {r['first_used_us']:.1f} us after the pulse"
        far = _number(r, "far_pulse")
        print(
            f"  up to {until}: {_number(r, 'pulse')} extra switches per pulse; far-detuned: {far}"
        )
        if not r["detected"]:
            print(
                f"  from then on: no excess (best {r['z_max']:.1f} sigma, {r['z_threshold']:.1f} "
                f"needed), at most {r['limit_switches']:.2g} extra switches per pulse (95 %)\n"
                f"  The limit is for recovery times from {1e6 / r['search_rates_hz'][-1]:.0f} to "
                f"{1e6 / r['search_rates_hz'][0]:.0f} us. A slower excess lasts through all three arms and only raises "
                "the steady rate above: compare it with a record at inject_gain=0"
            )
        if r["verdict"] == "unclear":
            print(f"  UNCLEAR, no recovery rate given: {r['reason']}")
        elif r["verdict"] == "unequal":
            for k in (0, 1):
                print(
                    f"  recovery rate out of {blob[k]}: {r['a_blob_hz'][k]:.3g} +/- "
                    f"{r['a_blob_err_hz'][k]:.2g} /s"
                )
        elif r["detected"]:
            form = {
                "single": "single exponential (recombination weaker than trapping)",
                "recombination": "not one exponential: recombination with r x(0) = "
                f"{r['b_hz']:.3g} /s, or two trapping rates",
                "undecided": "single exponential assumed; recombination is not excluded",
            }[r["verdict"]]
            side, side_err = r["first_blob_hz"], r["first_blob_err_hz"]
            print(
                f"  from then on: recovery rate a = {r['a_hz']:.3g} +/- {r['a_err_hz']:.2g} /s; "
                f"excess at the first read used {r['first_hz']:.3g} +/- {r['first_err_hz']:.2g} /s "
                f"({side[0]:.2g} +/- {side_err[0]:.1g} out of the first blob, {side[1]:.2g} +/- "
                f"{side_err[1]:.1g} out of the second), extrapolated to the end of the pulse "
                f"{r['amplitude_hz']:.3g} +/- {r['amplitude_err_hz']:.2g} /s\n"
                f"  {form}, r x(0) < {r['b_max_hz']:.2g} /s (95 %); far-detuned pulse: "
                f"{r['far_ratio']:.2f} of the excess ({r['far_z']:.1f} sigma)"
            )
        if r["warnings"]:
            print(f"  WARNING: {r['warnings']}")

    def save_data(self, data=None):
        """Results via h5_array; the raw reads once, as float32 (arm, shot, read)."""
        print(f"Saving {self.fname}")
        arrays = (data or self.data)["data"]
        with self.datafile() as f:
            for key, value in arrays.items():
                if key not in ("shots_i", "shots_q"):
                    f.add(key, h5_array(key, value))
                elif key not in f:
                    f.create_dataset(key, data=value)
            write_h5_provenance(f, self)
