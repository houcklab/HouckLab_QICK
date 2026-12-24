"""Photon-number calibration of the readout mode with an echo, and the residual dephasing.

A weak tone on the readout line fills the mode before the first pi/2 pulse and stops at the pi
pulse. The first half of the echo then carries the shift and the dephasing by the photons, while
slow noise is refocused. Tone gains (0 among them), times and the four phases of the pi/2 pulses,
T1 and the two readout levels are interleaved shot by shot; one program per tone frequency.
docs/experiments/photon_dephasing.md
"""

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.photon_dephasing import analyze_photon_dephasing
from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.config import check_gain
from qicklab.core.experiment import ExperimentClass, write_h5_provenance
from qicklab.core.limits import check_program, program_word_limit
from qicklab.experiments.noise_spectrum import PulseTrainProgram, save_with_shots

_LOG = "[PhotonDephasing]"
PHASES_DEG = (0, 90, 180, 270)
FILL_LIFETIMES = 10  # the tone starts this many photon lifetimes before the first pulse
MAX_TONE_CYCLES = 2**16 - 1  # 16-bit length register; longer tones are joined pulses


class ToneEchoProgram(PulseTrainProgram):
    """Sequences are (kind, gain index, time in tProc cycles, phase between the pi/2 pulses in
    degrees); `gains` are the DAC gains of the tone at cfg["tone_freq"]. The step of 180 degrees
    is taken by the first pulse, so that what T1 and an imperfect pi pulse make without it drops
    out of the difference. Reads cfg: tone_freq, fill_time."""

    def __init__(self, soccfg, cfg, sequences, gains):
        self.gains = [int(g) for g in gains]
        super().__init__(soccfg, cfg, sequences)

    def _tone(self, gain, cycles):
        """The tone from the reference time on, for `cycles` of the tProc."""
        ch = self.cfg["res_ch"]
        clock = self.soccfg["gens"][ch]["f_fabric"] / self.soccfg["tprocs"][0]["f_time"]
        left = int(round(cycles * clock))
        parts = int(np.ceil(left / MAX_TONE_CYCLES))
        for k in range(parts):
            length = left // parts + (k < left % parts)
            self.set_pulse_registers(
                ch=ch,
                style="const",
                freq=self.freq2reg(self.cfg["tone_freq"], gen_ch=ch, ro_ch=self.cfg["ro_chs"][0]),
                phase=0,
                gain=gain,
                length=length,
            )
            self.pulse(ch=ch)
        self.set_pulse_registers(ch=ch, **self.read_registers)
        self.reset_timestamps()  # the synci of the sequence carry the time from here

    def play(self, sequence):
        kind, index, cycles, phase = sequence
        if kind == "g":
            return
        if kind in ("e", "t1"):
            self.pulse_now()
            self.synci(self.pulse_tproc + cycles)
            return
        fill = self.us2cycles(self.cfg["fill_time"])
        self._tone(self.gains[index], fill + cycles + self.pulse_tproc // 2)
        self.synci(fill)
        self.pulse_now(phase // 180 * 180, half=True)
        self.synci(cycles)
        self.pulse_now(90)
        self.synci(cycles)
        self.pulse_now(phase % 180, half=True)
        self.synci(self.pulse_tproc)


class PhotonDephasing(ExperimentClass):
    """chi, photons per gain and the thermal-photon limit from an echo with a tone (module doc)."""

    def acquire(self, progress=False):
        cfg = self.cfg
        f_time = self.soccfg["tprocs"][0]["f_time"]
        kappa = float(cfg["kappa_mhz"])
        cfg["fill_time"] = FILL_LIFETIMES / (2 * np.pi * kappa)
        freqs = np.asarray(cfg["tone_freqs"], float)
        cycles = [int(round(t * f_time)) for t in cfg["times"]]
        # the same photon number at every tone frequency: more gain off resonance
        grow = np.sqrt(1 + (2 * (freqs - cfg["tone_center"]) / kappa) ** 2)
        gains = np.round(np.outer(grow, np.append(0, cfg["tone_gains"]))).astype(int)
        for gain in gains.ravel():
            check_gain("tone_gains (scaled up off resonance)", gain)
        plan = [("g", 0, 0, 0), ("e", 0, 0, 0)] + [("t1", 0, 2 * c, 0) for c in cycles]
        plan += [("echo", g, c, p) for c in cycles for g in range(gains.shape[1])
                 for p in PHASES_DEG]  # fmt: skip

        def program(k):
            return ToneEchoProgram(self.soccfg, dict(cfg, tone_freq=freqs[k]), plan, gains[k])

        prog = program(0)
        words = check_program(prog, hint="use fewer times or tone_gains")
        shot_us = prog.shot_us()
        print(
            f"{_LOG} {freqs.size} tone frequencies x {cfg['shots']} shots of {len(plan)} sequences "
            f"({shot_us * 1e-3:.1f} ms): {freqs.size * cfg['shots'] * shot_us * 1e-6 / 60:.1f} min; "
            f"program {words} of {program_word_limit(self.soccfg)} words"
        )
        shots = [
            acquire_with_retry(lambda k=k: program(k), self.soc, label="PhotonDephasing")
            for k in range(freqs.size)
        ]
        iq = np.stack(shots)
        d = {
            "tone_freqs": freqs,
            "gains": gains,
            "tau_us": np.array(cycles) / f_time,
            "seq_kind": np.array([s[0] for s in plan]),
            "seq_gain": np.array([s[1] for s in plan]),
            "seq_time_us": np.array([s[2] for s in plan]) / f_time,
            "seq_phase_deg": np.array([s[3] for s in plan]),
            "shot_us": shot_us,
            "program_words": words,
            "shots_i": iq.real.astype(np.float32),
            "shots_q": iq.imag.astype(np.float32),
        }
        self.data = {"config": cfg, "data": d}
        self.save_data()  # the shots are on disk before the analysis
        return self.data

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d, cfg = (data or self.data)["data"], self.cfg
        shots = d["shots_i"] + 1j * d["shots_q"]
        r = analyze_photon_dephasing(
            dict(d, shots=shots, relax_delay_us=cfg["relax_delay"]),
            center_mhz=cfg["tone_center"],
            kappa_mhz=cfg["kappa_mhz"],
            read_freq_mhz=cfg["pulse_freq"],
            read_gain=cfg["pulse_gain"],
        )
        d.update(r)
        self._report(d, cfg)
        if "coherence_re" not in d:
            return
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axs = plt.subplots(1, 3, figsize=(14, 4.2), num=figNum)
        tau, coh = d["tau_us"], d["coherence_re"] + 1j * d["coherence_im"]
        ratio = coh / coh[:, :1]
        mid = int(np.argmin(np.abs(d["tone_freqs"] - cfg["tone_center"])))
        for g in range(d["gains"].shape[1]):
            axs[0].errorbar(tau, np.abs(coh[mid, g]), yerr=d["coherence_err"][mid, g], fmt="o",
                            ms=4, color=f"C{g}", label=f"gain {d['gains'][mid, g]}")  # fmt: skip
        power = d["gains"].astype(float) ** 2
        for f in range(tau.size and d["tone_freqs"].size):
            t = tau.size // 2
            label = f"{d['tone_freqs'][f] - cfg['tone_center']:+.2f} MHz, {tau[t]:.1f} us"
            axs[1].plot(power[f], -np.log(np.abs(ratio[f, :, t])), "o", ms=4, color=f"C{f}",
                        label=label)  # fmt: skip
            axs[2].plot(power[f], -np.angle(ratio[f, :, t]), "o", ms=4, color=f"C{f}", label=label)
        if d["ok"]:
            fit = d["model_re"] + 1j * d["model_im"]
            for g in range(d["gains"].shape[1]):
                axs[0].plot(tau, np.abs(fit[mid, g]), "-", lw=1, color=f"C{g}")
            for f in range(d["tone_freqs"].size):
                rel = fit[f, :, tau.size // 2] / fit[f, 0, tau.size // 2]
                axs[1].plot(power[f], -np.log(np.abs(rel)), "-", lw=1, color=f"C{f}")
                axs[2].plot(power[f], -np.angle(rel), "-", lw=1, color=f"C{f}")
        axs[0].set_xlabel("half echo time (us)")
        axs[0].set_ylabel("echo signal")
        axs[1].set_ylabel("loss exponent by the tone")
        axs[2].set_ylabel("phase by the tone (rad)")
        for ax in axs:
            ax.legend(fontsize=7)
        for ax in axs[1:]:
            ax.set_xlabel("tone gain squared")
        fig.suptitle(f"{self.titlename}: photons in the readout mode")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    @staticmethod
    def _report(d, cfg):
        if np.isfinite(d["residual_per_s"]):
            print(
                f"{_LOG} without a tone: T1 {d['t1_us']:.1f} +/- {d['t1_us_err']:.1f} us, echo T2 "
                f"{d['t2_echo_us']:.1f} +/- {d['t2_echo_us_err']:.1f} us, residual dephasing "
                f"{d['residual_per_s']:.0f} +/- {d['residual_per_s_err']:.0f} /s"
            )
        if not d["ok"]:
            print(f"{_LOG} no result: {d['reason']}")
            return
        held = "" if d["kappa_fitted"] else " (held)"
        print(
            f"{_LOG} 2chi {1e3 * d['chi2_mhz']:.0f} +/- {1e3 * d['chi2_mhz_err']:.0f} kHz, kappa "
            f"{1e3 * d['kappa_mhz']:.0f} +/- {1e3 * d['kappa_mhz_err']:.0f} kHz{held}, chi^2 per "
            f"degree of freedom {d['redchi2']:.2f}\n"
            f"  photons on resonance: {1e6 * d['photons_per_gain2']:.3g} +/- "
            f"{1e6 * d['photons_per_gain2_err']:.2g} per (1000 DAC units)^2; readout at gain "
            f"{cfg['pulse_gain']}: {d['read_photons']:.2g} +/- {d['read_photons_err']:.1g} photons "
            "if linear up to there (it is not above the critical photon number)\n"
            + (f"  thermal photons: no limit, relax_delay is only {d['wait_t1']:.1f} T1"
               if np.isnan(d["n_th_limit"])
               else f"  thermal photons: at most {d['n_th_limit']:.2g} (95 %)"
               + (f"; {d['n_residual']:.2g} would explain all residual dephasing"
                  if d["residual_seen"] else "; no residual dephasing seen"))
        )  # fmt: skip
        if d["warnings"]:
            print(f"  WARNING: {d['warnings']}")

    def save_data(self, data=None):
        """Results via h5_array; the shots once, as float32 (tone frequency, sequence, shot)."""
        print(f"Saving {self.fname}")
        with self.datafile() as f:
            save_with_shots(f, (data or self.data)["data"])
            write_h5_provenance(f, self)
