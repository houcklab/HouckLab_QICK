"""Dephasing noise spectrum: T1, Hahn echo and CPMG / XY trains or spin locking, shot by shot.

`PulseTrainProgram` plays trains of the session's Gaussian pulses from registers written once: a
pulse costs one `set` and the wait around it two `synci`, and the repeated group of eight pulses is
a loop, so 2000 pulses need no more program memory than eight. `NoiseSpectrum` puts every sequence
of the study in one shot, so a drift of T1 or of the readout hits them all alike. In spin locking
a constant drive along the state takes the place of the train.
docs/experiments/noise_spectrum.md
"""

from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram
from scipy.special import erf

from qicklab.analysis.noise_spectrum import (
    CYCLES,
    PHOTON_LINE,
    SHAPES,
    analyze_noise_spectrum,
    analyze_spin_lock,
)
from qicklab.core.acquisition import acquire_with_retry, raw_shot_buffers
from qicklab.core.config import check_gain
from qicklab.core.experiment import ExperimentClass, h5_array, write_h5_provenance
from qicklab.core.limits import check_program, program_word_limit
from qicklab.core.readout import cover_readout_window
from qicklab.core.schedule import GAUSS_STD_PER_SIGMA

_LOG = "[NoiseSpectrum]"
GROUP = 8  # pi pulses per loop pass, the length of every entry of CYCLES
AXIS_PHASE_DEG = {"a": 90, "b": 0}  # after a pi/2 pulse at phase 0 the state lies along 90 deg
MIN_SEQUENCE_LEAD_US = 1.0
MAX_PULSE_CYCLES = 2**16 - 1  # 16-bit length register; a longer drive is joined from equal parts
MIN_DRIVE_GAIN = 20  # 5 steps of a 14-bit converter; below, the Rabi frequency is ill defined
MIN_DRIVE_PER_DISPERSION = 1.5  # weakest Rabi frequency over the width of the charge dispersion
NUTATION_PERIODS = (0.25, 0.75, 1.25, 1.75)  # driven Rabi at the weakest and the strongest drive


class PulseTrainProgram(AveragerProgram):
    """Every shot plays all `sequences`, each ending with a readout and relax_delay.

    A subclass writes `play(sequence)`; it moves the reference time to the end of the last pulse.
    Reads cfg: shots, the readout keys, qubit_ch, qubit_nqz, f_ge, sigma, pi_gain, pi2_gain,
    flattop_length, relax_delay."""

    def __init__(self, soccfg, cfg, sequences):
        self.sequences = sequences
        super().__init__(soccfg, dict(cfg, reps=int(cfg["shots"]), rounds=1))

    def initialize(self):
        cfg = self.cfg
        if cfg["flattop_length"] is not None:
            raise ValueError(
                "this step plays plain Gaussian pulses; calibrate one (flattop_length = None)"
            )
        self.q_ch, res, ro = cfg["qubit_ch"], cfg["res_ch"], cfg["ro_chs"][0]
        self.declare_gen(ch=self.q_ch, nqz=cfg["qubit_nqz"])
        self.declare_gen(ch=res, nqz=cfg["nqz"])
        cover_readout_window(self, dict(cfg, ro_chs=[ro]))
        self.declare_readout(
            ch=ro, length=self.readout_window_cycles[ro], freq=cfg["pulse_freq"], gen_ch=res
        )
        self.read_registers = dict(
            style="const",
            freq=self.freq2reg(cfg["pulse_freq"], gen_ch=res, ro_ch=ro),
            phase=cfg["res_phase"],
            gain=cfg["pulse_gain"],
            length=self.readout_tone_cycles,
        )
        self.set_pulse_registers(ch=res, **self.read_registers)

        # one envelope for all pulses; gains and phases sit in registers of the generator's page
        sigma = self.us2cycles(cfg["sigma"], gen_ch=self.q_ch)
        length = self.us2cycles(4 * cfg["sigma"], gen_ch=self.q_ch)
        self.add_gauss(ch=self.q_ch, name="qubit", sigma=sigma, length=length)
        gen, f_time = self.soccfg["gens"][self.q_ch], self.soccfg["tprocs"][0]["f_time"]
        self.pulse_us = length / gen["f_fabric"]
        self.pulse_std_us = GAUSS_STD_PER_SIGMA * sigma / gen["f_fabric"]
        self.pulse_tproc = int(np.ceil(length * f_time / gen["f_fabric"]))
        self.set_pulse_registers(
            ch=self.q_ch,
            style="arb",
            freq=self.freq2reg(cfg["f_ge"], gen_ch=self.q_ch),
            phase=0,
            gain=cfg["pi_gain"],
            waveform="qubit",
        )
        self.page = self.ch_page(self.q_ch)
        fields = ("freq", "phase", "addr", "gain", "mode")
        self.r = {x: self.sreg(self.q_ch, x) for x in fields}
        self.r_loop, self.r_pi2 = 3, 4
        self.safe_regwi(self.page, self.r_pi2, int(cfg["pi2_gain"]))
        self.r_phase = {0: 0}  # register 0 holds zero
        for reg, deg in ((5, 90), (6, 180), (7, 270)):
            self.safe_regwi(self.page, reg, self.deg2reg(deg, gen_ch=self.q_ch))
            self.r_phase[deg] = reg
        self.relax_cycles = self.us2cycles(cfg["relax_delay"])
        self.sync_all(self.us2cycles(MIN_SEQUENCE_LEAD_US))

    def pulse_now(self, deg=0, half=False):
        """A pi pulse (pi/2 with half=True) at phase deg that starts at the reference time."""
        gain = self.r_pi2 if half else self.r["gain"]
        ch = self.soccfg["gens"][self.q_ch]["tproc_ch"]
        r = self.r
        self.set(ch, self.page, r["freq"], self.r_phase[deg], r["addr"], gain, r["mode"], 0)

    def play(self, sequence):
        raise NotImplementedError

    def body(self):
        for sequence in self.sequences:
            self.play(sequence)
            self.measure(
                pulse_ch=self.cfg["res_ch"],
                adcs=[self.cfg["ro_chs"][0]],
                adc_trig_offset=self.adc_trig_offset_cycles,
                wait=True,
                syncdelay=self.relax_cycles,
            )

    def shot_us(self):
        """Duration of one shot, loops counted (register r_loop holds passes - 1)."""
        total = held = passes = 0
        inside = False
        for x in self.prog_list[next(i for i, x in enumerate(self.prog_list)
                                     if x.get("label") == "LOOP_J"):]:  # fmt: skip
            name, a = x["name"], x["args"]
            if x.get("label") not in (None, "LOOP_J"):
                inside, held = True, 0
            if name == "regwi" and tuple(a[:2]) == (self.page, self.r_loop):
                passes = a[2] + 1
            if name == "synci":
                total, held = total + (not inside) * a[0], held + a[0]
            if name == "loopnz" and inside:
                total, inside = total + passes * held, False
        return total / self.soccfg["tprocs"][0]["f_time"]

    def acquire(self, soc, progress=False):
        """Complex IQ (a.u., per readout sample) of every shot, shape (sequences, shots)."""
        super().acquire(soc, load_pulses=True, progress=progress)
        i, q = (
            buf[0].reshape(self.cfg["reps"], len(self.sequences)) for buf in raw_shot_buffers(self)
        )
        return (i + 1j * q).T / self.readout_window_cycles[self.cfg["ro_chs"][0]]


class NoiseSpectrumProgram(PulseTrainProgram):
    """Sequences are (kind, number of pi pulses, spacing or wait in tProc cycles, sign). For "lock"
    and "rabi" they are (kind, parts of the drive, tProc cycles of a part, sign, gain).

    The sign turns the FIRST pi/2 pulse over: what the qubit gains by T1 during the train, and what
    imperfect pi pulses make of that, is the same for both signs and drops out of the difference."""

    def play(self, sequence):
        kind, n, cycles, sign, *gain = sequence
        if kind == "g":
            return
        if gain:
            self._drive(n, cycles, sign, gain[0])
            return
        if kind in ("e", "t1"):
            self.pulse_now()
            self.synci(self.pulse_tproc + cycles)
            return
        # equal envelopes: the time between two starts is the time between two centers
        half = cycles // 2
        self.pulse_now(0 if sign > 0 else 180, half=True)
        if kind == "hahn":
            self.synci(half)
            self.pulse_now(AXIS_PHASE_DEG["a"])
            self.synci(half)
        else:
            label = f"TRAIN_{len(self.prog_list)}"
            self.regwi(self.page, self.r_loop, n // GROUP - 1)
            self.label(label)
            for axis in CYCLES[kind]:
                self.synci(half)
                self.pulse_now(AXIS_PHASE_DEG[axis])
                self.synci(half)
            self.loopnz(self.page, self.r_loop, label)
        self.pulse_now(half=True)
        self.synci(self.pulse_tproc)

    def _drive(self, parts, cycles, sign, gain):
        """Constant drive at 90 degrees: between two pi/2 pulses (sign +-1) or alone (sign 0)."""
        manager, r = self._gen_mgrs[self.q_ch], self.r
        ch, r_gain, r_mode = self.soccfg["gens"][self.q_ch]["tproc_ch"], 8, 9
        length = self.soccfg["gens"][self.q_ch]["f_fabric"] / self.soccfg["tprocs"][0]["f_time"]
        mode = manager.get_mode_code(length=int(round(cycles * length)), outsel="dds")
        self.safe_regwi(self.page, r_gain, gain)
        self.safe_regwi(self.page, r_mode, mode)
        if sign:
            self.pulse_now(0 if sign > 0 else 180, half=True)
            self.synci(self.pulse_tproc)
        for _ in range(parts):
            self.set(ch, self.page, r["freq"], self.r_phase[90], 0, r_gain, r_mode, 0)
            self.synci(cycles)
        if sign:
            self.pulse_now(half=True)
            self.synci(self.pulse_tproc)


def _levels_and_echo(soccfg, cfg):
    """The sequences that go with every study: both levels, T1 and the Hahn echo."""
    f_time, longest = soccfg["tprocs"][0]["f_time"], float(cfg["max_time"])
    shares = np.asarray(cfg["time_shares"], float)
    if not (shares.size and np.all(shares > 0) and np.all(shares <= 1)):
        raise ValueError(f"time_shares must be fractions of max_time in (0, 1], got {shares}")
    out = [("g", 0, 0, 0), ("e", 1, 0, 0)]
    out += [("t1", 1, int(round(s * longest * f_time)), 0) for s in shares]
    even = [2 * int(round(s * longest * f_time / 2)) for s in shares]
    return out + [("hahn", 1, cycles, sign) for cycles in even for sign in (1, -1)]


def drive_gain_per_mhz(soccfg, cfg):
    """Gain of a constant pulse per MHz of Rabi frequency, from the area of the pi pulse.

    A constant pulse is twice as strong as the top of an envelope pulse of the same gain: the
    generator halves the product of envelope and carrier (qick's flat_top halves the gain of its
    flat part for this reason)."""
    ch = cfg["qubit_ch"]
    std = GAUSS_STD_PER_SIGMA * soccfg.us2cycles(cfg["sigma"], gen_ch=ch)
    length = soccfg.us2cycles(4 * cfg["sigma"], gen_ch=ch)
    area = std * np.sqrt(2 * np.pi) * erf(length / 2 / std / np.sqrt(2))
    return cfg["pi_gain"] * area / soccfg["gens"][ch]["f_fabric"]


def plan_spin_lock(soccfg, cfg):
    """The list of sequences of one shot for spin locking at the Rabi frequencies in cfg."""
    gen, f_time = soccfg["gens"][cfg["qubit_ch"]], soccfg["tprocs"][0]["f_time"]
    clocks = Fraction(gen["f_fabric"] / f_time).limit_denominator(1000)
    unit = clocks.denominator  # tProc cycles after which both clocks meet
    most = MAX_PULSE_CYCLES // clocks.numerator * unit
    per_mhz, freqs = drive_gain_per_mhz(soccfg, cfg), np.unique(cfg["rabi_freqs"])
    least = MIN_DRIVE_PER_DISPERSION * cfg["dispersion_mhz"]
    if freqs.size < 2 or freqs[0] < least * (1 - 1e-9):
        raise ValueError(
            f"rabi_freqs: two or more, none below {MIN_DRIVE_PER_DISPERSION} times the charge "
            f"dispersion ({least:.3g} MHz), got {freqs}"
        )
    gains = np.unique(np.round(freqs * per_mhz).astype(int))
    strongest = 32767 / per_mhz
    check_gain(f"rabi_freqs up to {strongest:.3g} MHz are possible; the gain", int(gains[-1]))
    if gains[0] < MIN_DRIVE_GAIN or gains.size < freqs.size:
        raise ValueError(
            f"{freqs[0]:.3g} MHz needs a gain of {freqs[0] * per_mhz:.1f}: the drive line is too "
            "strong for spin locking, add attenuation and recalibrate the pi pulse"
        )

    def drive(us):
        parts = max(int(np.ceil(us * f_time / most)), 1)
        return parts, max(int(round(us * f_time / parts / unit)), 1) * unit

    out = _levels_and_echo(soccfg, cfg)
    for gain in (gains[0], gains[-1]):
        out += [("rabi", *drive(p * per_mhz / gain), 0, int(gain)) for p in NUTATION_PERIODS]
    for g in gains:
        # Off resonance a part of the state turns about the drive. The second sign lasts half a turn
        # longer (at a typical detuning), so that this part is alike in both and drops out.
        half = 0.5 / np.hypot(g / per_mhz, 0.35 * cfg["dispersion_mhz"])
        out += [("lock", *drive(s * float(cfg["max_time"]) + (sign < 0) * half), sign, int(g))
                for s in cfg["time_shares"] for sign in (1, -1)]  # fmt: skip
    return out


def plan_sequences(soccfg, cfg):
    """The list of sequences of one shot for NoiseSpectrumProgram, from the times in cfg."""
    f_time = soccfg["tprocs"][0]["f_time"]
    pulse = 4 * cfg["sigma"]
    longest = float(cfg["max_time"])
    out, shares = _levels_and_echo(soccfg, cfg), cfg["time_shares"]
    unknown = set(cfg["trains"]) - set(CYCLES)
    if unknown or not cfg["trains"]:
        raise ValueError(f"trains must be some of {tuple(CYCLES)}, got {cfg['trains']}")

    for spacing in cfg["spacings"]:
        cycles = 2 * int(round(spacing * f_time / 2))
        if cycles / f_time < 2 * pulse:
            raise ValueError(
                f"spacing {spacing} us is shorter than two pulses of 4 sigma = {pulse:.3f} us (the "
                "first wait of a train is half a spacing): use shorter pulses or a wider spacing"
            )
        groups = {int(round(s * longest / (GROUP * spacing))) for s in shares} - {0}
        if not groups:
            raise ValueError(
                f"spacing {spacing} us: {GROUP} pulses take {GROUP * spacing:g} us, which rounds to "
                f"none within max_time {longest:g} us"
            )
        for kind in cfg["trains"]:
            out += [(kind, GROUP * g, cycles, sign) for g in sorted(groups) for sign in (1, -1)]
    return out


class NoiseSpectrum(ExperimentClass):
    """T1, echo and trains, or spin locks (cfg rabi_freqs), in one record (module doc)."""

    def acquire(self, progress=False):
        cfg = self.cfg
        locked = cfg["rabi_freqs"] is not None
        plan = (plan_spin_lock if locked else plan_sequences)(self.soccfg, cfg)
        prog = NoiseSpectrumProgram(self.soccfg, cfg, plan)
        words = check_program(prog, hint="use fewer spacings, time_shares or trains")
        shot_us, f_time = prog.shot_us(), self.soccfg["tprocs"][0]["f_time"]
        n = np.array([s[1] for s in plan])
        kind = np.array([s[0] for s in plan])
        gain = np.array([s[4] if len(s) > 4 else 0 for s in plan])
        joined = np.isin(kind, (*CYCLES, "lock", "rabi"))  # n of them make up the time
        print(
            f"{_LOG} {cfg['shots']} shots of {len(plan)} sequences, {shot_us * 1e-3:.1f} ms each: "
            f"{cfg['shots'] * shot_us * 1e-6 / 60:.1f} min; "
            + (
                f"drive of gain {gain[gain > 0].min()} to {gain.max()}"
                if locked
                else f"up to {n.max()} pi pulses of {prog.pulse_us:.3f} us"
            )
            + f"; program {words} of {program_word_limit(self.soccfg)} words"
        )
        iq = acquire_with_retry(
            lambda: NoiseSpectrumProgram(self.soccfg, cfg, plan), self.soc, label="NoiseSpectrum"
        )
        spacing = np.array([s[2] for s in plan]) / f_time
        d = {
            "kind": kind,
            "n_pulses": n,
            "spacing_us": spacing,
            "time_us": np.where(joined, n * spacing, spacing),
            "drive_gain": gain,
            "drive_mhz": gain / drive_gain_per_mhz(self.soccfg, cfg),
            "sign": np.array([s[3] for s in plan]),
            "pulse_std_us": prog.pulse_std_us,
            "pulse_length_us": prog.pulse_us,
            "shot_us": shot_us,
            "program_words": words,
            "shots_i": iq.real.astype(np.float32),
            "shots_q": iq.imag.astype(np.float32),
        }
        self.data = {"config": cfg, "data": d}
        self.save_data()  # the shots are on disk before the analysis
        return self.data

    def _record(self, d):
        shots = d["shots_i"] + 1j * d["shots_q"]
        return dict(d, shots=shots, relax_delay_us=self.cfg["relax_delay"])

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (data or self.data)["data"]
        if self.cfg["rabi_freqs"] is not None:
            self._display_spin_lock(d, plotDisp, figNum)
            return
        d.update(analyze_noise_spectrum(self._record(d)))
        self._report(d)
        if not d["ok"]:
            return
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), num=figNum)
        for i, tau in enumerate(np.unique(d["train_spacing_us"][d["train_kind"] != "hahn"])):
            for kind, marker in zip(CYCLES, "osv"):
                pick = (d["train_kind"] == kind) & (d["train_spacing_us"] == tau)
                if pick.any():
                    axs[0].errorbar(d["train_time_us"][pick], d["w"][pick], yerr=d["w_err"][pick],
                                    fmt=marker, ms=4, color=f"C{i % 10}", mfc="none",
                                    label=f"{kind}, {tau:.2f} us")  # fmt: skip
        pick = d["train_kind"] == "hahn"
        axs[0].errorbar(d["train_time_us"][pick], d["w"][pick], yerr=d["w_err"][pick], fmt="kD",
                        ms=4, label="Hahn echo")  # fmt: skip
        t = np.linspace(0, d["train_time_us"].max(), 100)
        axs[0].plot(t, np.exp(-t / 2 / d["t1_us"]), "k--", lw=1, label="T1 limit")
        axs[0].set_xlabel("total time (us)")
        axs[0].set_ylabel("echo signal")
        axs[0].legend(fontsize=6, ncol=2)
        f = d["s_freq_mhz"]
        axs[1].errorbar(f, d["s_per_s"], yerr=1.96 * d["s_err_per_s"], fmt="ko", ms=4,
                        label="CPMG and XY (95 %)")  # fmt: skip
        x = np.geomspace(f.min() / 2, f.max() * 1.5, 200)
        q = [d["s_flat_per_s"], d["s_step_per_s"], d["corner_mhz"]]
        axs[1].plot(x, SHAPES[d["model"]](q)(x), "r-", lw=1, label=d["verdict"])
        axs[1].axhline(0, color="0.5", lw=0.8)
        axs[1].set_xscale("log")
        axs[1].set_xlim(x[0], x[-1])
        axs[1].set_xlabel("frequency (MHz)")
        axs[1].set_ylabel("frequency noise S (1/s)")
        axs[1].legend(fontsize=8)
        fig.suptitle(f"{self.titlename}: dephasing noise")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    @staticmethod
    def _report(d):
        if not d["ok"]:
            print(f"{_LOG} no result: {d['reason']}")
            return
        print(
            f"{_LOG} T1 {_pm(d['t1_us'], d['t1_us_err'], '.1f')} us, Hahn echo T2 "
            f"{_pm(d['t2_hahn_us'], d['t2_hahn_us_err'], '.1f')} us"
        )
        for k, kind in enumerate(d["rate_kind"]):
            if kind != "hahn":
                print(
                    f"  {kind:5s} {d['rate_spacing_us'][k]:6.2f} us: T2 "
                    f"{_pm(d['t2_us'][k], d['t2_us_err'][k], '.1f')} us, dephasing without T1 "
                    f"{_pm(d['rate_per_s'][k], d['rate_err_per_s'][k])} /s"
                )
        loss = ", ".join(f"{k} {_pm(1e4 * p, 1e4 * e, '.1f')}" for k, p, e in
                         zip(d["pulse_kind"], d["pulse_loss"], d["pulse_loss_err"]))  # fmt: skip
        extra = ", ".join(f"{k} {_pm(1e4 * p, 1e4 * e, '.1f')}" for k, p, e in
                          zip(d["xy_kind"], d["xy_extra_loss"], d["xy_extra_loss_err"]))  # fmt: skip
        print(f"  loss per pi pulse (1e-4): {loss}; beyond CPMG: {extra or 'no XY train'}")
        chi2 = ", ".join(f"{s} {d['chi2_' + s.replace('/', '')]:.0f}" for s in SHAPES)
        verdict = {
            "no model fits": "no spectrum: neither shape fits the trains",
            "relax_delay too short": f"no spectrum: relax_delay is only {d['wait_t1']:.1f} T1",
            "none": f"no dephasing seen: at most {d['dephasing_limit_per_s']:.0f} /s (95 %, flat)",
            "flat": f"flat: S = {d['s_flat_per_s']:.0f} +/- {d['s_flat_per_s_err']:.0f} /s, no "
            "corner within the range",
            "lorentzian": f"a corner at {d['corner_mhz']:.3f} +/- {d['corner_mhz_err']:.3f} MHz, "
            f"height {d['s_step_per_s']:.0f} +/- {d['s_step_per_s_err']:.0f} /s on a floor of "
            f"{d['s_flat_per_s']:.0f} +/- {d['s_flat_per_s_err']:.0f} /s",
            "1/f": f"1/f, S = {d['s_step_per_s']:.0f} +/- {d['s_step_per_s_err']:.0f} /s at 0.1 MHz "
            f"on a floor of {d['s_flat_per_s']:.0f} +/- {d['s_flat_per_s_err']:.0f} /s",
        }.get(d["verdict"], d["verdict"])
        print(f"  {verdict} (chi^2: {chi2}; {d['dof_flat']} degrees of freedom)")
        if d["warnings"]:
            print(f"  WARNING: {d['warnings']}")

    def _display_spin_lock(self, d, plotDisp, figNum):
        cfg = self.cfg
        mode = kappa, chi2 = cfg["kappa_mhz"], cfg["chi2_mhz"]
        d.update(analyze_spin_lock(self._record(d), *mode, cfg["dispersion_mhz"]))
        if not d["ok"]:
            print(f"{_LOG} no result: {d['reason']}")
            return
        print(
            f"{_LOG} T1 {_pm(d['t1_us'], d['t1_us_err'], '.1f')} us, Hahn echo T2 "
            f"{_pm(d['t2_hahn_us'], d['t2_hahn_us_err'], '.1f')} us; Rabi frequency "
            f"{_pm(d['rabi_scale'][0], d['rabi_scale_err'][0], '.3f')} of the expected\n"
            f"  dephasing without T1: echo {_pm(d['echo_rate_per_s'], d['echo_rate_per_s_err'])} /s"
        )
        for f, rate, err in zip(d["lock_freq_mhz"], d["lock_rate_per_s"], d["lock_rate_err_per_s"]):
            print(f"  drive {f:6.3f} MHz: {_pm(rate, err)} /s")
        seen = "" if d["photon_step_seen"] else "not seen, "
        side = f"{d['verdict']} {d['step_line_per_s']:.0f} /s"
        side += "" if d["step_tested"] else ", NOT TESTED against other noise"
        if np.isfinite(d["step_above_line"]):
            side += f", probability above {d['step_above_line']:.2f}"
        if d["verdict_reason"]:
            side += f" ({d['verdict_reason']})"
        print(
            f"  photon step ({seen}corner held at {d['step_corner_mhz']:.3f} MHz) "
            f"{_pm(d['photon_step_per_s'], d['photon_step_per_s_err'])} /s, below "
            f"{d['photon_step_limit_per_s']:.0f} (95 %): {side}\n"
            f"  photons {_pm(d['n_photon'], d['n_photon_err'], '.2g')} against {PHOTON_LINE:.1g}, which is "
            f"the {d['step_line_per_s']:.0f} /s; white {_pm(d['white_per_s'], d['white_per_s_err'])} /s\n"
            "  kappa and 2chi are taken as exact: 10 % more 2chi means "
            f"{20 * kappa**2 / (kappa**2 + chi2**2):.0f} % fewer photons. One qubit does not decide "
            "about the wiring: use exp(mean ln(step + 30)) - 30 of about eight"
        )
        if np.isfinite(d["corner_free_mhz"]):
            print(
                f"  corner if it is free: {d['corner_free_mhz']:.2f} MHz, 95 % "
                f"{d['corner_free_lo_mhz']:.2f} to {d['corner_free_hi_mhz']:.2f}"
            )
        if d["step_tested"]:
            order = np.argsort(-d["other_weight"])[:4]
            fits = ", ".join(
                f"{d['other_step_per_s'][k]:.0f} with {d['other_noise'][k]}" for k in order
            )
            print(f"  step by what else is in the noise, likeliest first: {fits}")
        else:
            print(
                f"  {d['lock_freq_mhz'].size} Rabi frequencies cannot tell the step from a slow "
                "fluctuator, a narrow feature or a rate that grows with the drive; the last lowers "
                'it by its own size. Only rabi_freqs="full" can.'
            )
        if d["warnings"]:
            print(f"  WARNING: {d['warnings']}")
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), num=figNum)
        for i, f in enumerate(np.unique(d["lock_drive_mhz"])):
            pick = d["lock_drive_mhz"] == f
            label = f"{f * d['rabi_scale'][0]:.2f} MHz" if f else "Hahn echo"
            axs[0].errorbar(d["lock_time_us"][pick], d["lock_w"][pick], yerr=d["lock_w_err"][pick],
                            fmt="o-" if f else "D-", ms=4, lw=0.8, color=f"C{i % 10}" if f else "k",
                            label=label)  # fmt: skip
        t = np.linspace(0, d["lock_time_us"].max(), 100)
        axs[0].plot(t, np.exp(-t / 2 / d["t1_us"]), "k--", lw=1, label="T1 limit")
        axs[0].set_xlabel("time under drive (us)")
        axs[0].set_ylabel("signal")
        axs[0].legend(fontsize=6, ncol=2)
        at_echo = 0.7 / d["lock_time_us"].max()
        axs[1].errorbar(d["lock_freq_mhz"], d["lock_rate_per_s"], yerr=d["lock_rate_err_per_s"],
                        fmt="ko", ms=4, label="spin lock")  # fmt: skip
        axs[1].errorbar(at_echo, d["echo_rate_per_s"], yerr=d["echo_rate_per_s_err"], fmt="kD",
                        mfc="none", ms=5, label="echo")  # fmt: skip
        x = np.geomspace(at_echo, d["lock_freq_mhz"].max() * 1.3, 200)
        step = d["photon_step_per_s"] / (1 + (x / d["step_corner_mhz"]) ** 2)
        axs[1].plot(x, d["white_per_s"] + step, "r-", lw=1, label="photon step on white noise")
        axs[1].axhline(d["white_per_s"], color="r", ls=":", lw=1)
        axs[1].set_xscale("log")
        axs[1].set_xlabel("frequency (MHz)")
        axs[1].set_ylabel("dephasing without T1 (1/s)")
        axs[1].legend(fontsize=8)
        fig.suptitle(f"{self.titlename}: spin locking")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    def save_data(self, data=None):
        """Results via h5_array; the shots once, as float32 (sequence, shot)."""
        print(f"Saving {self.fname}")
        with self.datafile() as f:
            save_with_shots(f, (data or self.data)["data"])
            write_h5_provenance(f, self)


def _pm(value, err, form=".0f"):
    if not np.isfinite(value):
        return "not measured"
    return f"{value:{form}} +/- {err:{form}}"


def save_with_shots(f, arrays):
    for key, value in arrays.items():
        if key not in ("shots_i", "shots_q"):
            f.add(key, h5_array(key, value))
        elif key not in f:
            f.create_dataset(key, data=value)
