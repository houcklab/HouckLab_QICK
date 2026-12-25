"""Equilibrium populations of levels 0, 1 and 2, the 1-2 heating rate, and what a burst does to them.

Every shot plays all sequences once: the six orders of a 0-1 and a 1-2 pi pulse, states 1 and 2 after
two waits, and, with bursts, the six orders again right after an off-resonant burst of each gain.
qicklab.analysis.level_populations fits all of them together. docs/experiments/level_populations.md
"""

import json
import os
import time
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.level_populations import (
    MISFIT_P,
    SEEN_SIGMA,
    Sequences,
    analyze_levels,
    fit_floor,
    photons,
)
from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.config import GAIN_MAX, check_gain
from qicklab.core.experiment import ExperimentClass, write_h5_provenance
from qicklab.core.limits import check_program
from qicklab.experiments.gate_sequence import Gate
from qicklab.experiments.noise_spectrum import (
    PulseTrainProgram,
    drive_gain_per_mhz,
    save_with_shots,
)

_LOG = "[LevelPopulations]"
# "a": pi pulse on 0-1, "b": pi pulse on 1-2. The sequence without a pulse follows one that hardly
# changes the populations.
ORDERS = ("b", "", "a", "ab", "ba", "aba")
WAITED = (("a", ""), ("a", "ba"), ("ab", ""), ("ab", "ba"))  # pulses before and after a wait
RAMP_CYCLES = 32  # raised-cosine edges of a burst, 74 ns: narrow in frequency
MAX_TONE_CYCLES = 2**16 - 1  # 16-bit length register; longer bursts are a loop of equal pulses
BURST_CLEARANCE_MHZ = 30.0  # from 0-1, 1-2 and the two-photon 0-2 transition, and at least
BURST_CLEARANCE_RABI = 5.0  # this many times the Rabi frequency the burst has on it
SERIES_RATIOS = {"01": "ratio_01", "12": "rate_ratio_12"}  # fitted against the thermometer
SERIES_KEYS = ("p1", "p1_err", "p2", "p2_err", "ratio_01", "ratio_01_err", "ratio_12", "ratio_12_err",
               "rate_ratio_12", "rate_ratio_12_err",
               "gamma_01", "gamma_01_err",
               "gamma_10", "gamma_10_err", "gamma_21", "gamma_21_err", "gamma_12", "gamma_12_err")  # fmt: skip


class LevelProgram(PulseTrainProgram):
    """Sequences are (pulses before the wait, wait in tProc cycles, pulses after it, burst gain).

    Reads cfg beyond PulseTrainProgram: ef_gate, burst_freq, burst_length."""

    def initialize(self):
        super().initialize()
        cfg, ch = self.cfg, self.q_ch
        gen = self.soccfg["gens"][ch]
        ef = Gate(**cfg["ef_gate"])
        wave = ef.pulse(gen["samps_per_clk"], gen["f_fabric"])
        scale = max(1.0, np.abs(wave).max())
        check_gain("ef gain", ef.gain * scale)
        rise = np.sin(np.pi / 2 * (np.arange(RAMP_CYCLES * gen["samps_per_clk"]) + 0.5)
                      / (RAMP_CYCLES * gen["samps_per_clk"])) ** 2  # fmt: skip
        for name, w in (("ef", wave / scale), ("rise", rise), ("fall", rise[::-1])):
            data = w * self.soccfg.get_maxv(ch)
            self.add_envelope(ch, name, idata=np.real(data), qdata=np.imag(data))
        self.ef_us = ef.gate_cycles / gen["f_fabric"]
        # equal parts of the flat top that end on a cycle of both clocks: no gap between them
        clocks = Fraction(gen["f_fabric"] / self.soccfg["tprocs"][0]["f_time"])
        unit = clocks.limit_denominator(1000).numerator
        left = self.us2cycles(cfg["burst_length"], gen_ch=ch)
        self.parts = int(np.ceil(left / (MAX_TONE_CYCLES // unit * unit)))
        self.part_cycles = max(int(round(left / self.parts / unit)), 1) * unit
        self.burst_us = (2 * RAMP_CYCLES + 3 + self.parts * self.part_cycles) / gen["f_fabric"]
        arb = dict(style="arb")
        self.pulses = {
            "a": arb | dict(freq=self.freq2reg(cfg["f_ge"], gen_ch=ch), gain=cfg["pi_gain"], waveform="qubit"),
            "b": arb | dict(freq=self.freq2reg(ef.freq_mhz, gen_ch=ch), gain=int(round(ef.gain * scale)),
                            waveform="ef"),
        }  # fmt: skip

    def _segment(self, **registers):
        self.set_pulse_registers(ch=self.q_ch, phase=0, **registers)
        self.pulse(ch=self.q_ch)

    def _burst(self, gain):
        """Edges and flat part as separate pulses, the flat part from a loop: one constant pulse lasts at
        most MAX_TONE_CYCLES, and on an interpolated generator (axis_sg_int4) qick's flat_top adds a
        silent pulse as long as the flat part, which would hold the first pi pulse back."""
        ch = self.q_ch
        freq = self.freq2reg(self.cfg["burst_freq"], gen_ch=ch)
        self._segment(style="arb", freq=freq, gain=gain, waveform="rise")
        self.sync_all()
        # a constant tone has twice the amplitude of an envelope of the same gain
        flat = int(gain * self.soccfg["gens"][ch]["maxv_scale"] / 2)
        self.set_pulse_registers(
            ch=ch, style="const", freq=freq, phase=0, gain=flat, length=self.part_cycles
        )
        label = f"BURST_{len(self.prog_list)}"
        self.regwi(self.page, self.r_loop, self.parts - 1)
        self.label(label)
        self.pulse(ch=ch)
        self.sync_all()
        self.loopnz(self.page, self.r_loop, label)
        self._segment(style="arb", freq=freq, gain=gain, waveform="fall")
        # empties the output filter of an interpolated generator
        self._segment(style="const", freq=freq, gain=0, length=3)
        self.sync_all()

    def play(self, sequence):
        prep, wait, after, gain = sequence
        if gain:
            self._burst(gain)
        for k, pulse in enumerate(prep + after):
            if k == len(prep):
                self.sync_all(wait)
            # the second pulse on a transition turns about the other axis: what the first one left in
            # superposition then does not change the populations
            phase = self.deg2reg(90 if pulse in (prep + after)[:k] else 0, gen_ch=self.q_ch)
            self.set_pulse_registers(ch=self.q_ch, phase=phase, **self.pulses[pulse])
            self.pulse(ch=self.q_ch)
            self.sync_all()
        if not after:
            self.sync_all(wait)


class LevelPopulations(ExperimentClass):
    """Populations of 0, 1, 2, the rates between them, and the temperature series (module doc)."""

    def acquire(self, progress=False):
        cfg = self.cfg
        cycles = [self.soccfg.us2cycles(t) for t in cfg["waits"]]
        gains = [0, *cfg["burst_gains"]]
        plan = [(prep, 0, "", 0) for prep in ORDERS]
        plan += [(prep, c, after, 0) for c in cycles for prep, after in WAITED]
        plan += [(prep, 0, "", gain) for gain in gains[1:] for prep in ORDERS]
        prog = LevelProgram(self.soccfg, cfg, plan)
        words = check_program(prog, hint="use fewer waits or burst_gains")
        shot_us, f_time = prog.shot_us(), self.soccfg["tprocs"][0]["f_time"]
        ro = cfg["ro_chs"][0]
        offset_us = prog.adc_trig_offset_cycles / f_time
        tone_us = prog.readout_tone_cycles / self.soccfg["gens"][cfg["res_ch"]]["f_fabric"]
        rabi, tone_p1 = np.zeros(len(gains)), np.zeros(len(gains))
        if len(gains) > 1:
            rabi = burst_rabi_mhz(self.soccfg, cfg, gains)
            tone_p1 = tone_excitation(
                rabi, cfg["burst_freq"] - cfg["f_ge"], prog.burst_us, cfg["t1_guess_us"]
            )
        print(
            f"{_LOG} {cfg['shots']} shots of {len(plan)} sequences ({shot_us * 1e-3:.1f} ms): "
            f"{cfg['shots'] * shot_us * 1e-6 / 60:.1f} min; program {words} words"
        )
        iq = acquire_with_retry(
            lambda: LevelProgram(self.soccfg, cfg, plan), self.soc, label="LevelPopulations"
        )
        d = {
            "seq_prep": np.array([s[0] for s in plan]),
            "seq_wait_us": np.array([s[1] for s in plan]) / f_time,
            "seq_after": np.array([s[2] for s in plan]),
            "seq_burst": np.array([gains.index(s[3]) for s in plan]),
            "burst_gains": np.array(gains),
            "burst_us": prog.burst_us if len(gains) > 1 else 0.0,
            "burst_rabi_mhz": rabi,
            "tone_p1": tone_p1,
            "pi_us": prog.pulse_us,
            "ef_us": prog.ef_us,
            "offset_us": offset_us,
            "window_us": prog.readout_window_cycles[ro] / self.soccfg["readouts"][ro]["f_output"],
            "rest_us": tone_us - offset_us + prog.relax_cycles / f_time,
            "shot_us": shot_us,
            "f01_mhz": float(cfg["f_ge"]),
            "f12_mhz": float(cfg["ef_gate"]["freq_mhz"]),
            "mxc_mk": np.nan if cfg["mxc_mk"] is None else float(cfg["mxc_mk"]),
            "shots_i": iq.real.astype(np.float32),
            "shots_q": iq.imag.astype(np.float32),
        }
        self.data = {"config": cfg, "data": d}
        self.save_data()  # the shots are on disk before the analysis
        return self.data

    def analyze(self, data=None, **kwargs):
        """The results from the saved arrays; see qicklab.analysis.level_populations."""
        d = (data or self.data)["data"]
        timing = {
            k: float(d[k])
            for k in ("pi_us", "ef_us", "offset_us", "window_us", "rest_us", "burst_us")
        }
        prep, after = (np.asarray(d[k]).astype(str) for k in ("seq_prep", "seq_after"))
        seq = Sequences(
            prep,
            np.asarray(d["seq_wait_us"], float),
            after,
            np.asarray(d["seq_burst"], int),
            **timing,
        )
        iq = np.asarray(d["shots_i"], float) + 1j * np.asarray(d["shots_q"], float)
        f01, f12, tone = float(d["f01_mhz"]), float(d["f12_mhz"]), d.get("tone_p1", 0.0)
        return analyze_levels(iq, seq, self.cfg["t1_guess_us"], f01, f12, tone)

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (data or self.data)["data"]
        d.update(self.analyze(data))
        self._report(d)
        series = self._series(d) if self.cfg["series"] else None
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axes = plt.subplots(1, 3, figsize=(13, 4), num=figNum, layout="constrained")
        self._plot_clouds(axes[:2], d)
        if series is not None:
            plot_series(axes[2], *series)
        elif d["ok"]:
            for j, key in enumerate(("p1", "p2")):
                y = d[key]
                bars = np.abs([y - d[f"{key}_lo"], d[f"{key}_hi"] - y])
                axes[2].errorbar(
                    d["burst_gains"],
                    y,
                    bars,
                    fmt="o",
                    ms=4,
                    color=f"C{j + 1}",
                    label=f"level {j + 1}",
                )
            axes[2].set(
                xlabel="Burst gain (DAC units)", ylabel="Population (95 % interval)", ylim=(0, None)
            )
            axes[2].legend(frameon=False)
        fig.suptitle(
            self.titlename + ("" if d["ok"] else f"\nno result: {d['reason']}"), fontsize=9
        )
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    def _plot_clouds(self, axes, d):
        i, q = d["shots_i"].ravel(), d["shots_q"].ravel()
        axes[0].hist2d(i, q, bins=100, norm="log", cmap="Greys")
        axes[0].set(xlabel="I (a.u.)", ylabel="Q (a.u.)", aspect="equal")
        if "cloud_i" not in d:
            return
        for level in range(3):
            axes[0].plot(
                d["cloud_i"][level],
                d["cloud_q"][level],
                "o",
                color=f"C{level}",
                label=f"level {level}",
            )
        axes[0].legend(frameon=False)
        names = ("no pulse", "0-1", "1-2, 0-1")
        for k, name in enumerate(names):
            counts = d["axis_counts"][k]
            axes[1].errorbar(
                d["axis_u"], counts, np.sqrt(counts), fmt="o", ms=3, color=f"C{k}", label=name
            )
            axes[1].plot(d["axis_u"], d["axis_model"][k], "-", lw=1, color=f"C{k}")
        axes[1].set(
            xlabel="Signal along 0-1 (a.u.)", ylabel="Shots", yscale="log", ylim=(0.5, None)
        )
        axes[1].legend(frameon=False, title="Pulses")

    @staticmethod
    def _report(d):
        if not d["ok"]:
            print(f"{_LOG} no result: {d['reason']}")
            if "misfit_p" in d:
                print(f"  {_coarse(d)}\n  furthest off: {d['misfit_worst']}\n"
                      "  The numbers of the fit are saved, but they are not the populations.")  # fmt: skip
            return

        for k, gain in enumerate(d["burst_gains"]):
            head = f"after a burst of gain {gain:.0f}" if k else "equilibrium"
            values = (_text(d[p][k], d[f"{p}_err"][k], d[f"{p}_hi"][k]) for p in ("p1", "p2"))
            print("{} {}: p1 {}, p2 {}".format(_LOG, head, *values))
            if k:
                print(_burst_text(d, k))
        for name, key in (
            ("0-1, from p1/p0", "temp_01_mk"),
            ("1-2, from p2/p1", "temp_12_mk"),
            ("1-2, from its rates", "temp_12_rates_mk"),
        ):
            if np.isfinite(d[key]):
                print(f"  temperature of {name}: {d[key]:.1f} +/- {d[key + '_err']:.1f} mK")
            elif np.isfinite(d[key + "_hi"]):
                print(f"  temperature of {name}: below {d[key + '_hi']:.1f} mK (95 %)")
        print(
            f"  rates (1/s): 0-1 {d['gamma_01']:.3g} +/- {d['gamma_01_err']:.2g}, "
            f"1-0 {d['gamma_10']:.4g} +/- {d['gamma_10_err']:.2g}, 2-1 {d['gamma_21']:.4g} +/- "
            f"{d['gamma_21_err']:.2g}, 1-2 {_text(d['gamma_12'], d['gamma_12_err'], d['gamma_12_hi'])}\n"
            f"  clouds 0-1 {d['separation_01']:.1f}, 1-2 {d['separation_12']:.1f} widths apart; pulse errors "
            f"0-1 {d['pi_error'][0]:.3f}, 1-2 {d['ef_error'][0]:.3f}; chi^2 per degree of freedom {d['chi2']:.2f}\n"
            f"  {_coarse(d)}\n  {_gap_text(d)}"
        )  # fmt: skip
        if d["warnings"]:
            print(f"  WARNING: {d['warnings']}")

    def _series(self, d):
        """Add this record to the series file and fit all of its records; returns (records, fits)."""
        path = os.path.join(self.outerFolder + self.path, f"{self.cfg['series']}.jsonl")
        if d["ok"]:
            row = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "file": self.fname, "mxc_mk": float(d["mxc_mk"]),
                   "f01_mhz": d["f01_mhz"], "f12_mhz": d["f12_mhz"]}  # fmt: skip
            row |= {k: float(np.atleast_1d(d[k])[0]) for k in SERIES_KEYS}
            with open(path, "a", encoding="utf-8") as fid:
                fid.write(json.dumps(row) + "\n")
        records = read_series(path)
        fits = analyze_series(records)
        d.update({f"series_{name}_{k}": v for name, fit in fits.items() for k, v in fit.items()})
        for name, fit in fits.items():
            floor = f"no floor given: {fit['reason']}"
            if not fit["reason"]:
                floor = f"floor {_text(fit['floor'], fit['floor_err'], fit['floor_hi'])} photons"
            share = (
                f"share that follows the thermometer {fit['share']:.2f} +/- {fit['share_err']:.2f}"
            )
            if np.isnan(fit["share"]):
                share = "the thermometer is not tested below three temperatures"
            print(f"{_LOG} series '{self.cfg['series']}', {name}: {floor}; chi^2 per degree of freedom "
                  f"{fit['chi2']:.1f}; {share}")  # fmt: skip
        return records, fits

    def save_data(self, data=None):
        """Results via h5_array; the shots once, as float32 (sequence, shot)."""
        print(f"Saving {self.fname}")
        with self.datafile() as f:
            save_with_shots(f, (data or self.data)["data"])
            write_h5_provenance(f, self)


def _text(value, err, hi):
    seen = value > SEEN_SIGMA * err
    return f"{value:.3g} +/- {err:.2g}" if seen else f"below {hi:.2g} (95 %)"


def _coarse(d):
    """The coarse test in words, with what it cannot see."""
    text = (f"shots sorted by the nearest cloud against the fit: chi^2 {d['misfit_chi2']:.0f} for "
            f"{d['misfit_chi2_mean']:.0f}, probability {d['misfit_p']:.1g} (no result below {MISFIT_P:g})")  # fmt: skip
    if np.shape(d["misfit_share"])[1] < 3:
        text += ("\n  NOT TESTED: 2 lies on the cloud of 0 or 1, so a readout that excites the qubit "
                 "does not show here; repeat with half the readout power")  # fmt: skip
    return text


def _gap_text(d):
    """p2/p1 against the ratio of the rates, whatever the verdict."""
    if not np.isfinite(d["ratio_gap_12"]):
        return "p2/p1 against the ratio of the 1-2 rates: not tested, p1 is not seen"
    seen = abs(d["ratio_gap_12"]) > SEEN_SIGMA * d["ratio_gap_12_err"]
    return (f"p2/p1 minus the ratio of the 1-2 rates: {d['ratio_gap_12']:+.3g} +/- {d['ratio_gap_12_err']:.2g} "
            f"(95 %: {d['ratio_gap_12_lo']:+.2g} to {d['ratio_gap_12_hi']:+.2g})"
            + (", not a ladder" if seen else "; a channel beside the ladder within these limits stays hidden"))  # fmt: skip


def _burst_text(d, k):
    """What burst k changed: populations, with the pulse errors after it, and the verdict."""
    change = ", ".join(
        f"{p} {d[p + '_change'][k]:+.2g} +/- {d[p + '_change_err'][k]:.2g}" for p in ("p1", "p2")
    )
    tone = float(np.broadcast_to(d.get("tone_p1", 0.0), np.shape(d["p1"]))[k])
    if d["heated"][k]:
        verdict = "POPULATIONS RISE by more than the tone alone may excite"
    elif d["rise_unclear"][k]:
        verdict = "p1 RISES, HEAT OR THE TONE ITSELF: repeat with the tone twice as far away"
    else:
        verdict = "no rise seen"
    return (f"  change by the burst: {change}: {verdict}. The tone alone may excite p1 = {tone:.1g} (estimate: white "
            f"dephasing, T_phi = T1)\n  pulse errors after it: 0-1 {d['pi_error'][k]:.3f}, 1-2 {d['ef_error'][k]:.3f}")  # fmt: skip


def read_series(path):
    """The records of a series file, one dict per run."""
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as fid:
        return [json.loads(line) for line in fid if line.strip()]


def analyze_series(records):
    """{"01": fit, "12": fit}: p1/p0 and the ratio of the 1-2 rates against the thermometer."""
    fits = {}
    for name, key in SERIES_RATIOS.items():
        if len(records) >= 2:
            t, y, err = ([r[k] for r in records] for k in ("mxc_mk", key, f"{key}_err"))
            fits[name] = fit_floor(t, records[0][f"f{name}_mhz"] * 1e-3, y, err)
    return fits


def plot_series(ax, records, fits):
    for (name, key), color in zip(SERIES_RATIOS.items(), ("C1", "C2"), strict=True):
        t, y, err = ([r[k] for r in records] for k in ("mxc_mk", key, f"{key}_err"))
        ax.errorbar(t, y, err, fmt="o", ms=4, color=color, label=f"{name[0]}-{name[1]}")
        if name in fits:
            fine = np.linspace(0.8 * min(t), 1.05 * max(t), 200)
            thermal = photons(records[0][f"f{name}_mhz"] * 1e-3, fine)
            for n, style in ((thermal, ":"), (thermal + fits[name]["floor"], "-")):
                ax.plot(fine, n / (1 + n), style, lw=1, color=color)
    ax.set(xlabel="Thermometer (mK)", ylabel="Up rate / down rate", yscale="log")
    ax.legend(frameon=False)


def burst_rabi_mhz(soccfg, cfg, gains):
    """Rabi frequency the bursts would have on resonance with 0-1, from the area of the pi pulse."""
    return np.asarray(gains, float) / (2 * drive_gain_per_mhz(soccfg, cfg))


def tone_excitation(rabi_mhz, detuning_mhz, length_us, t1_us):
    """p1 that an off-resonant tone makes without heating anything: white dephasing (T_phi = T1
    assumed) moves the qubit between the states that the tone dresses. It saturates within T1."""
    up = 0.5 * rabi_mhz**2 / (rabi_mhz**2 + detuning_mhz**2) / t1_us
    total = 2 * up + 1 / t1_us
    return up / total * (1 - np.exp(-total * length_us))


def check_burst(freq_mhz, f01_mhz, f12_mhz, gains, rabi_mhz=0.0):
    """A burst must not drive the qubit: raise near 0-1, 1-2 and the two-photon 0-2 transition.
    rabi_mhz: of the strongest burst on 0-1."""
    if any(not 0 < g <= GAIN_MAX or int(g) != g for g in gains):
        raise ValueError(
            f"burst_gains must be whole numbers in 1..{GAIN_MAX}; gain 0 is always played"
        )
    double = 2**0.5 * rabi_mhz**2 / max(abs(f12_mhz - f01_mhz), 1.0)
    for name, f, rabi in (
        ("0-1", f01_mhz, rabi_mhz),
        ("1-2", f12_mhz, 2**0.5 * rabi_mhz),
        ("two-photon 0-2", (f01_mhz + f12_mhz) / 2, double),
    ):
        least = max(BURST_CLEARANCE_MHZ, BURST_CLEARANCE_RABI * rabi)
        if abs(freq_mhz - f) < least:
            raise ValueError(
                f"burst_freq = {freq_mhz} MHz is {abs(freq_mhz - f):.0f} MHz from the {name} transition at "
                f"{f:.1f} MHz: the strongest burst (Rabi frequency {rabi:.0f} MHz) has to stay {least:.0f} MHz away"
            )
