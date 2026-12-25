"""Randomized benchmarking of one gate setting: docs/experiments/clifford_rb.md."""

import traceback

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.clifford_rb import (
    GATES_PER_CLIFFORD,
    SHORT,
    Circuits,
    analyze_record,
    calibrate_readout,
    carried_over,
    choose_lengths,
    circuit_set,
    coherence_limit,
    leakage_model,
    left_over,
)
from qicklab.core.experiment import ExperimentClass
from qicklab.experiments.gate_sequence import Gate, encode_sequence, max_gates, play_sequences

_IDLE_FRACTIONS = (0.0, 0.25, 0.5, 1.0, 2.0)  # idle times of the T1 and echo sequences, in T1


def calibration_sequences(gate, ef):
    """Prepared states 0, 1 and, with the 1-2 pulse `ef`, 2; they are played in every program."""
    return [(gate, []), (gate, ["X", "X"])] + ([(gate, ["X", "X", "EF"])] if ef else [])


def coherence_sequences(gate, slot_us, t1_us):
    """(idle times in us, sequences): T1, its asymptote, echo along +x and along -x."""
    halves = np.unique(np.round(np.array(_IDLE_FRACTIONS) * t1_us / slot_us / 2).astype(int))
    decay = [["X", "X", *["I"] * (2 * n)] for n in halves] + [[]]
    echo = [["X", *["I"] * n, "X", "X", *["I"] * n, last] for last in ("X", "-X") for n in halves]
    return 2 * halves * slot_us, [(gate, names) for names in decay + echo]


class CliffordRB(ExperimentClass):
    """Standard, leakage and purity RB with the readout calibration, T1 and echo interleaved."""

    def acquire(self, progress=False):
        cfg = self.cfg
        gate = Gate(**cfg["gate"])
        ef = Gate(**cfg["ef_gate"]) if cfg["ef_gate"] else None
        slot_us = gate.slot_cycles / self.soccfg["gens"][cfg["qubit_ch"]]["f_fabric"]
        calibration = calibration_sequences(gate, ef)
        longest = max_gates(self.soccfg, gate, calibration, ef)
        # the pulse count of a random circuit scatters by 0.82 per Clifford: 5 sigma of room
        longest = int((longest - 5 * np.sqrt(longest / GATES_PER_CLIFFORD)) / GATES_PER_CLIFFORD)
        lengths = purity_lengths = cfg["rb_lengths"]
        if lengths is None:
            limit = coherence_limit(slot_us, cfg["t1_guess_us"], cfg["t2_guess_us"])
            lengths = choose_lengths(1.5 * limit, longest, short=SHORT)
            purity_lengths = choose_lengths(1.5 * limit, longest)
        purity_lengths = np.unique(np.maximum(1, np.asarray(purity_lengths, dtype=int) // 2))
        if not cfg["purity_circuits"]:
            purity_lengths = ()
        circuits = circuit_set(
            lengths,
            cfg["rb_circuits"],
            purity_lengths,
            cfg["purity_circuits"],
            cfg["seed"],
            paired=True,
        )
        t_us, coherence = coherence_sequences(gate, slot_us, cfg["t1_guess_us"])
        n_cal, n_coh = len(calibration), len(coherence)
        sequences = calibration + coherence + [(gate, names) for names in circuits.names]
        kept = {}
        try:
            iq, info = play_sequences(
                self.soc,
                self.soccfg,
                cfg,
                sequences,
                cfg["shots"],
                ef=ef,
                passes=cfg["passes"],
                seed=cfg["seed"],
                every=range(n_cal),
                progress=progress,
                kept=kept,
            )
        except BaseException:  # Ctrl-C or the board: hours of shots may be there
            if kept.get("played"):
                texts = np.array([encode_sequence(names) for _, names in sequences])
                shots = {k: np.concatenate(kept[k], axis=None) for k in ("played", "iq_played")}
                self.save_data({"data": {**shots, "sequence": texts, "slot_us": slot_us}})
                print("[clifford_rb] stopped: the shots so far are saved without a result")
            raise
        self.data = {
            "config": cfg,
            "data": {
                "iq_calibration": np.array(iq[:n_cal]),
                "iq_coherence": np.array(iq[n_cal : n_cal + n_coh]),
                "iq_circuits": np.array(iq[n_cal + n_coh :]),
                "idle_us": t_us,
                "slot_us": slot_us,
                "relax_us": cfg["relax_delay"],
                "ef_from_guess": ef is not None and bool(cfg["ef_from_guess"]),
                "sequence": np.array([encode_sequence(names) for names in circuits.names]),
                "cliffords": circuits.m,
                "target": circuits.target,
                "tomography_axis": circuits.axis,
                "circuit": circuits.circuit,
                "played": np.asarray(info.get("played", ()), dtype=int),
                "n_programs": len(info["programs"]),
                "longest_cliffords": longest,
            },
        }
        return self.data

    def analyze(self, data=None, **kwargs):
        """The error budget from the saved arrays; see qicklab.analysis.clifford_rb."""
        d = (self.data if data is None else data)["data"]
        readout = calibrate_readout(*d["iq_calibration"])
        n = len(d["idle_us"])
        coherence = {
            "t_us": d["idle_us"],
            "iq_t1": d["iq_coherence"][: n + 1],
            "iq_plus": d["iq_coherence"][n + 1 : 2 * n + 1],
            "iq_minus": d["iq_coherence"][2 * n + 1 :],
        }
        circuits = Circuits(None, d["cliffords"], d["target"], d["tomography_axis"], d["circuit"])
        left = np.nan, np.nan
        if np.size(d.get("played", ())) and readout.assign[0, 0] - readout.assign[0, 1] > 0.2:
            every = [*d["iq_calibration"], *d["iq_coherence"], *d["iq_circuits"]]
            left = left_over(carried_over(every, np.asarray(d["played"], dtype=int), readout))
        out = analyze_record(
            d["iq_circuits"],
            circuits,
            readout,
            float(d["slot_us"]),
            coherence,
            d.get("relax_us"),
            left,
        )
        if out["leakage_ok"] and d.get("ef_from_guess", False):
            text = (
                "leakage and total are right only if anharm_mhz is within 3 MHz: a prepared 2 that is "
                "half 1 makes leakage read too high. ef_calibration measures it"
            )
            out["conditional"] = "; ".join(filter(None, (out["conditional"], text)))
        out.update(assignment=readout.assign, reads_two=readout.reads_two)
        return out

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        data = self.data if data is None else data
        d = data["data"]
        try:
            fit = self.analyze(data)
        except Exception as err:  # the shots are saved without a result
            traceback.print_exc()
            fit = {"rb_ok": False, "leakage_ok": False, "purity_ok": False, "notes": repr(err)}
        d.update(fit)
        print(report(fit, self.cfg["gate"], float(d["slot_us"])))
        fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), num=figNum, clear=True)
        if "lengths" in fit:
            _plot(axes, fit)
        fig.suptitle(f"{self.titlename}, slot {1e3 * float(d['slot_us']):.1f} ns")
        fig.tight_layout()
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    def save_data(self, data=None):
        print(f"Saving {self.fname}")
        super().save_data(data=(self.data if data is None else data)["data"])


def report(fit, gate, slot_us):
    """The error budget of one record as text."""
    lines = [
        f"[clifford_rb] {gate['gate_cycles']} + {gate['idle_cycles']} cycles, slot {1e3 * slot_us:.2f} ns"
    ]
    for name in ("error", "incoherent", "coherent", "leakage"):
        if np.isfinite(fit.get(f"{name}_per_gate", np.nan)):
            value, err = fit[f"{name}_per_gate"], fit[f"{name}_per_gate_err"]
            text = f"  {name:10s} {value:9.2e} +- {err:.1e} per gate"
            if name == "leakage":
                text += f" (below {fit['leakage_per_gate_upper95']:.1e} at 95 %)"
            if name == "error" and np.isfinite(fit.get("error_per_gate_high", np.nan)):
                text += (f" ({fit['error_per_gate_low']:.2e} to {fit['error_per_gate_high']:.2e}, "
                         "depending on how |2> is read)")  # fmt: skip
            lines.append(text)
    if fit.get("conditional"):
        lines.append(f"  {fit['conditional']}")
    if fit.get("coherence_ok"):
        lines.append(
            f"  limit      {fit['coherence_limit_per_gate']:9.2e} +- "
            f"{fit['coherence_limit_per_gate_err']:.1e} from T1 = {fit['t1_us']:.3g} us, "
            f"T2E = {fit['t2e_us']:.3g} us,"
        )
        lines.append(f"             without heating to |2>: {fit['heating_per_percent']:.1e} more, all "
                     "leakage, for each 1 % of thermal population")  # fmt: skip
    return "\n".join([*lines, f"  {fit['notes']}"])


def _plot(axes, fit):
    x = fit["lengths"]
    fine = np.linspace(0, x.max(), 200)
    axes[0].errorbar(x, fit["contrast"], fit["contrast_err"], fmt="o", ms=4)
    if "contrast_fit" in fit:
        r, B = fit["contrast_fit"]
        axes[0].plot(fine, B * (1 - 2 * r) ** fine, "k-", lw=1)
    axes[0].set(xlabel="Cliffords", ylabel="Contrast", title=_title(fit, "error"))
    axes[1].errorbar(x, fit["outside"], fit["outside_err"], fmt="o", ms=4)
    if "leakage_fit" in fit:
        axes[1].plot(fine, leakage_model(fine, *fit["leakage_fit"]), "k-", lw=1)
    axes[1].set(xlabel="Cliffords", ylabel="Population outside 0, 1", title=_title(fit, "leakage"))
    if "purity" in fit:
        axes[2].errorbar(fit["purity_lengths"], fit["purity"], fit["purity_err"], fmt="o", ms=4)
        r, B = fit["purity_fit"]
        fine = np.linspace(0, fit["purity_lengths"].max(), 200)
        axes[2].plot(fine, B * (1 - 2 * r) ** (2 * fine), "k-", lw=1)
    axes[2].set(xlabel="Cliffords", ylabel="Purity", title=_title(fit, "incoherent"))


def _title(fit, name):
    return f"{name} {fit[f'{name}_per_gate']:.2e} ± {fit[f'{name}_per_gate_err']:.1e}"
