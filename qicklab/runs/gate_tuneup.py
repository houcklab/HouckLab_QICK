"""Tune-up of short pi/2 pulses over gate times, and the EF pi pulse calibration."""

import json
from dataclasses import asdict, replace

import numpy as np

from qicklab.core.config import GAIN_MAX
from qicklab.core.experiment import finish
from qicklab.core.schedule import GAUSS_STD_PER_SIGMA
from qicklab.experiments.gate_sequence import Gate
from qicklab.experiments.gate_tuneup import EFCalibration, GateTuneup


def _area_gain(ctx, gate_cycles):
    """pi/2 gain of a raised cosine with the area of the qubit's calibrated Gaussian pi/2 pulse."""
    area = GAUSS_STD_PER_SIGMA * ctx.qubit_sigma * np.sqrt(2 * np.pi) + (ctx.qubit_flattop or 0.0)
    clock_mhz = ctx.soccfg["gens"][ctx.config["qubit_ch"]]["f_fabric"]
    return ctx.pi2_gain * area * 2 * clock_mhz / gate_cycles


def _read_gates(source):
    """{"gates": [...], "ef": ...} from a file these steps wrote; a dict is returned as it is."""
    if isinstance(source, str):
        with open(source, encoding="utf-8") as fid:
            return json.load(fid)
    return source


def _write_gates(inst, gates, ef, results):
    """The hand-over file next to the data of `inst`; clifford_rb takes its path as `gates`."""
    path = inst.fname.removesuffix(".h5") + "_gates.json"
    with open(path, "w", encoding="utf-8") as fid:
        json.dump({"gates": gates, "ef": ef, "results": results}, fid, indent=1)
    return path


def _start_gate(ctx, p, gate_cycles, anharm_mhz):
    """First guess at one gate time: pulse area of the ordinary pi/2 pulse, or of p["start"]."""
    if p["start"] is None:
        gain, given = _area_gain(ctx, gate_cycles), Gate(
            float(ctx.qubit_frequency_center), 1, gate_cycles, drag=1.0, anharm_mhz=anharm_mhz
        )  # fmt: skip
    else:
        given = Gate(**p["start"])
        gain = given.gain * given.gate_cycles / gate_cycles
    if gain > GAIN_MAX:
        raise ValueError(
            f"gate_tuneup: a pi/2 pulse of {gate_cycles} cycles needs gain {gain:.0f}, the DAC ends at "
            f"{GAIN_MAX}: raise the drive power or use a longer pulse"
        )
    # the phase error of a pulse of given angle goes with its drive strength squared times its length
    return replace(given, gain=max(1, round(gain)), gate_cycles=int(gate_cycles),
                   idle_cycles=int(p["idle_cycles"]),
                   vz_deg=given.vz_deg * given.gate_cycles / gate_cycles)  # fmt: skip


def run_gate_tuneup(ctx, tuneup_params):
    """Tune the gate at each gate time; returns the list of results and writes the hand-over file.

    One result per gate time: {"gate": Gate fields, "status", "reason", "error", "error_err",
    "file"}. docs/experiments/gate_tuneup.md
    """
    p = tuneup_params
    ef = p["ef"] and _read_gates(p["ef"])
    ef = ef and ef.get("ef", ef)
    anharm_mhz = p["anharm_mhz"]
    if anharm_mhz is None and ef:
        anharm_mhz = ef["freq_mhz"] - ctx.qubit_frequency_center
    if anharm_mhz is None and p["start"] is None:
        raise ValueError("gate_tuneup: give anharm_mhz, or ef from the EF calibration")
    clock_mhz = ctx.soccfg["gens"][ctx.config["qubit_ch"]]["f_fabric"]
    starts = [_start_gate(ctx, p, n, anharm_mhz) for n in np.atleast_1d(p["gate_cycles"]).tolist()]
    results, first = [], None
    for start in starts:
        print(f"[gate_tuneup] {start.gate_cycles} cycles = {1e3 * start.gate_cycles / clock_mhz:.2f} ns, "
              f"start {start.freq_mhz:.3f} MHz, gain {start.gain}")  # fmt: skip
        cfg = ctx.working_config(
            {
                "start_gate": asdict(start),
                "ef_gate": asdict(Gate(**ef)) if ef else None,
                "shots": p["shots"],
                "tune_rounds": p["rounds"],
                "relax_delay": p["relax_delay"],
            }
        )
        inst = GateTuneup(
            path="GateTuneup", cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder
        )
        data = GateTuneup.acquire(inst)
        finish(GateTuneup, inst, data, plotDisp=False)
        ctx.soc.reset_gens()
        results.append({"gate": asdict(inst.gate), "status": inst.status, "reason": inst.reason,
                        "error": inst.error, "error_err": inst.error_err, "file": inst.fname})  # fmt: skip
        first = first or inst
        usable = [r["gate"] for r in results if r["status"] != "failed"]
        path = _write_gates(first, usable, cfg["ef_gate"], results)
    print(f"[gate_tuneup] {len(usable)} of {len(results)} gate settings in {path}")
    for r in results:
        g = r["gate"]
        print(f"  {g['gate_cycles']:3d} cycles: {r['status']:14s} error {r['error']:.2e} +- "
              f"{r['error_err']:.1e} per gate {r['reason']}")  # fmt: skip
    return results


def run_ef_calibration(ctx, ef_params):
    """Anharmonicity and EF pi pulse of the qubit; returns {"ef", "anharm_mhz", "file"}.

    docs/experiments/gate_tuneup.md
    """
    p = ef_params
    if p["anharm_mhz"] is None:
        raise ValueError("ef_calibration: give anharm_mhz, a guess within ef_span_mhz")
    f_ge, n = float(ctx.qubit_frequency_center), int(p["ef_cycles"])
    pulse_us = n / ctx.soccfg["gens"][ctx.config["qubit_ch"]]["f_fabric"]
    if abs(p["anharm_mhz"]) < p["ef_span_mhz"] + 1.5 / pulse_us:
        raise ValueError(f"ef_calibration: the 0-1 line at anharm_mhz=0 lies in or next to the sweep "
                         f"({p['anharm_mhz']:g} +- {p['ef_span_mhz']:g} MHz) and would be taken for the 1-2 line: "
                         "correct anharm_mhz or give a smaller ef_span_mhz")  # fmt: skip
    pi2_gain = _area_gain(ctx, n)
    if np.sqrt(2) * pi2_gain > GAIN_MAX:
        need = int(np.ceil(np.sqrt(2) * pi2_gain * n / GAIN_MAX))
        raise ValueError(f"ef_calibration: a 1-2 pi pulse of {n} cycles needs more than the full gain, "
                         f"give ef_cycles={need} or more")  # fmt: skip
    ge = Gate(f_ge, round(pi2_gain), n, anharm_mhz=p["anharm_mhz"])
    # a pi pulse is two pi/2; the 1-2 matrix element is sqrt(2) times the 0-1 one
    ef = Gate(f_ge + p["anharm_mhz"], round(np.sqrt(2) * pi2_gain), n)
    cfg = ctx.working_config(
        {
            "ge_gate": asdict(ge),
            "ef_gate": asdict(ef),
            "ef_span_mhz": p["ef_span_mhz"],
            "ef_points": p["ef_points"],
            "shots": p["shots"],
            "relax_delay": p["relax_delay"],
        }
    )
    inst = EFCalibration(
        path="EFCalibration", cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder
    )
    data = EFCalibration.acquire(inst)
    finish(EFCalibration, inst, data, plotDisp=False)
    ctx.soc.reset_gens()
    result = {"ef": None, "anharm_mhz": float(inst.anharm_mhz), "file": inst.fname}
    if inst.ef is not None:
        result["ef"] = asdict(inst.ef)
        result["file"] = _write_gates(inst, [], result["ef"], [])
        print(f"[ef_calibration] EF pulse in {result['file']}")
    return result
