"""Randomized benchmarking against gate time and idle time."""

import json
from dataclasses import asdict

import numpy as np

from qicklab.core.config import GAIN_MAX
from qicklab.core.experiment import finish
from qicklab.core.schedule import GAUSS_STD_PER_SIGMA
from qicklab.experiments.clifford_rb import CliffordRB
from qicklab.experiments.gate_sequence import Gate

# 46 ns: slow enough to leave 0-1 and 2-3 alone at an anharmonicity of 200 MHz. Longer on a weak line
_EF_CYCLES = 20


def _area_gain(ctx, gate_cycles, clock_mhz):
    """pi/2 gain of a raised cosine with the area of the qubit's calibrated Gaussian pi/2 pulse."""
    std = GAUSS_STD_PER_SIGMA * ctx.qubit_sigma
    area = ctx.pi2_gain * (std * np.sqrt(2 * np.pi) + (ctx.qubit_flattop or 0.0))
    return area * 2 * clock_mhz / gate_cycles


def rb_gates(ctx, p):
    """(gate settings, 1-2 pulse or None) from the tune-up's list or file, or from the step's numbers."""
    if p["gates"] is not None:
        if p["gate_cycles"] is not None:
            raise ValueError("clifford_rb: give gates or gate_cycles, not both")
        extra = [k for k in ("idle_cycles", "drag", "detuning_mhz", "vz_deg") if np.any(p[k])]
        extra += [k for k in ("gain", "anharm_mhz") if p[k] is not None]
        if extra:
            raise ValueError(
                f"clifford_rb: {', '.join(extra)} would be ignored, the settings and the 1-2 pulse come "
                "from gates. For an idle scan tune at each idle time; for the leakage take the file of a "
                "tune-up with ef"
            )
        found = p["gates"]
        if isinstance(found, str):
            with open(found, encoding="utf-8") as fid:
                found = json.load(fid)
        if isinstance(found, dict):  # {"gates": [...], "ef": {...} or null}, as gate_tuneup writes
            ef = found["ef"] and Gate(**found["ef"])
            return [Gate(**g) for g in found["gates"]], ef
        return [Gate(**g) for g in found], None
    if p["gate_cycles"] is None:
        raise ValueError("clifford_rb: give gate_cycles, or gates from the tune-up")
    if p["anharm_mhz"] is None and p["drag"]:
        raise ValueError("clifford_rb: drag needs anharm_mhz")
    clock = ctx.soccfg["gens"][ctx.config["qubit_ch"]]["f_fabric"]
    lengths, idles = np.atleast_1d(p["gate_cycles"]), np.atleast_1d(p["idle_cycles"])
    gates = []
    for n in lengths:
        gain = _area_gain(ctx, n, clock)
        if p["gain"] is not None:  # given for the first length; the others get the same area
            gain = p["gain"] * lengths[0] / n
        if gain > GAIN_MAX:
            raise ValueError(
                f"clifford_rb: a pi/2 pulse of {n} cycles needs a gain of {gain:.0f} > {GAIN_MAX}: "
                f"{20 * np.log10(gain / GAIN_MAX):.0f} dB more drive at the qubit, or a longer pulse"
            )
        gates += [
            Gate(
                freq_mhz=float(ctx.qubit_frequency_center),
                gain=int(round(gain)),
                gate_cycles=int(n),
                idle_cycles=int(idle),
                drag=p["drag"],
                detuning_mhz=p["detuning_mhz"],
                vz_deg=p["vz_deg"],
                **({} if p["anharm_mhz"] is None else {"anharm_mhz": p["anharm_mhz"]}),
            )
            for idle in idles
        ]
    if p["anharm_mhz"] is None:
        return gates, None
    # pi pulse on 1-2, whose matrix element is sqrt(2) times that of 0-1: 2 / sqrt(2) times the area
    area = np.sqrt(2) * gates[0].gain * gates[0].gate_cycles
    n = max(_EF_CYCLES, int(np.ceil(area / GAIN_MAX)))
    return gates, Gate(ctx.qubit_frequency_center + p["anharm_mhz"], int(area / n), n)


def run_clifford_rb(ctx, rb_params):
    """One saved record per gate setting; returns their data. docs/experiments/clifford_rb.md"""
    gates, ef = rb_gates(ctx, rb_params)
    records = []
    for gate in gates:
        cfg = ctx.working_config(
            {
                "gate": asdict(gate),
                "ef_gate": asdict(ef) if ef else None,
                "ef_from_guess": rb_params["gates"] is None,
                "rb_lengths": rb_params["lengths"],
                "rb_circuits": rb_params["circuits"],
                "purity_circuits": rb_params["purity_circuits"],
                "shots": rb_params["shots"],
                "passes": rb_params["passes"],
                "seed": rb_params["seed"],
                "relax_delay": rb_params["relax_delay"],
                "t1_guess_us": rb_params["t1_us"],
                "t2_guess_us": rb_params["t2_us"],
            }
        )
        inst = CliffordRB(
            path="CliffordRB", cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder
        )
        data = CliffordRB.acquire(inst)
        finish(CliffordRB, inst, data, plotDisp=False)
        ctx.soc.reset_gens()
        records.append(data)
    return records
