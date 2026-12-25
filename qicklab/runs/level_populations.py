"""Populations of levels 0, 1 and 2 against temperature or after a burst, and the 1-2 heating rate."""

import json
from dataclasses import asdict

import numpy as np

from qicklab.analysis.level_populations import check_reading
from qicklab.core.experiment import finish
from qicklab.experiments.gate_sequence import Gate
from qicklab.experiments.level_populations import LevelPopulations, burst_rabi_mhz, check_burst

WAITS_IN_T1 = (0.3, 1.0)
MIN_RELAX_IN_T1 = 3.0


def _ef_gate(source):
    """The 1-2 pi pulse from the file or the result of ef_calibration, or from its own numbers."""
    if isinstance(source, str):
        with open(source, encoding="utf-8") as fid:
            source = json.load(fid)
    source = source and source.get("ef", source)
    if not source:
        raise ValueError("level_populations: give ef, the 1-2 pi pulse from R.ef_calibration")
    return asdict(Gate(**source))


def run_level_populations(ctx, LP_params):
    """Shots of all orders of a 0-1 and a 1-2 pi pulse, with waits and after bursts; populations and
    rates from one fit. Returns the data dict. Keys: docs/experiments/level_populations.md
    """
    p = LP_params
    t1_us, ef = float(p["t1_us"]), _ef_gate(p["ef"])
    waits = [f * t1_us for f in WAITS_IN_T1] if p["waits"] is None else p["waits"]
    waits = np.unique(np.atleast_1d(np.asarray(waits, float)))
    if waits.size < 2 or not np.all(waits > 0):
        raise ValueError(f"waits must be two or more positive times in us, got {waits}")
    relax = 5 * t1_us if p["relax_delay"] is None else float(p["relax_delay"])
    if relax < MIN_RELAX_IN_T1 * t1_us:
        raise ValueError(
            f"relax_delay {relax:g} us is shorter than {MIN_RELAX_IN_T1:g} T1 = {3 * t1_us:g} us"
        )
    gains = [] if p["burst_gains"] is None else np.unique(p["burst_gains"]).tolist()
    if gains:
        if p["burst_freq"] is None or not p["burst_length"] > 0:
            raise ValueError("a burst needs burst_freq and a burst_length above zero")
        check_burst(p["burst_freq"], ctx.qubit_frequency_center, ef["freq_mhz"], gains)
    if p["mxc_mk"] is not None:
        check_reading(p["mxc_mk"])
    elif p["series"]:
        raise ValueError("a series needs mxc_mk, the thermometer reading of this run in mK")
    cfg = ctx.working_config(
        {
            "shots": int(p["shots"]),
            "relax_delay": relax,
            "f_ge": ctx.qubit_frequency_center,
            "sigma": ctx.qubit_sigma,
            "pi_gain": ctx.qubit_gain,
            "pi2_gain": ctx.pi2_gain,
            "flattop_length": ctx.qubit_flattop,
            "ef_gate": ef,
            "t1_guess_us": t1_us,
            "waits": waits,
            "burst_gains": [int(g) for g in gains],
            "burst_freq": p["burst_freq"],
            "burst_length": p["burst_length"],
            "mxc_mk": p["mxc_mk"],
            "series": p["series"],
        }
    )
    if gains:
        rabi = float(burst_rabi_mhz(ctx.soccfg, cfg, gains[-1]))
        check_burst(p["burst_freq"], cfg["f_ge"], ef["freq_mhz"], gains, rabi)
    inst = LevelPopulations(
        path="LevelPopulations",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )
    data = inst.acquire()
    finish(LevelPopulations, inst, data, plotDisp=p["plot_disp"])
    ctx.soc.reset_gens()
    return data
