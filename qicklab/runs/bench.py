"""Bench measurements of the RFSoC outputs in a cable loop: no refrigerator, no qubit."""

from qicklab.core.experiment import finish
from qicklab.experiments.cw_tones import OutputHold
from qicklab.experiments.output_drift import OutputDrift
from qicklab.experiments.output_noise import OutputNoise


def _bench_cfg(ctx, params):
    """The step's parameters as cfg; out_ch / out_nqz / ro_chs None fall back to the board's."""
    cfg = ctx.working_config(dict(params))
    for key, default in (
        ("out_ch", cfg["qubit_ch"]),
        ("out_nqz", cfg["qubit_nqz"]),
        ("ro_chs", ctx.config["ro_chs"]),
    ):
        if cfg.get(key) is None:
            cfg[key] = default
    cfg["ro_chs"] = list(cfg["ro_chs"])
    return cfg


def _run(cls, path, ctx, params):
    cfg = _bench_cfg(ctx, params)
    inst = cls(path=path, cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder)
    data = cls.acquire(inst)
    finish(cls, inst, data, plotDisp=False, figNum=1)
    ctx.soc.reset_gens()
    return data


def run_output_noise(ctx, noise_params):
    """docs/experiments/output_noise.md"""
    return _run(OutputNoise, "OutputNoise", ctx, noise_params)


def run_output_drift(ctx, drift_params):
    """docs/experiments/output_drift.md"""
    return _run(OutputDrift, "OutputDrift", ctx, drift_params)


def run_output_hold(ctx, hold_params):
    """docs/experiments/cw_tones.md#output_hold"""
    keys = ("out_chs", "out_freqs", "out_gain", "out_nqz")
    cfg = ctx.working_config({k: hold_params[k] for k in keys})
    if cfg["out_nqz"] is None:
        cfg["out_nqz"] = cfg["qubit_nqz"]
    inst = OutputHold(
        path="OutputHold", cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder
    )
    return inst.acquire(hold_s=hold_params["hold_s"])
