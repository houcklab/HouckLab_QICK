"""Studies on a charge-parity detector: switches hidden in a read, recovery after a pulse."""

import numpy as np

from qicklab.core.config import check_gain
from qicklab.core.experiment import finish
from qicklab.experiments.hidden_share import HiddenShare
from qicklab.experiments.parity_recovery import ParityRecovery

MIN_BLOCK_SHOTS = 2000  # a shorter block spends its time on loading the program


def run_hidden_share(ctx, HS_params):
    """Undriven reads over read length x readout gain, interleaved in blocks; the hidden share of
    the parity switches at every setting. Returns the data dict. The charge bias stays where it is:
    park it where the two parities are far apart. Keys: docs/experiments/hidden_share.md
    """
    cfg = ctx.working_config({"relax_delay": float(HS_params["relax_delay"])})
    gains = HS_params["gains"]
    plan = {
        "read_lengths": np.atleast_1d(np.asarray(HS_params["read_lengths"], float)),
        "gains": np.atleast_1d(cfg["pulse_gain"] if gains is None else gains),
        "rounds": int(HS_params["rounds"]),
        "shots": int(HS_params["shots"]),
    }
    if not (plan["read_lengths"].size and np.all(plan["read_lengths"] > 0)):
        raise ValueError(f"read_lengths must be positive, got {HS_params['read_lengths']}")
    if not plan["gains"].size:
        raise ValueError("gains is empty")
    for gain in plan["gains"]:
        check_gain("gains", gain)
    if plan["rounds"] < 1 or plan["shots"] < MIN_BLOCK_SHOTS:
        raise ValueError(f"at least 1 round and {MIN_BLOCK_SHOTS} shots per block are needed")
    inst = HiddenShare(
        path="HiddenShare",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
        plan=plan,
    )
    data = inst.acquire()
    finish(HiddenShare, inst, data, plotDisp=HS_params["plot_disp"])
    return data


_RECOVERY_KEYS = (
    *("shots", "relax_delay", "n_reads", "n_pre_reads"),
    *("inject_gain", "inject_length", "inject_delay", "inject_pin"),
)
READ_GAP_US = 0.5  # shortest pause between two reads, for the resonator to empty


def run_parity_recovery(ctx, PR_params):
    """Parity switching rate against the delay after a quasiparticle pulse, with the far-detuned and
    the zero-amplitude pulse interleaved. Returns the data dict.
    Keys: docs/experiments/parity_recovery.md
    """
    cfg = ctx.working_config({key: PR_params[key] for key in _RECOVERY_KEYS})
    if PR_params["read_length"] is not None:
        cfg["readout_length"] = float(PR_params["read_length"])
    cfg["length"] = cfg["adc_trig_offset"] + cfg["readout_length"]
    period, freq = PR_params["read_period"], PR_params["inject_freq"]
    cfg["read_period"] = cfg["length"] + READ_GAP_US if period is None else float(period)
    cfg["inject_freq"] = float(cfg["pulse_freq"] if freq is None else freq)
    cfg["inject_far_freq"] = cfg["inject_freq"] + float(PR_params["far_detuning"])
    inst = ParityRecovery(
        path="ParityRecovery",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )
    data = inst.acquire()
    finish(ParityRecovery, inst, data, plotDisp=PR_params["plot_disp"])
    return data
