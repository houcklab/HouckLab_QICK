"""Two charge-parity detectors read in turn: are their switches and episodes shared?"""

from qicklab.core.config import check_gain
from qicklab.core.experiment import finish
from qicklab.experiments.two_qubit_parity import TwoQubitParity


def run_two_qubit_parity(ctx, TQ_params):
    """Undriven reads of the session's readout qubit and of `partner` in turn, for duration_s.

    The charge bias stays where it is: one bias has to give both qubits two blobs. Returns the data
    dict. Keys: docs/experiments/two_qubit_parity.md. An error after the first record is raised only
    when the records before it are analyzed and saved.
    """
    partner, ro_chs = TQ_params["partner"], [int(ch) for ch in TQ_params["ro_chs"]]
    others = [q for q in ctx.Qubit_Parameters if q != str(ctx.Qubit_Readout)]
    if str(partner) not in others:
        raise ValueError(
            f"partner {partner!r}: name another qubit of the device than the readout qubit "
            f"{ctx.Qubit_Readout}, one of {', '.join(others)}"
        )
    if len(set(ro_chs)) != 2:
        raise ValueError(
            f"ro_chs {ro_chs}: two readout channels are needed, one per qubit. A readout channel has "
            "one downconversion frequency per program (docs/experiments/two_qubit_parity.md)"
        )
    readout = ctx.Qubit_Parameters[str(partner)]["Readout"]
    check_gain(f"readout gain of partner {partner}", readout["Gain"])
    if not TQ_params["duration_s"] > 0:
        raise ValueError(f"duration_s must be positive, got {TQ_params['duration_s']}")
    cfg = ctx.working_config(
        {
            "ro_chs": ro_chs,
            "partner": int(partner),
            "partner_freq": float(readout["Frequency"]),
            "partner_gain": int(readout["Gain"]),
            "shots": int(TQ_params["shots"]),
            "duration_s": float(TQ_params["duration_s"]),
            "relax_delay": float(TQ_params["relax_delay"]),
        }
    )
    if TQ_params["read_length"] is not None:
        cfg["readout_length"] = float(TQ_params["read_length"])
    cfg["length"] = cfg["adc_trig_offset"] + cfg["readout_length"]
    inst = TwoQubitParity(
        path="TwoQubitParity",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )
    data = inst.acquire()
    finish(TwoQubitParity, inst, data, plotDisp=TQ_params["plot_disp"])
    if isinstance(inst.stopped_by, Exception):  # not Ctrl-C
        raise inst.stopped_by
    return data
