"""T1 vs flux vs gate voltage: a full T1-vs-flux scan at each gate-electrode DC voltage, plus a live 2D map.

Ported from the QUA repo (Houck-Lab-Qua, dorothy-branch, LabCode/Control/Flux_Tunable/GateVoltageT1Map.py).
The gate loop, gate-source adapters and map are the same; the inner 1D scan is this repo's QICK
T1FullCurveVsFlux (the experiment behind TLSSpectroscopy step 6, fast-flux DAC targets) instead of the
QUA StaticFluxT1Scan.

For each gate voltage in P_GATE['gate_voltages_V']:
  1. ramp the gate source to the voltage (from its present level) and wait gate_settle_s,
  2. record the gate current (if the source can measure it),
  3. calibrate: single-shot readout (passive reset) or the OPX active-reset session (RESET_MODE),
     at every gate voltage if recalibrate_each_gate, else only at the first,
  4. run one full T1-vs-flux scan (P_FLUX_T1), saved with the gate voltage in its file names,
  5. add the row to the 2D Gamma1(gate, flux) map and rewrite the map PNG/NPZ/CSV.

Safety: the gate output must already be on (this program never switches it on). On an error or Ctrl+C the
gate is left where it is; after a complete run it goes to gate_final_V (None = stay at the last voltage).

    python GateVoltageT1Map.py --dry-run     # plan only; touches no instrument (or set DRY_RUN = True)
    python GateVoltageT1Map.py               # run
"""
import argparse
import gc
import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path

_d = os.path.dirname(os.path.abspath(__file__))
while _d != os.path.dirname(_d):
    if os.path.isdir(os.path.join(_d, "WorkingProjects")):
        if _d not in sys.path:
            sys.path.insert(0, _d)
        break
    _d = os.path.dirname(_d)
else:
    raise RuntimeError("Could not find the HouckLab_QICK repo root (no WorkingProjects/ above this file).")

import numpy as np

LIVE_PLOTS = False
import matplotlib
matplotlib.use("TkAgg" if LIVE_PLOTS else "Agg", force=True)
import matplotlib.pyplot as plt

from WorkingProjects.TLS_Spectroscopy.Client_modules.CoreLib.socProxy import makeProxy
from WorkingProjects.TLS_Spectroscopy.Client_modules.Calib.initialize import BaseConfig, outerFolder
from WorkingProjects.TLS_Spectroscopy.Client_modules.CoreLib.local_settings import apply_local_overrides
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mSingleShot1Q import SingleShot1Q
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mT1VsFlux import (
    T1FullCurveVsFlux,
    T1FullCurveVsFluxFromFit,
)
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import flux_fit as fx
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import flux_predistortion as fpd
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.gate_t1_map import (
    GateMap,
    gate_tag,
    make_gate_source,
)
from WorkingProjects.TLS_Spectroscopy.Client_modules.active_reset_OPX.production import (
    PASSIVE_T1_RESET_US,
    ProductionResetSession,
    normalize_reset_mode,
    prepare_reset_session,
)

DRY_RUN = False                      # True: print the plan only (same as --dry-run)

QUBIT = "6p83"
CHIP_NAME_FOR_CONFIG = "FTT02_AlOxJJ_GlobalGate"

RESET_MODE = "active"                # "active" -> OPX active reset session; otherwise passive + SS calibration
FLUX_FIT_PARAMS = None               # 6-tuple from TLSSpectroscopy step 2; needed for freq_step_mhz / quality_factor
BASELINE_DC_OFFSET = None            # park (DAC); None -> BaseConfig["ff_park_gain"]
FLUX_TAIL_COMPENSATION_GAIN = 1.0

# --- gate source and gate sweep ---
P_GATE = {
    "gate_instrument": "keysight",        # "keysight" (B2910) or "yokogawa" (GS200)
    "keysight_address": "USB0::10893::9220::MY65150190::0::INSTR",
    "yokogawa_address": "USB0::0x0B21::0x0039::91S929899::0::INSTR",  # must NOT be the flux-bias Yoko
    "flux_yoko_address": "USB0::0x0B21::0x0039::91PB12677::0::INSTR", # refused as a gate source
    "gate_voltages_V": [0.0, 0.5, 1.0],   # visited in this order
    "gate_voltage_limit_V": 2.0,          # software limit; any gate voltage beyond this is refused
    "gate_current_compliance_A": 100e-9,  # Keysight only: current limit applied before the first ramp
    "gate_nplc": 1.0,                     # Keysight only: current-measurement integration time
    "gate_ramp_step_V": 0.01,
    "gate_ramp_interval_s": 0.1,
    "gate_measure_every_n_steps": 5,      # Keysight only: measure during ramps so the front panel updates (0 = never)
    "gate_settle_s": 30.0,                # wait after each gate change before the flux scan
    "gate_final_V": 0.0,                  # after a complete run: ramp here; None = stay at the last gate voltage
    "recalibrate_each_gate": True,        # redo SS cal / reset calibration at every gate voltage (else only the first)
    "map_color_percentiles": (2, 98),     # Gamma1 color scale from these percentiles of the data so far
}

# --- the 1D T1-vs-flux scan run at each gate voltage (same knobs as TLSSpectroscopy P6_FULL_T1) ---
P_FLUX_T1 = {
    "shots": 2000,
    "dc_min": -2000,                      # fast-flux DC target range (DAC)
    "dc_max": 2000,
    "dc_step": 200,
    "freq_step_mhz": None,                # set (with FLUX_FIT_PARAMS) for a frequency-uniform DC grid instead
    "apply_flux_tail_compensation": False,  # True needs a step-3 compensation JSON for this qubit and park
    "correction_json": None,              # explicit JSON path; None -> latest matching one under outerFolder
    "quality_factor": None,               # set (with FLUX_FIT_PARAMS) for per-DC t_max from a Q model
    "t_max_us": None,
    "auto_tmax_factor": 3.0,
    "t_min_us_default": 1.0,
    "t_points_default": 41,
    "T1_probe_cfg": None,
}

P_SS_CAL = {
    "ss_shots": 1000,
    "min_F": 0.60,
}

LOCAL_OVERRIDE_KEYS = (
    "DRY_RUN",
    "QUBIT",
    "CHIP_NAME_FOR_CONFIG",
    "RESET_MODE",
    "FLUX_FIT_PARAMS",
    "BASELINE_DC_OFFSET",
    "FLUX_TAIL_COMPENSATION_GAIN",
    "P_GATE",
    "P_FLUX_T1",
    "P_SS_CAL",
)

apply_local_overrides(globals(), __file__, LOCAL_OVERRIDE_KEYS)

_RESET_SESSION = ProductionResetSession.passive()


# ----------------------------------------------------------------------------- flux scan helpers
def _baseline_dc_offset():
    if BASELINE_DC_OFFSET is not None:
        return float(BASELINE_DC_OFFSET)
    return float(BaseConfig.get("ff_park_gain", 0))


def _flux_dc_vec(p):
    if p.get("freq_step_mhz") is None:
        return np.asarray(fpd.build_inclusive_sweep(p["dc_min"], p["dc_max"], p["dc_step"]), dtype=float)
    if FLUX_FIT_PARAMS is None:
        raise RuntimeError("freq_step_mhz needs FLUX_FIT_PARAMS (TLSSpectroscopy step 2).")
    return np.asarray(fx.build_freq_uniform_dc_vec(p["dc_min"], p["dc_max"],
                                                   float(p["freq_step_mhz"]) * 1e6, FLUX_FIT_PARAMS), dtype=float)


def _load_flux_tail_compensation(p, outer_folder):
    """Same provenance checks as TLSSpectroscopy._load_correction."""
    if not bool(p.get("apply_flux_tail_compensation", False)):
        return None, "uncorrected"
    requirements = {
        "flux_channel": int(BaseConfig["ff_ch"]),
        "flux_name": f"ff_ch{BaseConfig['ff_ch']}",
        "fit_ff_ramp_length_us": float(BaseConfig.get("ff_ramp_length", 0.5)),
        "fit_dt_pulseplay_us": float(BaseConfig.get("dt_pulseplay", 0.5)),
        "fit_dt_pulsedef_us": float(BaseConfig.get("dt_pulsedef", 0.002)),
        "rise_decay_bump_desired_response": "unity",
    }
    provenance = dict(qubit=QUBIT, baseline_dc_offset=_baseline_dc_offset(),
                      required_metadata=requirements, match_mode="baseline")
    path = p.get("correction_json") or fpd.find_latest_compensation_json(outer_folder, **provenance)
    if path is None:
        raise ValueError("apply_flux_tail_compensation=True but no matching compensation JSON was found; "
                         "run TLSSpectroscopy step 3 or set P_FLUX_T1['correction_json'].")
    compensation = fpd.load_compensation_json(path, **provenance)
    if FLUX_TAIL_COMPENSATION_GAIN != 1.0:
        compensation = fpd.scale_compensation_gain(compensation, FLUX_TAIL_COMPENSATION_GAIN)
    print(f"    flux-tail compensation: {path} (gain {FLUX_TAIL_COMPENSATION_GAIN})")
    return compensation, "distortion-corrected"


def _prepare_calibration(outer_folder, soc, soccfg):
    """Reset session, plus a single-shot calibration when the reset is passive (as TLSSpectroscopy step 6)."""
    global _RESET_SESSION
    if normalize_reset_mode(RESET_MODE) == "opx_unbounded":
        _RESET_SESSION = prepare_reset_session(RESET_MODE, outer_folder=outer_folder, qubit=QUBIT,
                                               base_cfg=BaseConfig, soc=soc, soccfg=soccfg,
                                               purpose="GateVoltageT1Map")
        print(f"[reset] automatic calibration saved: {_RESET_SESSION.calibration_output}")
        return None
    _RESET_SESSION = ProductionResetSession.passive()
    cfg = ProductionResetSession.passive().apply(BaseConfig)
    cfg["shots"] = int(P_SS_CAL["ss_shots"])
    cfg["qubit_pulse_style"] = "arb"
    cfg["qubit_gain"] = BaseConfig["qubit_pi_gain"]
    ss = SingleShot1Q(soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
                      suffix="GateT1Map_SS_Cal", cfg=cfg, save=True, plot=True, min_F=0.0)
    ss.acquire(progress=True, plotDisp=LIVE_PLOTS)
    if ss.max_F < float(P_SS_CAL["min_F"]):
        raise RuntimeError(f"SS cal fidelity {ss.max_F:.3f} < {P_SS_CAL['min_F']}; stopping before the T1 scan.")
    print(f"[SS] calibration F = {ss.max_F:.3f}")
    plt.close("all")
    return ss.calib_params


def run_flux_t1_scan(outer_folder, soc, soccfg, dc_vec, calib_params, compensation, correction_mode, suffix):
    """One full T1-vs-flux pass (TLSSpectroscopy step 6 without the wall-clock series). Returns the experiment."""
    p = P_FLUX_T1
    base = dict(BaseConfig)
    base.update({
        "shots": int(p["shots"]),
        "ff_gain_vec": dc_vec,
        "apply_flux_tail_compensation": compensation is not None,
        "flux_tail_compensation": compensation,
        "flux_fit_params": FLUX_FIT_PARAMS,
        "relax_delay": PASSIVE_T1_RESET_US,
        "qubit_pulse_style": "arb",
    })
    base = _RESET_SESSION.apply(base)
    if _RESET_SESSION.runtime_mode == "opx_unbounded":
        base["three_point_matched_refs"] = False
    common = dict(soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
                  suffix=f"{suffix}_{correction_mode.replace('-', '_')}", cfg=base,
                  dc_vec=dc_vec, shots=int(p["shots"]), calib_params=calib_params,
                  park_voltage=base.get("ff_park_gain", _baseline_dc_offset()),
                  auto_tmax_factor=float(p.get("auto_tmax_factor", 3.0)),
                  T1_probe_cfg=p.get("T1_probe_cfg"),
                  t_min_ns_default=float(p.get("t_min_us_default", 1.0)) * 1e3,
                  t_points_default=int(p.get("t_points_default", 41)),
                  reset_mode=base["reset_mode"],
                  flux_tail_compensation=compensation,
                  write_outputs=True)
    if p.get("quality_factor") is not None:
        if FLUX_FIT_PARAMS is None:
            raise RuntimeError("quality_factor needs FLUX_FIT_PARAMS.")
        exp = T1FullCurveVsFluxFromFit(notebook_fit_params=fx.flux_fit_params_to_notebook(FLUX_FIT_PARAMS),
                                       quality_factor=float(p["quality_factor"]), **common)
    else:
        t_max_us = p.get("t_max_us")
        exp = T1FullCurveVsFlux(t_max_ns=(None if t_max_us is None else float(t_max_us) * 1e3), **common)
    exp.acquire(progress=True)
    try:
        exp.save_config()
    except Exception as exc:
        print(f"  could not write the scan config ({exc})")
    plt.close("all")
    gc.collect()
    return exp


# ----------------------------------------------------------------------------- main
def _check_settings(s, gates):
    limit = float(s["gate_voltage_limit_V"])
    if gates.size == 0:
        raise ValueError("gate_voltages_V is empty")
    if not np.all(np.isfinite(gates)) or np.any(np.abs(gates) > limit):
        raise ValueError(f"a gate voltage in {list(gates)} exceeds gate_voltage_limit_V = +/-{limit} V")
    if s["gate_final_V"] is not None and abs(float(s["gate_final_V"])) > limit:
        raise ValueError(f"gate_final_V = {s['gate_final_V']} exceeds gate_voltage_limit_V = +/-{limit} V")
    if (s["gate_instrument"].lower() == "yokogawa"
            and s["yokogawa_address"].strip().upper() == str(s["flux_yoko_address"]).strip().upper()):
        raise ValueError("yokogawa_address is the flux-bias Yoko (flux_yoko_address); refusing to use it as the gate")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dry-run", action="store_true", help="Plan only; touches no instrument")
    args = parser.parse_args()
    dry_run = args.dry_run or bool(DRY_RUN)

    s = dict(P_GATE)
    gates = np.asarray(s["gate_voltages_V"], dtype=float)
    _check_settings(s, gates)
    dc_vec = _flux_dc_vec(P_FLUX_T1)
    f_ghz = None
    if FLUX_FIT_PARAMS is not None:
        f_ghz = fx.estimate_fit_frequency_ghz_array(FLUX_FIT_PARAMS, dc_vec)
    print("=" * 70)
    print(f"T1 vs flux vs gate | {QUBIT} | chip {CHIP_NAME_FOR_CONFIG} | reset {RESET_MODE}")
    print(f"  gate: {gates.size} voltages {list(gates)} V on {s['gate_instrument']} "
          f"(limit +/-{s['gate_voltage_limit_V']} V, settle {s['gate_settle_s']} s, final {s['gate_final_V']})")
    print(f"  flux: {dc_vec.size} DC targets {dc_vec.min():+.0f}..{dc_vec.max():+.0f} DAC, "
          f"{P_FLUX_T1['shots']} shots, {P_FLUX_T1['t_points_default']} delays, "
          f"flux-tail compensation {'on' if P_FLUX_T1['apply_flux_tail_compensation'] else 'off'}"
          + (f", f {np.min(f_ghz):.3f}..{np.max(f_ghz):.3f} GHz" if f_ghz is not None else ""))
    print("=" * 70)
    if dry_run:
        print("Dry run: no instrument touched.")
        return

    outer_folder = outerFolder
    compensation, correction_mode = _load_flux_tail_compensation(P_FLUX_T1, outer_folder)
    now = datetime.now()
    folder = Path(outer_folder) / QUBIT / f"{QUBIT}_{now.strftime('%Y_%m_%d')}"
    prefix = f"{QUBIT}_{now.strftime('%H_%M_%S')}_GateT1Map"
    gmap = GateMap(folder, prefix, gates, dc_vec, f_ghz, s)
    (folder / f"{prefix}_settings.json").write_text(
        json.dumps(dict(qubit=QUBIT, chip=CHIP_NAME_FOR_CONFIG, reset_mode=RESET_MODE, gate=s,
                        flux_t1=P_FLUX_T1, ss_cal=P_SS_CAL, flux_fit_params=FLUX_FIT_PARAMS,
                        baseline_dc_offset=_baseline_dc_offset()), indent=2, default=str), encoding="utf-8")

    soc, soccfg = makeProxy()
    gate = make_gate_source(s)
    calib_params = None
    completed = False
    try:
        gate.check_ready()
        v_now = gate.get_voltage()
        ramp_s = (np.sum(np.abs(np.diff(np.r_[v_now, gates]))) / float(s["gate_ramp_step_V"])
                  * float(s["gate_ramp_interval_s"]))
        print(f"{gate.name} ready at {v_now:+.4f} V (gate ramps ~{ramp_s / 60:.1f} min in total); "
              f"map: {folder / prefix}.png")
        for k, vg in enumerate(gates):
            print(f"\n=== gate {k + 1}/{gates.size}: ramping to {vg:+.4f} V ===")
            gate.set_voltage(float(vg))
            time.sleep(float(s["gate_settle_s"]))
            current_before = gate.measure_current()
            measured = gate.measure_voltage()
            if abs(measured - vg) > 0.02:
                print(f"  WARNING: measured gate {measured:+.4f} V differs from target {vg:+.4f} V "
                      "(current limit reached?)")
            if k == 0 or bool(s.get("recalibrate_each_gate", True)):
                calib_params = _prepare_calibration(outer_folder, soc, soccfg)
            exp = run_flux_t1_scan(outer_folder, soc, soccfg, dc_vec, calib_params, compensation,
                                   correction_mode, suffix=f"GateT1Map_gate_{gate_tag(vg)}")
            current_after = gate.measure_current()
            d = exp.data
            ok = np.asarray(d["fit_success"], dtype=bool)
            gamma = np.where(ok, 1e3 * np.asarray(d["inv_T1_fit_per_us"], dtype=float), np.nan)
            gamma_err = np.where(ok, 1e3 * np.asarray(d["inv_T1_fit_err_per_us"], dtype=float), np.nan)
            gmap.add(k, gamma, gamma_err, measured, current_before, current_after, scan_file=exp.pname)
            print(f"  gate {vg:+.4f} V done; gate current {current_before:+.3e} -> {current_after:+.3e} A; "
                  f"{int(ok.sum())}/{ok.size} valid fits; map updated ({k + 1}/{gates.size})")
            if d.get("interrupted"):
                print("  that flux scan was interrupted; stopping the gate sweep.")
                break
        else:
            completed = True
        if completed and s["gate_final_V"] is not None:
            print(f"Ramping gate to gate_final_V = {float(s['gate_final_V']):+.4f} V")
            gate.set_voltage(float(s["gate_final_V"]))
    finally:
        if not completed:
            print("Stopped early; gate left at its present voltage. Completed rows are saved in the map.")
        try:
            gmap.save()
        finally:
            gate.close()
    print(f"Done. Map: {folder / prefix}.png (.npz, .csv)")


if __name__ == "__main__":
    main()
