"""T1 vs flux vs gate voltage: a T1-vs-flux scan at each gate-electrode DC voltage, plus a live 2D map.

Ported from the QUA repo (Houck-Lab-Qua, dorothy-branch, LabCode/Control/Flux_Tunable/GateVoltageT1Map.py).
The gate loop, gate-source adapters and map are the same. The inner 1D scan is chosen by FLUX_SOURCE:

  "fast_flux": this repo's QICK T1FullCurveVsFlux (the experiment behind TLSSpectroscopy step 6): the qubit
               is pulsed to each fast-flux DAC target for the T1 wait (P_FLUX_T1).
  "yoko":      the flux is applied STATICALLY by a Yokogawa GS200: Helpers/static_flux_t1, the QICK port of the
               QUA StaticFluxT1Scan (serpentine passes, joint linear-P0 fit), with a plain T1 (no flux pulse)
               at each voltage. Qubit drive and readout frequencies follow the flux from a flux map / fit and
               a resonator lookup CSV, anchored at the calibration voltage (P_STATIC_FLUX_T1).

For each gate voltage in P_GATE['gate_voltages_V']:
  1. ramp the gate source to the voltage (from its present level) and wait gate_settle_s,
  2. record the gate current (if the source can measure it),
  3. ("yoko") move the flux Yoko to the calibration voltage and wait,
  4. calibrate: single-shot readout (passive reset) or the OPX active-reset session (RESET_MODE),
     at every gate voltage if recalibrate_each_gate, else only at the first,
  5. run the 1D T1-vs-flux scan, saved with the gate voltage in its file names,
  6. add the row to the 2D Gamma1(gate, flux) map and rewrite the map PNG/NPZ/CSV.

Safety: the gate output must already be on (this program never switches it on). On an error or Ctrl+C the
gate is left where it is; after a complete run it goes to gate_final_V (None = stay at the last voltage).
The flux Yoko must already be in voltage mode (it is never switched); it ends at P_STATIC_FLUX_T1['finish_at'],
also after an error or Ctrl+C.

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
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import static_flux_t1 as sft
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

FLUX_SOURCE = "fast_flux"            # "fast_flux" (T1FullCurveVsFlux, P_FLUX_T1) or "yoko" (static Yoko bias, P_STATIC_FLUX_T1)
RESET_MODE = "active"                # "active" -> OPX active reset session; otherwise passive + SS calibration
FLUX_FIT_PARAMS = None               # fast_flux: 6-tuple from TLSSpectroscopy step 2 (DAC units)
BASELINE_DC_OFFSET = None            # park (DAC); None -> BaseConfig["ff_park_gain"]
FLUX_TAIL_COMPENSATION_GAIN = 1.0

# --- gate source and gate sweep ---
P_GATE = {
    "gate_instrument": "keysight",        # "keysight" (B2910) or "yokogawa" (GS200)
    "keysight_address": "USB0::10893::9220::MY65150190::0::INSTR",
    "yokogawa_address": "USB0::0x0B21::0x0039::91S929899::0::INSTR",  # must NOT be the flux Yoko (P_STATIC_FLUX_T1)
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

# --- FLUX_SOURCE = "fast_flux": the 1D scan at each gate voltage (same knobs as TLSSpectroscopy P6_FULL_T1) ---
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

# --- FLUX_SOURCE = "yoko": static flux from a Yokogawa GS200 (Helpers/static_flux_t1, QUA StaticFluxT1Scan knobs) ---
P_STATIC_FLUX_T1 = {
    # flux source
    "yoko_address": "USB0::0x0B21::0x0039::91PB12677::0::INSTR",  # flux-bias Yoko
    "instant_set": False,                 # True: jump to each level in one command; False: ramp (below)
    "ramp_step_V": 0.0005,                # YOKOGS200 ramp (driver default 0.5 mV / 20 ms = 25 mV/s)
    "ramp_interval_s": 0.02,
    "finish_at": "start",                 # after the run, also on error: "start" (Yoko voltage at start), "zero", "last"
    "calibration_settle_s": 5.0,          # wait at calibration_V before calibrating (each calibrated gate voltage)
    # scan (same names and meaning as the QUA StaticFluxT1Scan SETTINGS)
    "flux_dc_abs_limit_V": 1.0,           # refuse any flux voltage (sweep or calibration point) beyond +/- this
    "dc_min": -0.1,
    "dc_max": 0.1,
    "dc_step": 0.01,
    "calibration_V": None,                # Yoko voltage where BaseConfig's qubit/readout freqs are valid and the
                                          # SS / reset calibration is done; None -> the Yoko's voltage at start
    "flux_map_json": None,                # QUA-style settled flux map (poly_coeffs GHz vs V, dc_range), or
    "qubit_flux_fit_params": None,        # QICK flux_fit params in Yoko volts (QubitSpecVsFlux 'flux_fit_params');
                                          # neither -> qubit drive frequency not moved
    "resonator_lookup_csv": None,         # TransmissionVsFlux *_resonator_lookup.csv; None -> readout not moved
    "t_min_us": 5.0,
    "t_max_us": 400.0,
    "t_points": 11,
    "fit_model": "linear_p0",             # "linear_p0" (joint fit, shared P0 = a + b*DC) or "independent"
    "shots": 1600,                        # per DC point and delay, split over n_passes
    "n_passes": 4,                        # serpentine passes over the DC range
    "overhead_per_measurement_us": 200.0, # time estimate only
    "first_settle_s": 0.1,
    "dc_settle_s": 0.02,                  # after each DC step, on top of the Yoko ramp
    "return_to_calibration": True,        # each 1D scan ends back at calibration_V
    "max_relative_error": 0.5,
    "max_fit_t1_us": 1000.,
}

P_SS_CAL = {
    "ss_shots": 1000,
    "min_F": 0.60,
}

LOCAL_OVERRIDE_KEYS = (
    "DRY_RUN",
    "QUBIT",
    "CHIP_NAME_FOR_CONFIG",
    "FLUX_SOURCE",
    "RESET_MODE",
    "FLUX_FIT_PARAMS",
    "BASELINE_DC_OFFSET",
    "FLUX_TAIL_COMPENSATION_GAIN",
    "P_GATE",
    "P_FLUX_T1",
    "P_STATIC_FLUX_T1",
    "P_SS_CAL",
)

apply_local_overrides(globals(), __file__, LOCAL_OVERRIDE_KEYS)

_RESET_SESSION = ProductionResetSession.passive()


# ----------------------------------------------------------------------------- shared helpers
def _baseline_dc_offset():
    if BASELINE_DC_OFFSET is not None:
        return float(BASELINE_DC_OFFSET)
    return float(BaseConfig.get("ff_park_gain", 0))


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


def _volt_tag(volts):
    return f"{volts:+.4f}V".replace("+", "p").replace("-", "m").replace(".", "p")


# ----------------------------------------------------------------------------- fast-flux scan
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


def _fast_flux_row(exp):
    d = exp.data
    ok = np.asarray(d["fit_success"], dtype=bool)
    gamma = np.where(ok, 1e3 * np.asarray(d["inv_T1_fit_per_us"], dtype=float), np.nan)
    gamma_err = np.where(ok, 1e3 * np.asarray(d["inv_T1_fit_err_per_us"], dtype=float), np.nan)
    return gamma, gamma_err, bool(d.get("interrupted")), exp.pname


# ----------------------------------------------------------------------------- Yoko static-flux scan
def _static_scan_settings():
    """The helper's SETTINGS with this runner's overrides (only keys the helper knows)."""
    s = dict(sft.SETTINGS)
    s.update({k: v for k, v in P_STATIC_FLUX_T1.items() if k in sft.SETTINGS})
    return s


def _static_base_cfg():
    """BaseConfig for the static T1 with the current reset session applied (calibrated at calibration_V)."""
    cfg = dict(BaseConfig)
    cfg["shots"] = cfg["reps"] = int(np.ceil(int(P_STATIC_FLUX_T1["shots"]) / int(P_STATIC_FLUX_T1["n_passes"])))
    cfg["relax_delay"] = PASSIVE_T1_RESET_US
    cfg["qubit_pulse_style"] = "arb"
    cfg["ff_gain"] = float(cfg.get("ff_park_gain", 0) or 0)
    return _RESET_SESSION.apply(cfg)


# ----------------------------------------------------------------------------- main
def _flux_source():
    source = str(FLUX_SOURCE).lower()
    if source not in ("fast_flux", "yoko"):
        raise ValueError(f"FLUX_SOURCE must be 'fast_flux' or 'yoko', not {FLUX_SOURCE!r}")
    return source


def _check_settings(s, gates, source):
    limit = float(s["gate_voltage_limit_V"])
    if gates.size == 0:
        raise ValueError("gate_voltages_V is empty")
    if not np.all(np.isfinite(gates)) or np.any(np.abs(gates) > limit):
        raise ValueError(f"a gate voltage in {list(gates)} exceeds gate_voltage_limit_V = +/-{limit} V")
    if s["gate_final_V"] is not None and abs(float(s["gate_final_V"])) > limit:
        raise ValueError(f"gate_final_V = {s['gate_final_V']} exceeds gate_voltage_limit_V = +/-{limit} V")
    if (s["gate_instrument"].lower() == "yokogawa"
            and s["yokogawa_address"].strip().upper() == str(P_STATIC_FLUX_T1["yoko_address"]).strip().upper()):
        raise ValueError("the gate yokogawa_address is the flux-bias Yoko (P_STATIC_FLUX_T1['yoko_address']); "
                         "refusing to use one instrument for both")
    if source == "yoko":
        p = P_STATIC_FLUX_T1
        if str(p["finish_at"]).lower() not in ("start", "zero", "last"):
            raise ValueError(f"P_STATIC_FLUX_T1['finish_at'] must be 'start', 'zero' or 'last', not {p['finish_at']!r}")
        unknown = set(p) - set(sft.SETTINGS) - {"yoko_address", "instant_set", "ramp_step_V", "ramp_interval_s",
                                                 "finish_at", "calibration_settle_s"}
        if unknown:
            raise KeyError(f"Unknown P_STATIC_FLUX_T1 keys: {sorted(unknown)}")
        volts = sft.dc_grid(_static_scan_settings())
        cal = p.get("calibration_V")
        pts = volts if cal is None else np.r_[float(cal), volts]
        if not np.all(np.isfinite(pts)) or np.any(np.abs(pts) > float(p["flux_dc_abs_limit_V"])):
            raise ValueError(f"a flux Yoko voltage exceeds flux_dc_abs_limit_V = +/-{p['flux_dc_abs_limit_V']} V")


def _print_plan(s, gates, source, dc_vec=None, f_ghz=None):
    print("=" * 70)
    print(f"T1 vs flux vs gate | {QUBIT} | chip {CHIP_NAME_FOR_CONFIG} | reset {RESET_MODE} | flux {source}")
    print(f"  gate: {gates.size} voltages {list(gates)} V on {s['gate_instrument']} "
          f"(limit +/-{s['gate_voltage_limit_V']} V, settle {s['gate_settle_s']} s, final {s['gate_final_V']})")
    if source == "fast_flux":
        print(f"  flux: {dc_vec.size} DC targets {dc_vec.min():+.0f}..{dc_vec.max():+.0f} DAC, "
              f"{P_FLUX_T1['shots']} shots, {P_FLUX_T1['t_points_default']} delays, "
              f"flux-tail compensation {'on' if P_FLUX_T1['apply_flux_tail_compensation'] else 'off'}"
              + (f", f {np.min(f_ghz):.3f}..{np.max(f_ghz):.3f} GHz" if f_ghz is not None else ""))
    else:
        p = P_STATIC_FLUX_T1
        ss = _static_scan_settings()
        cal = p.get("calibration_V")
        # time estimate and frequencies need a calibration point; preview at the scan centre if not fixed yet
        plan = sft.plan(ss, BaseConfig["qubit_pi_freq"], BaseConfig["read_pulse_freq"],
                        float(cal) if cal is not None else float(np.mean(sft.dc_grid(ss))))
        qubit_map = ("flux map " + str(p["flux_map_json"]) if p["flux_map_json"]
                     else "flux fit" if p["qubit_flux_fit_params"] is not None else None)
        print(f"  flux Yoko: {plan['dc'].size} DC points {plan['dc'][0]:+.4f}..{plan['dc'][-1]:+.4f} V held static "
              f"(limit +/-{p['flux_dc_abs_limit_V']} V, {'instant set' if p['instant_set'] else 'ramped'}, "
              f"settle {p['dc_settle_s']} s, finish at {p['finish_at']})")
        print(f"  {plan['t_us'].size} delays {plan['t_us'][0]:g}..{plan['t_us'][-1]:g} us, {plan['n_passes']} pass(es) "
              f"x {plan['shots_per_pass']} shots (serpentine), fit {p['fit_model']}; "
              f"~{plan['est_s'] / 60:.1f} min per gate voltage (rough; plus QICK program overhead)")
        print(f"  calibration at {'the Yoko voltage at start' if cal is None else f'{float(cal):+.4f} V'}; "
              f"qubit drive {'follows the ' + qubit_map if qubit_map else 'FIXED'}; "
              f"readout {'follows ' + str(p['resonator_lookup_csv']) if p['resonator_lookup_csv'] else 'FIXED'}")
        if cal is not None:
            print(f"  f_q {plan['f_mhz'].min():.3f}..{plan['f_mhz'].max():.3f} MHz, "
                  f"f_r {plan['read_mhz'].min():.3f}..{plan['read_mhz'].max():.3f} MHz")
        if qubit_map is None:
            print("  NOTE: with a fixed qubit drive the pi pulse is only resonant near the calibration voltage.")
    print("=" * 70)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dry-run", action="store_true", help="Plan only; touches no instrument")
    args = parser.parse_args()
    dry_run = args.dry_run or bool(DRY_RUN)

    source = _flux_source()
    s = dict(P_GATE)
    gates = np.asarray(s["gate_voltages_V"], dtype=float)
    _check_settings(s, gates, source)
    dc_vec = f_ghz = None
    if source == "fast_flux":
        dc_vec = _flux_dc_vec(P_FLUX_T1)
        if FLUX_FIT_PARAMS is not None:
            f_ghz = fx.estimate_fit_frequency_ghz_array(FLUX_FIT_PARAMS, dc_vec)
    _print_plan(s, gates, source, dc_vec, f_ghz)
    if dry_run:
        print("Dry run: no instrument touched.")
        return

    outer_folder = outerFolder
    compensation, correction_mode = (_load_flux_tail_compensation(P_FLUX_T1, outer_folder)
                                     if source == "fast_flux" else (None, "static"))
    now = datetime.now()
    folder = Path(outer_folder) / QUBIT / f"{QUBIT}_{now.strftime('%Y_%m_%d')}"
    prefix = f"{QUBIT}_{now.strftime('%H_%M_%S')}_GateT1Map"
    folder.mkdir(parents=True, exist_ok=True)
    settings = dict(qubit=QUBIT, chip=CHIP_NAME_FOR_CONFIG, flux_source=source, reset_mode=RESET_MODE, gate=s,
                    ss_cal=P_SS_CAL, baseline_dc_offset=_baseline_dc_offset())
    settings.update(dict(flux_t1=P_FLUX_T1, flux_fit_params=FLUX_FIT_PARAMS) if source == "fast_flux"
                    else dict(static_flux_t1=P_STATIC_FLUX_T1))

    soc, soccfg = makeProxy()
    gate = make_gate_source(s)
    yoko = None
    yoko_ready = False
    yoko_start_V = None
    gmap = None
    calib_params = None
    completed = False
    try:
        gate.check_ready()
        plan = None
        if source == "yoko":
            p = P_STATIC_FLUX_T1
            yoko = sft.YokoFluxBias(p["yoko_address"], p["flux_dc_abs_limit_V"], instant_set=p["instant_set"],
                                    ramp_step_V=p["ramp_step_V"], ramp_interval_s=p["ramp_interval_s"])
            yoko.check_ready()
            yoko_ready = True
            yoko_start_V = yoko.get()
            static_s = _static_scan_settings()
            cal_V = yoko_start_V if p["calibration_V"] is None else float(p["calibration_V"])
            static_s["calibration_V"] = cal_V
            plan = sft.plan(static_s, BaseConfig["qubit_pi_freq"], BaseConfig["read_pulse_freq"], cal_V)
            settings["yoko_voltage_at_start"] = yoko_start_V
            settings["yoko_calibration_V"] = cal_V
            print(f"flux Yoko ready at {yoko_start_V:+.5f} V; calibration point {cal_V:+.5f} V")
            gmap = GateMap(folder, prefix, gates, plan["dc"], plan["f_ghz"] if plan["tracks_qubit"] else None, s,
                           flux_label="Flux Yoko voltage (V, held static)")
        else:
            gmap = GateMap(folder, prefix, gates, dc_vec, f_ghz, s)
        (folder / f"{prefix}_settings.json").write_text(json.dumps(settings, indent=2, default=str), encoding="utf-8")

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
            calibrate = k == 0 or bool(s.get("recalibrate_each_gate", True))
            if source == "yoko" and calibrate:
                print(f"  flux Yoko -> calibration point {plan['calibration_V']:+.5f} V")
                yoko.set(plan["calibration_V"])
                time.sleep(float(P_STATIC_FLUX_T1["calibration_settle_s"]))
            if calibrate:
                calib_params = _prepare_calibration(outer_folder, soc, soccfg)
            if source == "yoko":
                rec = sft.run(static_s, plan, soc, soccfg, yoko, _static_base_cfg(), calib_params, outer_folder,
                              QUBIT, suffix=f"StaticFluxT1_gate_{gate_tag(vg)}")
                gamma, gamma_err = rec.data["Gamma1_per_ms"], rec.data["Gamma1_err_per_ms"]
                interrupted, scan_file = bool(rec.data["interrupted"]), rec.pname
            else:
                exp = run_flux_t1_scan(outer_folder, soc, soccfg, dc_vec, calib_params, compensation,
                                       correction_mode, suffix=f"GateT1Map_gate_{gate_tag(vg)}")
                gamma, gamma_err, interrupted, scan_file = _fast_flux_row(exp)
            current_after = gate.measure_current()
            gmap.add(k, gamma, gamma_err, measured, current_before, current_after, scan_file=scan_file)
            print(f"  gate {vg:+.4f} V done; gate current {current_before:+.3e} -> {current_after:+.3e} A; "
                  f"{int(np.isfinite(gamma).sum())}/{gamma.size} valid fits; map updated ({k + 1}/{gates.size})")
            if interrupted:
                print("  that flux scan was interrupted; stopping the gate sweep.")
                break
        else:
            completed = True
        if completed and s["gate_final_V"] is not None:
            print(f"Ramping gate to gate_final_V = {float(s['gate_final_V']):+.4f} V")
            gate.set_voltage(float(s["gate_final_V"]))
    finally:
        try:
            if yoko is not None:
                try:
                    if yoko_ready:
                        finish = str(P_STATIC_FLUX_T1["finish_at"]).lower()
                        if finish == "start":
                            print(f"flux Yoko -> {yoko_start_V:+.5f} V (its voltage at start)")
                            yoko.set(yoko_start_V)
                        elif finish == "zero":
                            print("flux Yoko -> 0 V")
                            yoko.set(0.0)
                        else:
                            print(f"flux Yoko left at {yoko.get():+.5f} V")
                finally:
                    yoko.close()
        finally:
            if not completed:
                print("Stopped early; gate left at its present voltage. Completed rows are saved in the map.")
            try:
                if gmap is not None:
                    gmap.save()
            finally:
                gate.close()
    print(f"Done. Map: {folder / prefix}.png (.npz, .csv)")


if __name__ == "__main__":
    main()
