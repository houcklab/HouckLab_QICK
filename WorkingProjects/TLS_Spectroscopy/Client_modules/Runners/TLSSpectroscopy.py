import os
import sys
from datetime import datetime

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

from WorkingProjects.TLS_Spectroscopy.Client_modules.CoreLib.socProxy import makeProxy
from WorkingProjects.TLS_Spectroscopy.Client_modules.Calib.initialize import BaseConfig, outerFolder
from WorkingProjects.TLS_Spectroscopy.Client_modules.CoreLib.local_settings import (
    apply_local_overrides,
)
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mTransmissionVsFFGain import TransmissionVsFFGain
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mQubitLongTimeSpecVsFlux import QubitLongTimeSpecVsFlux
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mQubitFluxStepResponse import QubitFluxStepResponse
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mSingleShot1Q import SingleShot1Q
from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mT1VsFlux import (
    T1FullCurveVsFlux,
    T1FullCurveVsFluxFromFit,
    T13PointVsFlux,
    build_wall_clock_repeat_metadata,
    get_wall_clock_repeat_spec,
    get_wall_clock_repeat_full_spec,
    save_wall_clock_repeat_full_outputs,
    _csv_base_from_pickle,
)
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import flux_fit as fx
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import flux_predistortion as fpd
from WorkingProjects.TLS_Spectroscopy.Client_modules.active_reset_OPX.production import (
    AUTOMATIC_RECALIBRATION_MIN,
    PASSIVE_T1_RESET_US,
    ProductionResetSession,
    normalize_reset_mode,
    prepare_reset_session,
)


LIVE_PLOTS = True
import matplotlib
if __name__ == "__main__":
    matplotlib.use(os.environ.get("MPLBACKEND", "TkAgg" if LIVE_PLOTS else "Agg"), force=True)
import matplotlib.pyplot as plt
import gc

CHIP_NAME_FOR_CONFIG = "FTTv02_SiOxJJHybrid"
QUBIT = "TL"


SET_YOKO = False
YOKO_VISA = "USB0::0x0B21::0x0039::91S929899::0::INSTR"
YOKO_VOLTAGE = 0.0

FLUX_FIT_PARAMS = [
    4.02378901539,
    0.449998775338,
    50575.939402,
    -17654.3599163,
    0.369350889718,
    -4.72847424324e-05,
]

# TL candidate sweet spot from the new device's resonator fit.
BASELINE_DC_OFFSET = -5756
P3_FLUX_FIT_PARAMS = None  # Set to the frozen P2 fit when FLUX_FIT_PARAMS advances to P4.
TARGET_DC_OFFSET = -14750
FLUX_TAIL_COMPENSATION_GAIN = 1.0

SAVE_RESONATOR_LOOKUP = False
USE_RESONATOR_LOOKUP = False
RESONATOR_LOOKUP_CSV = None

RESONATOR_FIT_PARAMS = [7005693310.219587,125664785.8662649,13.550189128853306,0.23483392070686102,89314.89331157962,-5756.039169389053,0.5844195230341026]

RESET_MODE = "active"

_RESET_SESSION = ProductionResetSession.passive()


P1_RESONATOR = {
    "run": False,
    "shots": 1000,
    "freq_min": 7010,
    "freq_max": 7013.5,
    "freq_step": 0.05,
    "dc_min": -20000,
    "dc_max": 30000,
    "dc_step": 500,
    "lookup_smooth_points": None,
    "live_plot": True,
    "spec_amp": 5000,
    "spec_len_us": 20.0,
}

P2_QUBIT_SPEC_FULL = {
    "run": False,
    "advanced_fit": False,
    "shots": 100,
    "relax_delay_us": 300.0,
    "settle_us": 20.,
    "spec_amp": 32000,
    "spec_len_us": 0.5,
    "freq_min": 4500,
    "freq_max": 5500,
    "freq_step": 0.5,
    "dc_min": -9756,
    "dc_max": -1756,
    "dc_step": 1000,
    "live_plot": True,
}

P3_STEP_RESPONSE = {
    "run_fit": False,
    "run_correct": False,
    "run_full_pulse": False,
    "fit_correction": True,  # False for an uncorrected diagnostic only.
    "correction_json": None,  # Pin the reviewed P3a/P3b JSON.
    "t_vec_us": [*range(1, 20), *range(25, 101, 5), *range(120, 501, 20)],
    "full_pulse": {
        "shots_corrected": 100, "shots_uncorrected": 75, "shots_park": 100,
        "uncorrected_mhz": None,  # (low, high, step), inclusive. Defaults to P3a grid.
        "park_mhz": None,  # Explicit absolute MHz window from park spectroscopy.
        "pre_step_us": [-68, -62, -56, -50, -44, -38, -32, -26],
        "return_us": [5, 8, 12, 16, 20, 24, 28, 32, 36, 40, 45, 50],
    },
    "shots": 200,
    "spec_amp": 25000,
    "spec_len_us": 0.5,
    "freq_step": 0.5,
    "auto_center_frequency_window": True,
    "auto_freq_absolute_min_mhz": 4010.0,
    "auto_freq_absolute_max_mhz": 4060.0,
    "t_min_us": 1.0,
    "t_max_us": 400.0,
    "t_step_us": 4.0,
    "correction_fit_start_us": None,
    "correction_time_origin_us": 0.0,
    "baseline_rearm_us": 2500.0,
    "piecewise_min_multiplier": 0.5,
    "piecewise_max_multiplier": 1.5,
    "piecewise_desired_response": "unity",
    "readout_after_park": True,
    "fit_residual_composition": False,
    "residual_composition_damping": 0.5,
    "live_plot": True,
}

P4_LONG_TIME = {
    "run": False,
    "advanced_fit": True,
    "shots": 100,
    "relax_delay_us": 500.0,
    "spec_amp": 25000,
    "spec_len_us": 0.5,
    "freq_min": 3800.0,
    "freq_max": 4500.0,
    "freq_step": 1.0,
    "dc_min": -30000,
    "dc_max": -12500,
    "dc_step": 250,
    "long_time_us": 5.0,
    "average_window_us": 0.0,
    "average_step_us": 0.016,
    "inter_target_wait_us": 2500.0,
    "post_readout_reset_us": 2500.0,
    "live_plot": True,
}

P5_SS_CAL = {
    "run": False,
    "ss_shots": 1000,
    "min_F": 0.60,
}

P6_3PT_T1 = {
    "run": False,
    "apply_flux_tail_compensation": False,
    "shots": 100,
    "dc_min": 28500,
    "dc_max": 32500,
    "dc_step": 10,
    "freq_step_mhz": None,
    "wall_clock_duration_min": 10080,
    "Ts_us": 70.0,
    "min_ref_contrast": 0.05,
    "max_plot_t1_multiple": 20.0,
}

P6_FULL_T1 = {
    "run": False,
    "apply_flux_tail_compensation": True,
    "shots": 2000,
    "dc_min": 0,
    "dc_max": 12000,
    "dc_step": 60,
    "freq_step_mhz": 1,
    "wall_clock_duration_min": None,
    "quality_factor": None,
    "t_max_us": None,
    "auto_tmax_factor": 3.0,
    "t_min_us_default": 1.0,
    "t_points_default": 41,
    "T1_probe_cfg": None,
}

P6_5PT_T1 = {
    "run": False,
    "shots": 200,  # total per condition, split between sweep directions
    "dc_min": None, "dc_max": None,  # select one calibrated branch from P4
    "freq_step_mhz": 0.5,
    "decay_delays_us": [50., 200., 450.],
    "reference_hold_us": 2.,
    "apply_flux_tail_compensation": True,
    "wall_clock_duration_min": None,  # one pass first
    "ss_recalibration_min": 30.,
    "min_ref_contrast": 0.05, "max_relative_error": 0.5, "max_fit_t1_us": 3000.,
}

STEP3B_GAIN_SWEEP = None

LOCAL_OVERRIDE_KEYS = (
    "LIVE_PLOTS",
    "CHIP_NAME_FOR_CONFIG",
    "QUBIT",
    "SET_YOKO",
    "YOKO_VISA",
    "YOKO_VOLTAGE",
    "FLUX_FIT_PARAMS",
    "BASELINE_DC_OFFSET",
    "P3_FLUX_FIT_PARAMS",
    "TARGET_DC_OFFSET",
    "FLUX_TAIL_COMPENSATION_GAIN",
    "SAVE_RESONATOR_LOOKUP",
    "USE_RESONATOR_LOOKUP",
    "RESONATOR_LOOKUP_CSV",
    "RESONATOR_FIT_PARAMS",
    "RESET_MODE",
    "P1_RESONATOR",
    "P2_QUBIT_SPEC_FULL",
    "P3_STEP_RESPONSE",
    "P4_LONG_TIME",
    "P5_SS_CAL",
    "P6_3PT_T1",
    "P6_5PT_T1",
    "P6_FULL_T1",
    "STEP3B_GAIN_SWEEP",
)

apply_local_overrides(globals(), __file__, LOCAL_OVERRIDE_KEYS)


def _baseline_dc_offset():
    if BASELINE_DC_OFFSET is not None:
        return float(BASELINE_DC_OFFSET)
    return float(BaseConfig.get("ff_park_gain", 0))


def _set_yoko_if_requested():
    if not SET_YOKO:
        print("\nSET_YOKO is False: leaving the YOKO bias untouched.\n")
        return
    import time
    import pyvisa as visa
    from WorkingProjects.TLS_Spectroscopy.Client_modules.PythonDrivers.YOKOGS200 import YOKOGS200
    yoko = YOKOGS200(YOKO_VISA, rm=visa.ResourceManager())
    yoko.SetMode('voltage')
    print(f"\nRamping YOKO to {round(YOKO_VOLTAGE, 5)} V ...")
    yoko.SetVoltage(YOKO_VOLTAGE)
    while abs(yoko.GetVoltage() - YOKO_VOLTAGE) > 1e-4:
        time.sleep(0.1)
    print("YOKO parked.\n")


def _spec_cfg(p, extra=None):
    cfg = dict(BaseConfig)
    cfg["shots"] = cfg["reps"] = int(p["shots"])
    cfg["ff_park_gain"] = _baseline_dc_offset()
    cfg["relax_delay"] = float(p.get("relax_delay_us", 100.0))
    if RESONATOR_FIT_PARAMS is not None and not USE_RESONATOR_LOOKUP:
        cfg["resonator_fit_parameters"] = list(RESONATOR_FIT_PARAMS)
    if "spec_amp" in p:
        cfg["qubit_gain"] = int(p["spec_amp"])
        cfg["qubit_pulse_style"] = "const"
    if "spec_len_us" in p:
        cfg["qubit_length"] = float(p["spec_len_us"])
    if "read_gain" in p:
        cfg["read_pulse_gain"] = int(p["read_gain"])
    if "read_len_us" in p:
        cfg["read_length"] = float(p["read_len_us"])
    if "read_freq_mhz" in p:
        cfg.pop("resonator_fit_parameters", None)
        cfg["read_pulse_freq"] = float(p["read_freq_mhz"])
    if "baseline_rearm_us" in p:
        cfg["baseline_rearm_us"] = float(p["baseline_rearm_us"])
    if extra:
        cfg.update(extra)
    return ProductionResetSession.passive().apply(cfg)


def _correction_requirements():
    return {
        "flux_channel": int(BaseConfig["ff_ch"]),
        "flux_name": f"ff_ch{BaseConfig['ff_ch']}",
        "fit_ff_ramp_length_us": float(BaseConfig.get("ff_ramp_length", 0.5)),
        "fit_dt_pulseplay_us": float(BaseConfig.get("dt_pulseplay", 0.5)),
        "fit_dt_pulsedef_us": float(BaseConfig.get("dt_pulsedef", 0.002)),
        "rise_decay_bump_desired_response": "unity",
    }


def _load_correction(correction_json, outer_folder):
    provenance = dict(qubit=QUBIT, baseline_dc_offset=_baseline_dc_offset(),
                      required_metadata=_correction_requirements(), match_mode="baseline")
    if correction_json is None:
        correction_json = fpd.find_latest_compensation_json(
            outer_folder, **provenance)
    if correction_json is None:
        raise ValueError(
            "No flux-tail compensation JSON available. Run step 3 (calibration) "
            "first, or set the correction path explicitly."
        )
    compensation = fpd.load_compensation_json(correction_json, **provenance)
    if FLUX_TAIL_COMPENSATION_GAIN != 1.0:
        compensation = fpd.scale_compensation_gain(compensation, FLUX_TAIL_COMPENSATION_GAIN)
    print(f"    Applying flux-tail compensation: {correction_json}")
    print(f"      segments = {len(compensation['segment_edges_ns'])}, gain = {FLUX_TAIL_COMPENSATION_GAIN}")
    return compensation


def _resolve_step6_correction(p, correction_json, outer_folder):
    if not bool(p.get("apply_flux_tail_compensation", True)):
        print("[6] Flux-tail compensation disabled by "
              "apply_flux_tail_compensation=False; running uncorrected.")
        return None, "uncorrected"
    return _load_correction(correction_json, outer_folder), "distortion-corrected"


def _wall_clock_seconds(duration_min):
    if duration_min is None:
        return None
    duration_min = float(duration_min)
    return 60.0 * duration_min if duration_min > 0 else None


def _resolve_resonator_lookup(latest_lookup_csv):
    lookup_csv = RESONATOR_LOOKUP_CSV or latest_lookup_csv
    if USE_RESONATOR_LOOKUP:
        if lookup_csv is None:
            raise RuntimeError(
                "USE_RESONATOR_LOOKUP=True but no lookup CSV is available. Run step 1 "
                "(resonator spec) in this same session, or set RESONATOR_LOOKUP_CSV to a "
                "saved *_resonator_lookup.csv path."
            )
        return lookup_csv
    if RESONATOR_FIT_PARAMS is not None:
        return None
    return lookup_csv


def _dc_vec(p):
    return fpd.build_inclusive_sweep(p["dc_min"], p["dc_max"], p["dc_step"])


def _step6_dc_vec(p):
    if p.get("freq_step_mhz", None) is None:
        return _dc_vec(p)
    if FLUX_FIT_PARAMS is None:
        raise RuntimeError("Step 6 freq_step_mhz needs FLUX_FIT_PARAMS: run step 2 "
                           "and paste the printed values at the top of this file.")
    return _build_freq_uniform_dc_vec(p)


def _freq_vec_mhz(p):
    v = np.arange(p["freq_min"], p["freq_max"], p["freq_step"])
    if v.size == 0:
        raise ValueError(f"empty frequency vector: need freq_min < freq_max with freq_step > 0 "
                         f"(got freq_min={p['freq_min']}, freq_max={p['freq_max']}, "
                         f"freq_step={p['freq_step']})")
    return v


def _p3_fit():
    return FLUX_FIT_PARAMS if P3_FLUX_FIT_PARAMS is None else P3_FLUX_FIT_PARAMS


def _auto_freq_window(p, dc_baseline, dc_target):
    if not (p.get("auto_center_frequency_window", True) and _p3_fit() is not None):
        return p["auto_freq_absolute_min_mhz"], p["auto_freq_absolute_max_mhz"]
    f = fx.estimate_fit_frequency_ghz_array(
        _p3_fit(), np.array([float(dc_baseline), float(dc_target)])) * 1e3
    margin = max(40.0, 0.5 * abs(f[1] - f[0]))
    lo = max(min(f) - margin, p["auto_freq_absolute_min_mhz"])
    hi = min(max(f) + margin, p["auto_freq_absolute_max_mhz"])
    return lo, hi


def _build_freq_uniform_dc_vec(p):
    dc_vec = fx.build_freq_uniform_dc_vec(p["dc_min"], p["dc_max"],
                                          float(p["freq_step_mhz"]) * 1e6, FLUX_FIT_PARAMS)
    f_edges = fx.estimate_fit_frequency_ghz_array(
        FLUX_FIT_PARAMS, np.array([float(dc_vec.min()), float(dc_vec.max())]))
    print(f"[6] freq-uniform DC scan from flux fit: {len(dc_vec)} points at "
          f"{p['freq_step_mhz']:g} MHz steps "
          f"(DC {dc_vec.min():+.0f}..{dc_vec.max():+.0f} DAC, "
          f"f {min(f_edges):.3f}..{max(f_edges):.3f} GHz)")
    return dc_vec


def run_step1_resonator_spec(outer_folder, soc, soccfg):
    p = P1_RESONATOR
    f_vec = _freq_vec_mhz(p)
    dc_vec = _dc_vec(p)
    print(f"[1] Resonator spectroscopy vs flux: {len(f_vec)} IF x {len(dc_vec)} DC points")
    cfg = ProductionResetSession.passive().apply(BaseConfig)
    cfg["shots"] = cfg["reps"] = int(p["shots"])
    cfg["ff_park_gain"] = _baseline_dc_offset()
    cfg["relax_delay"] = 50
    cfg["trans_freq_start"] = p["freq_min"]
    cfg["trans_freq_stop"] = p["freq_max"]
    cfg["TransNumPoints"] = len(f_vec)
    cfg["trans_freq_vec"] = f_vec
    cfg["ff_gain_vec"] = dc_vec
    cfg["ff_settle_us"] = 20.0
    if p.get("spec_amp") is not None:
        cfg["read_pulse_gain"] = int(p["spec_amp"])
    if p.get("spec_len_us") is not None:
        cfg["read_length"] = float(p["spec_len_us"])
    exp = TransmissionVsFFGain(
        soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
        suffix="Resonator_Spec_vs_Flux", cfg=cfg,
        save_resonator_lookup=SAVE_RESONATOR_LOOKUP,
        resonator_lookup_smooth_points=p.get("lookup_smooth_points", None),
        park_gain=_baseline_dc_offset(),
    )
    data = exp.acquire(progress=True, plotDisp=bool(p.get("live_plot", True)) and LIVE_PLOTS)
    lookup_csv = data['data'].get('resonator_lookup_csv')
    print("[1] Done. To make steps 2-4 track the readout freq with flux (QUA-style), paste the printed")
    print("    'dispersive fit parameters' 7-tuple into RESONATOR_FIT_PARAMS at the top of this file")
    print("    (keep USE_RESONATOR_LOOKUP=False).  Leave it None for a flat readout IF.")
    if lookup_csv:
        print(f"[1] Measured-dip lookup table saved: {lookup_csv}")
    return lookup_csv


def run_step2_qubit_spec_full_range(outer_folder, soc, soccfg, resonator_lookup_csv=None):
    p = P2_QUBIT_SPEC_FULL
    dc_vec = _dc_vec(p)
    frequencies = _freq_vec_mhz(p)
    print(f"[2] Qubit spec vs flux: "
          f"{frequencies[0] / 1e3:.3f}-{frequencies[-1] / 1e3:.3f} GHz x {len(dc_vec)} DC points")
    cfg = _spec_cfg(p, extra={
        "qubit_freq_start": frequencies[0], "qubit_freq_stop": frequencies[-1],
        "qubit_freq_step": p["freq_step"],
        "qubit_freq_expts": len(frequencies),
    })
    exp = QubitLongTimeSpecVsFlux(
        soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
        suffix="Qubit_Spec_vs_Flux_Full_Range", cfg=cfg, step_tag="2",
        dc_vec=dc_vec,
        long_time_ns=p.get("settle_us", 20.) * 1e3, average_window_ns=0.0,
        readout_after_park=False,
        inter_target_wait_ns=p["relax_delay_us"] * 1e3,
        park_voltage=_baseline_dc_offset(),
        advanced_fit=bool(p.get("advanced_fit", True)),
        live_plot=bool(p.get("live_plot", True)) and LIVE_PLOTS,
        resonator_lookup_csv=resonator_lookup_csv,
    )
    data = exp.acquire(progress=True)
    print(f"[2] Done. raw_sweep CSV (fit offline): {data['data'].get('raw_sweep_csv')}")
    return data['data'].get('flux_fit_params')


_P3_INTERNAL_SETTINGS = {
    "trace_tracking_mode": "ripple_template_v1",
    "trace_polarity": "auto",
    "trace_shoulder": "auto",
    "trace_max_jump_mhz": 4.0,
    "trace_smoothing_window_points": 7,
    "trace_smoothing_polyorder": 2,
    "trace_use_smoothed_frequency": True,
    "trace_min_supported_fraction": 0.8,
}


def _step3_common_cfg(p):
    fmin, fmax = _auto_freq_window(p, _baseline_dc_offset(), TARGET_DC_OFFSET)
    if not 0 < fmin < fmax or p["freq_step"] <= 0:
        raise ValueError("P3 requires increasing absolute MHz limits and positive spacing")
    n = int(np.floor((fmax - fmin) / p["freq_step"] + 1e-8)) + 1
    if n < 5:
        raise ValueError("P3 spectroscopy window needs at least five points")
    park_readout = p.get("readout_after_park", True)
    cfg = _spec_cfg(p, extra={
        "qubit_freq_start": fmin, "qubit_freq_stop": fmin+(n-1)*p["freq_step"],
        "qubit_freq_expts": n, "readout_after_park": park_readout,
        "p3_matched": park_readout, "flux_predistortion_recovery_us": 5.,
    })
    if park_readout and "read_freq_mhz" not in p and "read_pulse_freq" in cfg:
        from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mQubitFluxStepResponse import _build_resonator_curve
        lookup = p.get("resonator_lookup_csv") or _resolve_resonator_lookup(None)
        cfg["read_pulse_freq"] = _build_resonator_curve(
            dict(cfg, r_IF=cfg["read_pulse_freq"] * 1e6), [_baseline_dc_offset()], lookup)[0] / 1e6
        # Freeze exactly this park frequency for the native and full-pulse blocks.
        cfg.pop("resonator_fit_parameters", None)
    return cfg


def _gain_suffix(gain):
    sign = "p" if float(gain) >= 0 else "m"
    milli = int(round(abs(float(gain)) * 1000))
    return f"gain_{sign}{milli:04d}"


def _gain_sweep_row(gain, dc_offset, exp, flux_tail_compensation):
    frequency_ghz = np.asarray(exp.data.get("extracted_qubit_frequency_ghz", []), dtype=float)
    time_ns = np.asarray(exp.data.get("t_vec", []), dtype=float)
    finite = np.isfinite(frequency_ghz)
    row = {
        "gain": float(gain),
        "dc_offset_V": float(dc_offset),
        "source_json": flux_tail_compensation.get("source", ""),
        "summary_png": exp.data.get("summary_image", ""),
        "step_response_png": exp.data.get("step_response_image", ""),
        "frequency_drift_zoom_png": exp.data.get("frequency_drift_zoom_image", ""),
        "frequency_drift_csv": exp.data.get("frequency_drift_csv", ""),
        "raw_sweep_csv": exp.data.get("raw_sweep_csv", exp.data.get("raw_sweep_csv_path", "")),
        "n_finite_frequency_points": int(np.count_nonzero(finite)),
        "multiplier_min": float(np.nanmin(flux_tail_compensation["multipliers"])),
        "multiplier_max": float(np.nanmax(flux_tail_compensation["multipliers"])),
        "multiplier_clipped": bool(flux_tail_compensation.get("gain_sweep_multiplier_clipped", False)),
    }
    if np.count_nonzero(finite) > 0:
        first = float(frequency_ghz[finite][0])
        drift_mhz = 1e3 * (frequency_ghz[finite] - first)
        finite_time_us = time_ns[finite] / 1e3 if time_ns.size == frequency_ghz.size else np.arange(drift_mhz.size)
        row.update(
            {
                "first_frequency_GHz": first,
                "median_frequency_GHz": float(np.nanmedian(frequency_ghz[finite])),
                "final_minus_first_MHz": float(drift_mhz[-1]),
                "min_minus_first_MHz": float(np.nanmin(drift_mhz)),
                "max_minus_first_MHz": float(np.nanmax(drift_mhz)),
                "peak_to_peak_MHz": float(np.nanmax(drift_mhz) - np.nanmin(drift_mhz)),
                "max_abs_minus_first_MHz": float(np.nanmax(np.abs(drift_mhz))),
                "rms_minus_first_MHz": float(np.sqrt(np.nanmean(drift_mhz**2))),
                "mean_abs_minus_first_MHz": float(np.nanmean(np.abs(drift_mhz))),
                "duration_us": float(finite_time_us[-1] - finite_time_us[0]) if finite_time_us.size > 1 else 0.0,
            }
        )
    else:
        row.update(
            {
                "first_frequency_GHz": np.nan,
                "median_frequency_GHz": np.nan,
                "final_minus_first_MHz": np.nan,
                "min_minus_first_MHz": np.nan,
                "max_minus_first_MHz": np.nan,
                "peak_to_peak_MHz": np.nan,
                "max_abs_minus_first_MHz": np.nan,
                "rms_minus_first_MHz": np.nan,
                "mean_abs_minus_first_MHz": np.nan,
                "duration_us": np.nan,
            }
        )

    voltage_response = np.asarray(exp.data.get("measured_voltage_step_response", []), dtype=float)
    finite_v = np.isfinite(voltage_response)
    if np.count_nonzero(finite_v) > 0:
        row.update(
            {
                "voltage_response_min": float(np.nanmin(voltage_response[finite_v])),
                "voltage_response_max": float(np.nanmax(voltage_response[finite_v])),
                "voltage_response_peak_to_peak": float(
                    np.nanmax(voltage_response[finite_v]) - np.nanmin(voltage_response[finite_v])
                ),
                "voltage_response_final_minus_one": float(voltage_response[finite_v][-1] - 1.0),
            }
        )
    else:
        row.update(
            {
                "voltage_response_min": np.nan,
                "voltage_response_max": np.nan,
                "voltage_response_peak_to_peak": np.nan,
                "voltage_response_final_minus_one": np.nan,
            }
        )
    return row


def _write_gain_sweep_summary_csv(experiments, rows):
    import csv
    from pathlib import Path
    if not rows:
        return None
    first_path = Path(experiments[0].iname)
    stem = first_path.stem
    marker = "_gain_"
    if marker in stem:
        stem = stem.split(marker)[0]
    csv_path = first_path.with_name(stem + "_gain_sweep_summary.csv")
    fieldnames = list(rows[0].keys())
    with open(csv_path, "w", newline="") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved gain sweep summary CSV: {csv_path}")
    return str(csv_path)


def _run_step3_experiment(p, soc, soccfg, outer_folder, suffix, flux_tail_compensation,
                          fit_rise_decay_bump_dc_correction, live_plot,
                          compose_with_applied_flux_tail_compensation=None,
                          composition_damping=None):
    p = {**_P3_INTERNAL_SETTINGS, **p}
    run_kind = "calibration" if fit_rise_decay_bump_dc_correction else "validation"
    print(f"Running flux-step {run_kind} target dc_offset={TARGET_DC_OFFSET:+.6f} DAC")
    if p.get("t_vec_us") is None:
        t_vec_ns = (
            np.arange(p["t_min_us"], p["t_max_us"], p["t_step_us"])
            * 1e3
        )
    else:
        t_vec_us = np.asarray(p["t_vec_us"], dtype=float)
        if (
            t_vec_us.ndim != 1
            or t_vec_us.size == 0
            or not np.all(np.isfinite(t_vec_us))
            or np.any(t_vec_us < 0.0)
            or np.any(np.diff(t_vec_us) <= 0.0)
        ):
            raise ValueError(
                "P3_STEP_RESPONSE['t_vec_us'] must be a finite, strictly "
                "increasing one-dimensional delay grid"
            )
        t_vec_ns = t_vec_us * 1e3
    exp = QubitFluxStepResponse(
        soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
        suffix=suffix, cfg=_step3_common_cfg(p),
        element=QUBIT, t_vec=t_vec_ns,
        dc_offset=TARGET_DC_OFFSET, baseline_dc_offset=_baseline_dc_offset(),
        shots=int(p["shots"]),
        flux_fit_params=_p3_fit(), flux_lookup_mode="fit",
        piecewise_response_domain=p.get("piecewise_response_domain", "voltage"),
        piecewise_response_model=p.get(
            "piecewise_response_model", "rise_decay_bump"
        ),
        piecewise_fit_start_ns=(
            None
            if p.get("correction_fit_start_us") is None
            else float(p["correction_fit_start_us"]) * 1e3
        ),
        piecewise_time_origin_ns=float(
            p.get("correction_time_origin_us", 0.0)
        ) * 1e3,
        live_plot=live_plot,
        fit_rise_decay_bump_dc_correction=fit_rise_decay_bump_dc_correction,
        piecewise_min_multiplier=p.get("piecewise_min_multiplier", 0.5),
        piecewise_max_multiplier=p.get("piecewise_max_multiplier", 1.5),
        piecewise_desired_response=p.get(
            "piecewise_desired_response", "unity"
        ),
        baseline_rearm_time_ns=float(p.get("baseline_rearm_us", 500.0)) * 1e3,
        flux_tail_compensation=flux_tail_compensation,
        compose_with_applied_flux_tail_compensation=bool(
            p.get("compose_with_applied_flux_tail_compensation", False)
            if compose_with_applied_flux_tail_compensation is None
            else compose_with_applied_flux_tail_compensation
        ),
        composition_damping=float(
            p.get("composition_damping", 0.5)
            if composition_damping is None
            else composition_damping
        ),
        trace_tracking_mode=p.get("trace_tracking_mode", "ridge"),
        trace_polarity=p.get("trace_polarity", None),
        trace_shoulder=p.get("trace_shoulder", "auto"),
        trace_max_jump_mhz=float(p.get("trace_max_jump_mhz", 4.0)),
        trace_smoothing_window_points=int(
            p.get("trace_smoothing_window_points", 7)
        ),
        trace_smoothing_polyorder=int(p.get("trace_smoothing_polyorder", 2)),
        trace_use_smoothed_frequency=bool(
            p.get("trace_use_smoothed_frequency", True)
        ),
        trace_min_supported_fraction=float(
            p.get("trace_min_supported_fraction", 0.8)
        ),
    )
    exp.acquire(progress=True)
    exp.save_data()
    exp.save_config()
    if not exp.data.get("trace_quality_accepted", True) and (
            fit_rise_decay_bump_dc_correction or flux_tail_compensation is not None):
        raise RuntimeError(f"P3 trace rejected. Raw map saved. {exp.data.get('trace_quality_reasons')}")
    if fit_rise_decay_bump_dc_correction and not exp.data.get("rise_decay_bump_dc_compensation_json"):
        fit_info = exp.data.get("rise_decay_bump_dc_correction_fit", {})
        raise RuntimeError(
            "This calibration run was expected to save a rise-decay-bump DC compensation JSON, "
            "but none was produced. The next validation run would otherwise fall back to an "
            f"old JSON. Fit info: success={fit_info.get('success')}, "
            f"error={fit_info.get('error')!r}. Check the just-saved raw sweep and trace plots."
        )
    plt.close("all")
    gc.collect()
    print(f"Flux step response for {QUBIT} at dc_offset={TARGET_DC_OFFSET:+.6f} DAC complete")
    return exp


def run_step3a_step_response_fit(outer_folder, soc, soccfg):
    p = P3_STEP_RESPONSE
    if _p3_fit() is None:
        raise RuntimeError("Step 3a needs FLUX_FIT_PARAMS: run step 2 and paste the "
                           "printed values at the top of this file.")
    fit = bool(p.get("fit_correction", True))
    print(f"[3a] Step-response {'FIT' if fit else 'CHECK'}: baseline={_baseline_dc_offset():+.4f} DAC -> "
          f"target={TARGET_DC_OFFSET:+.4f} DAC (no correction applied)")
    exp = _run_step3_experiment(
        p, soc, soccfg, outer_folder, suffix="Qubit_Flux_Step_Response",
        flux_tail_compensation=None, fit_rise_decay_bump_dc_correction=fit,
        live_plot=bool(p.get("live_plot", True)) and LIVE_PLOTS,
    )
    if not fit:
        return None
    correction_json = exp.data.get("rise_decay_bump_dc_compensation_json")
    if correction_json is None:
        raise RuntimeError("Step-response fit did not save a rise-decay-bump compensation JSON.")
    print(f"[3a] Saved correction JSON: {correction_json}")
    return correction_json


def run_step3b_step_response_correct(outer_folder, soc, soccfg, correction_json=None):
    p = P3_STEP_RESPONSE
    correction_json = correction_json or p.get("correction_json")
    fit_residual_composition = bool(p.get("fit_residual_composition", False))
    if correction_json is None:
        correction_json = fpd.find_latest_compensation_json(
            outer_folder, QUBIT,
            dc_offset=TARGET_DC_OFFSET, baseline_dc_offset=_baseline_dc_offset(),
            required_metadata=_correction_requirements(), match_mode="exact",
        )
        if correction_json is None:
            raise RuntimeError("No correction JSON found; run step 3a (fit) first.")
    base_comp = QubitFluxStepResponse.load_piecewise_dc_compensation_json(correction_json)
    fpd.validate_compensation_provenance(
        base_comp, qubit=QUBIT, dc_offset=TARGET_DC_OFFSET,
        baseline_dc_offset=_baseline_dc_offset(),
        required_metadata=_correction_requirements(), match_mode="exact",
    )

    if STEP3B_GAIN_SWEEP is not None:
        print(f"[3b] Step-response CORRECT (gain sweep {STEP3B_GAIN_SWEEP}): applying {correction_json}")
        print("[3b] Live plotting disabled during the gain sweep (multi-run Tk figures crash on Windows).")
        gain_sweep_values = ([float(STEP3B_GAIN_SWEEP)] if np.isscalar(STEP3B_GAIN_SWEEP)
                             else [float(gain) for gain in STEP3B_GAIN_SWEEP])
        for gain in gain_sweep_values:
            if not np.isfinite(gain) or gain < 0.0:
                raise ValueError("flux_tail_compensation_gain_sweep values must be finite and non-negative.")
        print(
            "Running flux-tail gain sweep with gains: "
            + ", ".join(f"{gain:.3f}" for gain in gain_sweep_values)
        )
        experiments = []
        gain_sweep_rows = []
        composed_json = None
        for gain in gain_sweep_values:
            run_flux_tail_compensation = fpd.scale_compensation_gain(
                base_comp, gain,
                rescale_composed=True,
                min_multiplier=p.get("piecewise_min_multiplier", 0.5),
                max_multiplier=p.get("piecewise_max_multiplier", 1.5),
            )
            suffix = f"Qubit_Flux_Step_Response_{_gain_suffix(gain)}"
            print(
                f"Gain-sweep validation: dc_offset={TARGET_DC_OFFSET:+.6f} DAC, "
                f"correction_gain={gain:.3f}"
            )
            exp = _run_step3_experiment(
                p, soc, soccfg, outer_folder, suffix=suffix,
                flux_tail_compensation=run_flux_tail_compensation,
                fit_rise_decay_bump_dc_correction=fit_residual_composition,
                live_plot=False,
                compose_with_applied_flux_tail_compensation=fit_residual_composition,
                composition_damping=p.get("residual_composition_damping", 0.5),
            )
            experiments.append(exp)
            gain_sweep_rows.append(_gain_sweep_row(gain, TARGET_DC_OFFSET, exp, run_flux_tail_compensation))
            if fit_residual_composition:
                composed_json = exp.data.get("rise_decay_bump_dc_compensation_json")
                if composed_json is None:
                    raise RuntimeError("Step 3b residual composition did not save a correction JSON.")
                fpd.load_compensation_json(composed_json)
        summary_csv = _write_gain_sweep_summary_csv(experiments, gain_sweep_rows)
        if summary_csv is not None:
            experiments[-1].data["gain_sweep_summary_csv"] = summary_csv
        if fit_residual_composition:
            correction_json = composed_json
            print(f"[3b] Saved final gain-sweep composed residual correction JSON: {composed_json}")
        print("[3b] Done. Pick the best gain from the *_gain_sweep_summary.csv, then set "
              "FLUX_TAIL_COMPENSATION_GAIN to it for steps 4 & 6.")
    else:
        print(f"[3b] Step-response CORRECT (gain {FLUX_TAIL_COMPENSATION_GAIN}): applying {correction_json}")
        compensation = fpd.scale_compensation_gain(
            base_comp, FLUX_TAIL_COMPENSATION_GAIN,
            min_multiplier=p.get("piecewise_min_multiplier", 0.5),
            max_multiplier=p.get("piecewise_max_multiplier", 1.5),
        )
        print(f"Applying fixed flux-tail compensation gain: {float(FLUX_TAIL_COMPENSATION_GAIN):.3f}")
        exp = _run_step3_experiment(
            p, soc, soccfg, outer_folder, suffix="Qubit_Flux_Step_Response",
            flux_tail_compensation=compensation,
            fit_rise_decay_bump_dc_correction=fit_residual_composition,
            live_plot=bool(p.get("live_plot", True)) and LIVE_PLOTS,
            compose_with_applied_flux_tail_compensation=fit_residual_composition,
            composition_damping=p.get("residual_composition_damping", 0.5),
        )
        if fit_residual_composition:
            composed_json = exp.data.get("rise_decay_bump_dc_compensation_json")
            if composed_json is None:
                raise RuntimeError("Step 3b residual composition did not save a correction JSON.")
            fpd.load_compensation_json(composed_json)
            print(f"[3b] Saved composed residual correction JSON: {composed_json}")
            correction_json = composed_json
        print("[3b] Inspect residual drift and the park return before P4.")
    return correction_json


def run_step3_full_pulse(outer_folder, soc, soccfg, correction_json=None):
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mP3FullPulse import run_full_pulse
    p = P3_STEP_RESPONSE
    source = correction_json or p.get("correction_json")
    if not source:
        raise ValueError("Pin correction_json for the full-pulse diagnostic")
    comp = fpd.load_compensation_json(
        source, qubit=QUBIT, dc_offset=TARGET_DC_OFFSET, baseline_dc_offset=_baseline_dc_offset(),
        required_metadata=_correction_requirements(), match_mode="exact")
    comp = fpd.scale_compensation_gain(comp, FLUX_TAIL_COMPENSATION_GAIN,
                                       p["piecewise_min_multiplier"], p["piecewise_max_multiplier"])
    if not comp["metadata"].get("ripple_frequency_reference"):
        raise ValueError("Full pulse requires the reviewed P3 ripple reference")
    return run_full_pulse(soc, soccfg, _step3_common_cfg(p), p, QUBIT, outer_folder,
                          TARGET_DC_OFFSET, comp)


def run_step4_long_time_spec(outer_folder, soc, soccfg, correction_json,
                             resonator_lookup_csv=None):
    p = P4_LONG_TIME
    dc_vec = QubitLongTimeSpecVsFlux.build_inclusive_sweep(p["dc_min"], p["dc_max"], p["dc_step"])
    flux_tail_compensation = _load_correction(correction_json or p.get("correction_json"), outer_folder)
    print(f"[4] Corrected qubit spec vs flux: "
          f"{len(dc_vec)} DC points")
    cfg = _spec_cfg(p, extra={
        "qubit_freq_start": p["freq_min"], "qubit_freq_stop": p["freq_max"],
        "qubit_freq_step": p["freq_step"],
        "qubit_freq_expts": len(_freq_vec_mhz(p)),
        "dt_pulseplay": float(p.get("dt_pulseplay_us", 0.5)),
        "dt_pulsedef": float(p.get("dt_pulsedef_us", 0.002)),
        "p3_matched": True, "flux_predistortion_recovery_us": 5.,
        "flux_settle_time_us": float(p.get("flux_settle_time_us", 0.5)),
    })
    exp = QubitLongTimeSpecVsFlux(
        soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
        suffix="Qubit_Long_Time_Frequency_vs_Flux", cfg=cfg, step_tag="4",
        dc_vec=dc_vec,
        long_time_ns=p["long_time_us"] * 1e3,
        average_window_ns=p.get("average_window_us", 0.0) * 1e3,
        average_step_ns=p.get("average_step_us", 0.016) * 1e3,
        park_voltage=_baseline_dc_offset(),
        inter_target_wait_ns=p.get("inter_target_wait_us", 2500.) * 1e3,
        post_readout_reset_ns=p.get("post_readout_reset_us", 2500.) * 1e3,
        readout_after_park=True, park_readout_settle_ns=5000.,
        flux_tail_compensation=flux_tail_compensation,
        advanced_fit=bool(p.get("advanced_fit", False)),
        live_plot=bool(p.get("live_plot", False)) and LIVE_PLOTS,
        resonator_lookup_csv=resonator_lookup_csv,
    )
    data = exp.acquire(progress=True)
    print(f"[4] Done. raw_sweep CSV (fit offline): {data['data'].get('raw_sweep_csv')}")
    return data


def run_step5_single_shot_cal(outer_folder, soc, soccfg):
    cfg = ProductionResetSession.passive().apply(dict(BaseConfig, ff_park_gain=_baseline_dc_offset()))
    print("[5] Single-shot readout calibration ...")
    cfg["shots"] = int(P5_SS_CAL["ss_shots"])
    cfg["qubit_pulse_style"] = "arb"
    cfg["qubit_gain"] = BaseConfig["qubit_pi_gain"]
    ss = SingleShot1Q(soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
                      suffix="SS_Cal", cfg=cfg, save=True, plot=True, min_F=0.0)
    ss.acquire(progress=True, plotDisp=LIVE_PLOTS)
    min_F = float(P5_SS_CAL.get("min_F", 0.6))
    if ss.max_F < min_F:
        raise RuntimeError(f"SS cal fidelity {ss.max_F:.3f} < {min_F}; aborting before the T1 step.")
    print(f"[5] SS cal complete (F={ss.max_F:.3f}).")
    return ss.calib_params


MAX_CONSECUTIVE_RUN_FAILURES = 3


def _run_one_stop_t1(factory, wall_clock_s, recalibrate=None, reprobe_s=None):
    series_start = datetime.now()
    base_path = None
    csv_path = None
    run_index = 0
    consecutive_failures = 0
    completed = 0
    last_cal = series_start
    while True:
        if (recalibrate is not None and reprobe_s and run_index > 0
                and (datetime.now() - last_cal).total_seconds() >= float(reprobe_s)):
            print(f"  [6] {(datetime.now() - last_cal).total_seconds() / 60:.0f} min "
                  f"since the last reset calibration -- re-probing between passes "
                  f"(~1 min; the pass grid and Ts are unchanged, only the reset "
                  f"parameters refresh).")
            try:
                recalibrate()
            except Exception as exc:
                print(f"  [6] re-probe failed ({type(exc).__name__}: {str(exc)[:120]}) "
                      f"-- keeping the previous reset calibration.")
            last_cal = datetime.now()
        run_start = datetime.now()
        repeat_metadata = build_wall_clock_repeat_metadata(run_start, series_start, run_index)
        if wall_clock_s is not None:
            print(f"  [6] wall-clock run {run_index + 1} "
                  f"(elapsed {repeat_metadata['wall_clock_elapsed_minutes_from_first_run']:.1f} min)")
        try:
            exp = factory(repeat_metadata)
            exp.acquire(progress=True)
        except KeyboardInterrupt:
            print(f"  [6] interrupted after {completed} completed run(s); "
                  + (f"the one-stop CSV holds them: {csv_path}" if csv_path
                     else "NOTHING was written -- this pass is lost."))
            break
        except Exception as exc:
            consecutive_failures += 1
            print(f"  [6] run {run_index + 1} FAILED ({type(exc).__name__}: "
                  f"{str(exc)[:160]})")
            if wall_clock_s is None:
                raise
            if consecutive_failures >= MAX_CONSECUTIVE_RUN_FAILURES:
                print(f"  [6] {consecutive_failures} consecutive failures -- stopping.  "
                      f"The one-stop CSV holds the {completed} run(s) that succeeded.")
                break
            print(f"  [6] transient failure {consecutive_failures}/"
                  f"{MAX_CONSECUTIVE_RUN_FAILURES}; continuing with the next pass so a "
                  f"single hiccup does not end a multi-day series.")
            run_index += 1
            if wall_clock_s is None or (datetime.now() - series_start).total_seconds() >= wall_clock_s:
                break
            continue
        consecutive_failures = 0
        completed += 1
        if base_path is None:
            base_path = _csv_base_from_pickle(exp.pname)
            try:
                exp.save_config()
            except Exception as exc:
                print(f"  [6] could not write the series config ({exc}); the one-stop "
                      f"CSV is still the primary record.")
        spec = get_wall_clock_repeat_spec(exp)
        full_spec = get_wall_clock_repeat_full_spec(exp) or {}
        run_full_data = {
            "run_metadata": repeat_metadata,
            "dc_vec": np.asarray(exp.dc_vec, dtype=float),
            "metric_column_name": spec["metric_column_name"],
            "metric_values": np.asarray(spec["metric_values"], dtype=float),
            "extra_metric_matrices": {
                key: np.asarray(values, dtype=float)
                for key, values in dict(spec.get("extra_metric_matrices", {})).items()
            },
            "axes": full_spec.get("axes", {}),
            "scalar_columns": full_spec.get("scalar_columns", {}),
            "array_columns": full_spec.get("array_columns", {}),
        }
        csv_path = save_wall_clock_repeat_full_outputs(
            base_path,
            spec["file_tag"],
            [run_full_data],
            append=completed > 1,
        )
        print(f"  [6] one-stop CSV updated after run {run_index + 1}: {csv_path}")
        if exp.data.get("interrupted"):
            print("  [6] that pass was interrupted; stopping the series.")
            break
        run_index += 1
        if wall_clock_s is None or (datetime.now() - series_start).total_seconds() >= wall_clock_s:
            break
    return csv_path



def _make_reset_recalibrator(base, soc, soccfg, outer_folder):
    if _RESET_SESSION.runtime_mode == "passive":
        return None

    def recalibrate():
        global _RESET_SESSION
        _RESET_SESSION = prepare_reset_session(
            RESET_MODE,
            outer_folder=outer_folder,
            qubit=QUBIT,
            base_cfg=dict(BaseConfig, ff_park_gain=_baseline_dc_offset()),
            soc=soc,
            soccfg=soccfg,
            purpose="TLSSpectroscopy",
        )
        refreshed = _RESET_SESSION.apply(base)
        base.clear()
        base.update(refreshed)
        print("  [6] automatic active-reset calibration refreshed.")

    return recalibrate


def _step6_needs_single_shot_calibration():
    return bool(
        (P6_3PT_T1["run"] or P6_5PT_T1["run"] or P6_FULL_T1["run"])
        and _RESET_SESSION.runtime_mode == "passive"
    )


def _t1_base_cfg(p, flux_tail_compensation, dc_vec):
    base = dict(BaseConfig)
    base.update({
        "ff_park_gain": _baseline_dc_offset(),
        "shots": int(p["shots"]),
        "ff_gain_vec": dc_vec,
        "apply_flux_tail_compensation": bool(
            p.get("apply_flux_tail_compensation", True)),
        "flux_tail_compensation": flux_tail_compensation,
        "flux_fit_params": FLUX_FIT_PARAMS,
        "relax_delay": PASSIVE_T1_RESET_US,
        "qubit_pulse_style": "arb",
    })
    base = _RESET_SESSION.apply(base)
    if _RESET_SESSION.runtime_mode == "opx_unbounded":
        base["three_point_matched_refs"] = False
    return base


def run_step6_3pt_t1(outer_folder, soc, soccfg, calib_params, correction_json):
    plt.close("all")
    gc.collect()
    p = dict(P6_3PT_T1)
    if p.get("Ts_us") is None:
        raise RuntimeError('P6_3PT_T1["Ts_us"] must be set: the 3-point method runs '
                           'at one FIXED decay delay (production uses 60.0).')
    dc_vec = _step6_dc_vec(p)
    p["_projected_points"] = len(dc_vec) * 3
    flux_tail_compensation, correction_mode = _resolve_step6_correction(
        p, correction_json, outer_folder)
    wall_clock_s = _wall_clock_seconds(p.get("wall_clock_duration_min", None))
    print(f"[6] 3-point T1 vs flux ({correction_mode}): {len(dc_vec)} DC points, "
          f"{'single pass' if wall_clock_s is None else f'wall-clock {wall_clock_s / 60:.0f} min'}")
    base = _t1_base_cfg(p, flux_tail_compensation, dc_vec)
    correction_suffix = correction_mode.replace("-", "_")
    park_voltage = base.get("ff_park_gain", _baseline_dc_offset())

    def factory(repeat_metadata):
        return T13PointVsFlux(
            soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
            suffix=f"TLS_3pt_T1_vs_Flux_{correction_suffix}", cfg=dict(base),
            dc_vec=dc_vec, Ts_ns=int(round(p["Ts_us"] * 1e3)),
            shots=int(p["shots"]), calib_params=calib_params,
            park_voltage=park_voltage,
            min_ref_contrast=float(p.get("min_ref_contrast", 0.05)),
            max_plot_t1_multiple=p.get("max_plot_t1_multiple", 20.0),
            reset_mode=base["reset_mode"],
            flux_tail_compensation=flux_tail_compensation,
            repeat_metadata=repeat_metadata,
            write_outputs=False,
        )

    recalibrate = _make_reset_recalibrator(base, soc, soccfg, outer_folder)
    if recalibrate is not None and wall_clock_s is not None:
        print(f"[6] reset re-probe scheduled every {AUTOMATIC_RECALIBRATION_MIN:g} min between "
              f"passes so a multi-hour series tracks readout drift instead of "
              f"holding an hour-zero calibration.")
    csv_path = _run_one_stop_t1(
        factory, wall_clock_s, recalibrate=recalibrate,
        reprobe_s=AUTOMATIC_RECALIBRATION_MIN * 60.0)
    print(f"[6] Done. One-stop 3-point CSV: {csv_path}")


def _five_point_gains(p):
    if p.get("dc_min") is None or p.get("dc_max") is None:
        raise ValueError("Choose a P4 branch for P6_5PT_T1 first")
    gains = np.rint(_step6_dc_vec(p))
    if (not np.all(np.isfinite(gains)) or np.any(abs(gains) > 32767)
            or gains.size < 2 or np.any(np.diff(gains) <= 0)):
        raise ValueError("Choose a resolvable, increasing DAC grid for five-point spectroscopy")
    frequencies = fx.estimate_fit_frequency_ghz_array(FLUX_FIT_PARAMS, gains)
    if not (np.all(np.diff(frequencies) > 0) or np.all(np.diff(frequencies) < 0)):
        raise ValueError("Choose a single monotonic P4 branch for the TLS grid")
    return gains.astype(int)


def run_step6_5pt_t1(outer_folder, soc, soccfg, calib_params, correction_json):
    """Use QICK's existing matched, bidirectional P0/P1/three-survival program."""
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mT1VsFlux import T15PointVsFlux
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response.pulse import plan_point

    p = P6_5PT_T1
    gains = _five_point_gains(p)
    comp, mode = _resolve_step6_correction(p, correction_json, outer_folder)
    base = _t1_base_cfg(p, comp, gains)
    base.update(opx_t1_3pt_gain_lookup=True, flux_settle_time_us=.5,
                flux_predistortion_round_trip_mode="stateful",
                flux_predistortion_return_prefix_us=5. if comp else .5,
                flux_predistortion_recovery_us=5., flux_predistortion_overlap_payload_readout=False,
                flux_predistortion_timing_matched_off=not comp,
                opx_feedback_read_timing="official_wait_all", opx_feedback_pre_measure_sync=True,
                opx_feedback_flush_mode="off", opx_read_delay_us=10.)
    # Commands are affine in the requested excursion. Check both extrema before playback.
    for target in (gains[0], gains[-1]):
        for delay in [0., *p["decay_delays_us"]]:
            plan_point(float(p["reference_hold_us"])+delay, .5, base["read_length"],
                       PASSIVE_T1_RESET_US, _baseline_dc_offset(), target, comp)

    def factory(metadata):
        return T15PointVsFlux(
            soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
            suffix="TLS_5pt_T1_vs_Flux_"+mode.replace("-", "_"), cfg=dict(base), dc_vec=gains,
            decay_delays_us=p["decay_delays_us"], reference_hold_us=p["reference_hold_us"],
            shots=p["shots"], calib_params=calib_params, park_voltage=_baseline_dc_offset(),
            min_ref_contrast=p["min_ref_contrast"], max_relative_error=p["max_relative_error"],
            max_fit_t1_us=p["max_fit_t1_us"], reset_mode=base["reset_mode"],
            flux_tail_compensation=comp, repeat_metadata=metadata, write_outputs=False)

    return _run_one_stop_t1(factory, _wall_clock_seconds(p["wall_clock_duration_min"]),
                            recalibrate=_make_reset_recalibrator(base, soc, soccfg, outer_folder),
                            reprobe_s=60.*float(p["ss_recalibration_min"]))


def run_step6_full_t1_vs_flux(outer_folder, soc, soccfg, calib_params, correction_json):
    plt.close("all")
    gc.collect()
    p = dict(P6_FULL_T1)
    dc_vec = _step6_dc_vec(p)
    p["_projected_points"] = len(dc_vec) * int(p.get("t_points_default", 41))
    flux_tail_compensation, correction_mode = _resolve_step6_correction(
        p, correction_json, outer_folder)
    wall_clock_s = _wall_clock_seconds(p.get("wall_clock_duration_min", None))
    print(f"[6] Full T1 vs flux ({correction_mode}): {len(dc_vec)} DC points, "
          f"{'single pass' if wall_clock_s is None else f'wall-clock {wall_clock_s / 60:.0f} min'}")
    base = _t1_base_cfg(p, flux_tail_compensation, dc_vec)
    correction_suffix = correction_mode.replace("-", "_")
    park_voltage = base.get("ff_park_gain", _baseline_dc_offset())

    q_factor = p.get("quality_factor", None)
    notebook_fit = fx.flux_fit_params_to_notebook(FLUX_FIT_PARAMS) if q_factor is not None else None
    if q_factor is not None:
        tilt = float(FLUX_FIT_PARAMS[5]) if len(FLUX_FIT_PARAMS) > 5 else 0.0
        if abs(tilt) > 1e-9:
            print(f"[6] WARNING: FLUX_FIT_PARAMS tilt={tilt:+.4g} GHz/V is ignored by the per-dc Q t_max "
                  f"model (it uses the tilt-free transmon form).")
        print(f"[6] per-dc t_max from supplied Q = {q_factor:g}: "
              f"t_max(dc) = {float(p.get('auto_tmax_factor', 3.0)):g} x Q/(2*pi*f(dc)) using the flux fit")

    def factory(repeat_metadata):
        common = dict(soc=soc, soccfg=soccfg, path=QUBIT, outerFolder=outer_folder,
                      suffix=f"TLS_Full_T1_vs_Flux_{correction_suffix}", cfg=dict(base),
                      dc_vec=dc_vec, shots=int(p["shots"]), calib_params=calib_params,
                      park_voltage=park_voltage,
                      auto_tmax_factor=float(p.get("auto_tmax_factor", 3.0)),
                      T1_probe_cfg=p.get("T1_probe_cfg", None),
                      t_min_ns_default=float(p.get("t_min_us_default", 1.0)) * 1e3,
                      t_points_default=int(p.get("t_points_default", 41)),
                      reset_mode=base["reset_mode"],
                      flux_tail_compensation=flux_tail_compensation,
                      repeat_metadata=repeat_metadata,
                      write_outputs=False)
        if q_factor is not None:
            return T1FullCurveVsFluxFromFit(notebook_fit_params=notebook_fit,
                                            quality_factor=q_factor, **common)
        t_max_us = p.get("t_max_us", None)
        return T1FullCurveVsFlux(t_max_ns=(None if t_max_us is None else t_max_us * 1e3),
                                 **common)

    recalibrate = _make_reset_recalibrator(base, soc, soccfg, outer_folder)
    if recalibrate is not None and wall_clock_s is not None:
        print(f"[6] reset re-probe scheduled every {AUTOMATIC_RECALIBRATION_MIN:g} min between "
              f"passes so a multi-hour series tracks readout drift instead of "
              f"holding an hour-zero calibration.")
    csv_path = _run_one_stop_t1(
        factory, wall_clock_s, recalibrate=recalibrate,
        reprobe_s=AUTOMATIC_RECALIBRATION_MIN * 60.0)
    print(f"[6] Done. One-stop CSV: {csv_path}")


def main():
    global _RESET_SESSION
    outer_folder = outerFolder

    print("=" * 70)
    print(f"TLS spectroscopy pipeline | {QUBIT} | chip {CHIP_NAME_FOR_CONFIG}")
    print(f"park/baseline = {_baseline_dc_offset():+.0f} DAC | distortion-probe target = {TARGET_DC_OFFSET:+.0f} DAC")
    print(f"qubit-spec readout-IF source = {'measured-dip lookup' if USE_RESONATOR_LOOKUP else 'cosine fit'}")
    steps_enabled = [
        ("1_resonator_spec_vs_flux", P1_RESONATOR["run"]),
        ("2_qubit_spec_vs_flux_full_range", P2_QUBIT_SPEC_FULL["run"]),
        ("3a_step_response_fit", P3_STEP_RESPONSE["run_fit"]),
        ("3b_step_response_correct", P3_STEP_RESPONSE["run_correct"]),
        ("3_full_pulse", P3_STEP_RESPONSE.get("run_full_pulse", False)),
        ("4_long_time_spec_vs_flux", P4_LONG_TIME["run"]),
        ("5_single_shot_cal", P5_SS_CAL["run"]),
        ("6_3pt_t1_vs_flux", P6_3PT_T1["run"]),
        ("6_5pt_t1_vs_flux", P6_5PT_T1["run"]),
        ("6_full_t1_vs_flux", P6_FULL_T1["run"]),
    ]
    for name, on in steps_enabled:
        print(f"  {'[x]' if on else '[ ]'} {name}")
    print("=" * 70)

    if not any(on for _, on in steps_enabled):
        return
    p3 = P3_STEP_RESPONSE
    later = P4_LONG_TIME["run"] or P5_SS_CAL["run"] or any(
        stage["run"] for stage in (P6_3PT_T1, P6_5PT_T1, P6_FULL_T1))
    if p3["run_fit"] and not p3.get("fit_correction", True) and (
            p3["run_correct"] or p3.get("run_full_pulse") or later):
        raise ValueError("P3a check-only cannot supply a correction for later steps")
    if p3.get("run_full_pulse") and STEP3B_GAIN_SWEEP is not None:
        raise ValueError("Select one gain before the full-pulse diagnostic")
    correction_json = p3.get("correction_json")
    if (p3.get("run_full_pulse") or p3["run_correct"]) and not p3["run_fit"] and not correction_json:
        raise ValueError("Pin the P3 correction_json before running validation")
    if p3.get("run_full_pulse") and later:
        raise ValueError("Inspect all four full-pulse maps before advancing to P4 or P6")
    if P6_5PT_T1["run"]:
        _five_point_gains(P6_5PT_T1)
        if P6_5PT_T1["apply_flux_tail_compensation"] and not correction_json:
            raise ValueError("Pin the reviewed P3 correction_json for five-point TLS")
    _set_yoko_if_requested()
    soc, soccfg = makeProxy()
    calib_params = None
    latest_resonator_lookup_csv = None

    if P1_RESONATOR["run"]:
        latest_resonator_lookup_csv = run_step1_resonator_spec(outer_folder, soc, soccfg)
    if P2_QUBIT_SPEC_FULL["run"]:
        run_step2_qubit_spec_full_range(
            outer_folder, soc, soccfg, _resolve_resonator_lookup(latest_resonator_lookup_csv))
    if latest_resonator_lookup_csv and USE_RESONATOR_LOOKUP:
        P3_STEP_RESPONSE["resonator_lookup_csv"] = _resolve_resonator_lookup(latest_resonator_lookup_csv)
    if P3_STEP_RESPONSE["run_fit"]:
        correction_json = run_step3a_step_response_fit(outer_folder, soc, soccfg)
    if P3_STEP_RESPONSE["run_correct"]:
        correction_json = run_step3b_step_response_correct(outer_folder, soc, soccfg, correction_json)
    if P3_STEP_RESPONSE.get("run_full_pulse"):
        run_step3_full_pulse(outer_folder, soc, soccfg, correction_json)
    if P4_LONG_TIME["run"]:
        run_step4_long_time_spec(
            outer_folder, soc, soccfg, correction_json,
            _resolve_resonator_lookup(latest_resonator_lookup_csv))
    if P5_SS_CAL["run"]:
        calib_params = run_step5_single_shot_cal(outer_folder, soc, soccfg)
    if P6_3PT_T1["run"] or P6_5PT_T1["run"] or P6_FULL_T1["run"]:
        if normalize_reset_mode(RESET_MODE) == "opx_unbounded":
            _RESET_SESSION = prepare_reset_session(
                RESET_MODE,
                outer_folder=outer_folder,
                qubit=QUBIT,
                base_cfg=dict(BaseConfig, ff_park_gain=_baseline_dc_offset()),
                soc=soc,
                soccfg=soccfg,
                purpose="TLSSpectroscopy",
            )
            print(f"[reset] automatic calibration saved: {_RESET_SESSION.calibration_output}")
        else:
            _RESET_SESSION = ProductionResetSession.passive()
        if calib_params is None and _step6_needs_single_shot_calibration():
            print("[6] Step 5 was skipped; running single-shot calibration for the T1.")
            calib_params = run_step5_single_shot_cal(outer_folder, soc, soccfg)
        if P6_3PT_T1["run"]:
            run_step6_3pt_t1(outer_folder, soc, soccfg, calib_params, correction_json)
        if P6_5PT_T1["run"]:
            run_step6_5pt_t1(outer_folder, soc, soccfg, calib_params, correction_json)
        if P6_FULL_T1["run"]:
            run_step6_full_t1_vs_flux(outer_folder, soc, soccfg, calib_params,
                                      correction_json)

    print("\nTLS spectroscopy pipeline complete.")


if __name__ == "__main__":
    main()
