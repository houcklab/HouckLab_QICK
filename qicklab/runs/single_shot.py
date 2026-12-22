"""Single-shot readout routines: blob calibration, undriven shots, readout/pulse optimisation, T1 single-shot."""

import time

import numpy as np

from qicklab.analysis.live_rate_monitor import live_link
from qicklab.analysis.readout import readout_assignment_errors
from qicklab.core.config import GAIN_MAX
from qicklab.core.experiment import finish
from qicklab.experiments.readout_optimize import QubitPulseOpt_wSingleShotFF, ReadOpt_wSingleShotFF
from qicklab.experiments.single_shot import SingleShotProgramFFMUX
from qicklab.experiments.t1_single_shot import T1_SS
from qicklab.experiments.undriven_readout_optimize import UndrivenReadoutOptimize
from qicklab.experiments.undriven_single_shot import UndrivenSingleShot, best_charge_bias
from qicklab.hardware.yoko import bias_held, ramp_to


def _extract_iq_from_singleshot_data(data_ss, state="g"):
    """
    Extracts SingleShotProgramFFMUX IQ arrays.

    state="g" uses ground-prep IQ.
    state="e" uses excited-prep IQ.
    state="thermal" uses thermal IQ if available.
    """
    d = data_ss["data"]

    key_pairs = {
        "g": [
            ("i_g0", "q_g0"),
            ("i_g", "q_g"),
            ("Ig", "Qg"),
        ],
        "e": [
            ("i_e0", "q_e0"),
            ("i_e", "q_e"),
            ("Ie", "Qe"),
        ],
        "thermal": [
            ("i_thermal0", "q_thermal0"),
            ("i_thermal", "q_thermal"),
        ],
    }

    for i_key, q_key in key_pairs.get(state, []):
        if i_key in d and q_key in d:
            return np.ravel(np.array(d[i_key])), np.ravel(np.array(d[q_key]))

    print("[SingleShot MR Calib] Available data keys:", d.keys())
    raise KeyError(f"Could not find raw I/Q arrays for state={state}.")


def get_apriori_separator_from_singleshot(
    ctx, ss_shots=1000, pulse_freq=None, current_voltage=None, pulse_gain=None, res_phase=None
):
    """
    Runs one SingleShot calibration using a pi pulse.
    Uses the returned ground/excited blobs to define a fixed separator.
    Also saves the SingleShot data/config/png through the normal SingleShot methods.
    pulse_freq: readout probe frequency [MHz] for the calibration (default: the working
    config's, the resonator centre); the g -> e axis is only valid at the probe it was
    measured at.
    current_voltage: the yoko bias [V] the calibration is taken at, recorded in its saved
    cfg (default: the working config's, i.e. the session bias; pass it when the caller has
    moved the yoko, as modified_ramsey_control does at V_sweet).
    pulse_gain, res_phase: readout gain [DAC units] and phase [register units] of the
    calibration (default: the working config's). A record read out with other values is
    rotated (phase) and scaled (gain) against the axis, so pass the record's.
    """

    cfg_ss = ctx.working_config()
    if pulse_freq is not None:
        cfg_ss["pulse_freq"] = float(pulse_freq)
    if current_voltage is not None:
        cfg_ss["current_voltage"] = float(current_voltage)
    if pulse_gain is not None:
        cfg_ss["pulse_gain"] = pulse_gain
    if res_phase is not None:
        cfg_ss["res_phase"] = res_phase
    cfg_ss["number_of_pulses"] = 1
    cfg_ss["shots"] = ss_shots
    cfg_ss["reps"] = ss_shots
    cfg_ss["qubit_gain"] = ctx.qubit_gain
    cfg_ss["f_ge"] = ctx.qubit_frequency_center
    cfg_ss["sigma"] = ctx.qubit_sigma
    cfg_ss["flattop_length"] = ctx.qubit_flattop
    cfg_ss["Qubit_number"] = ctx.Qubit_Readout
    cfg_ss["Read_Indeces"] = ctx.Qubit_Readout

    inst_ss = SingleShotProgramFFMUX(
        path="SingleShot_MRCalib",
        outerFolder=ctx.outerFolder,
        cfg=cfg_ss,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )

    data_ss = SingleShotProgramFFMUX.acquire(inst_ss)
    finish(SingleShotProgramFFMUX, inst_ss, data_ss, reraise=True, plotDisp=False)

    d = data_ss["data"]

    Ig = np.ravel(np.array(d["i_g0"]))
    Qg = np.ravel(np.array(d["q_g0"]))
    Ie = np.ravel(np.array(d["i_e0"]))
    Qe = np.ravel(np.array(d["q_e0"]))

    g_center = np.array([np.mean(Ig), np.mean(Qg)])
    e_center = np.array([np.mean(Ie), np.mean(Qe)])

    normal = e_center - g_center
    midpoint = 0.5 * (g_center + e_center)

    print("[ModifiedRamsey] A priori separator from saved SingleShot:")
    print(f"  g_center = {g_center}")
    print(f"  e_center = {e_center}")
    print(f"  midpoint = {midpoint}")
    print(f"  normal   = {normal}")
    print(f"  separation = {np.linalg.norm(normal):.6f}")

    return {
        "g_center": g_center,
        "e_center": e_center,
        "normal": normal,
        "midpoint": midpoint,
        "data_ss": data_ss,
    }


# Below this g/e contrast the T1_SS threshold barely separates the blobs (warn only).
T1SS_MIN_CALIBRATION_CONTRAST = 0.3


def _check_t1ss_discriminator(angle, threshold, source):
    """Raise ValueError unless `angle` and `threshold` are finite real numbers.

    A NaN threshold makes every shot count as |g> (val > nan is False), so the whole T1 curve
    would read 0 with no error; None raises a TypeError deep in the counting step.
    """
    for name, value in (("angle", angle), ("threshold", threshold)):
        try:
            ok = np.isfinite(float(value))
        except (TypeError, ValueError):
            ok = False
        if not ok:
            raise ValueError(
                f"run_t1_ss: {source} {name} is {value!r}, not a finite number; "
                "T1_SS would count every shot against it. See docs/experiments/t1_single_shot.md"
            )


def run_t1_ss(ctx, T1SS_params, SS_params):
    """T1 from thresholded single shots, `repetitions` times.

    Keys: docs/experiments/t1_single_shot.md.

    With calibrate_SS the angle/threshold come from a g / one-pi-pulse single_shot at the pi
    gain; the single_shot group's number_of_pulses and pi2_SS are not used (`SS_params` is kept
    for the call signature).
    """
    for _ in range(T1SS_params["repetitions"]):
        cfg = ctx.working_config()
        if T1SS_params["calibrate_SS"]:
            # Separate cfg: always one pi pulse at the pi gain (as in
            # get_apriori_separator_from_singleshot); nothing leaks into the T1 cfg.
            cfg_cal = ctx.working_config({"number_of_pulses": 1, "qubit_gain": ctx.qubit_gain})
            Instance_SingleShotProgram = SingleShotProgramFFMUX(
                path="SingleShot",
                outerFolder=ctx.outerFolder,
                cfg=cfg_cal,
                soc=ctx.soc,
                soccfg=ctx.soccfg,
            )
            data_SingleShotProgram = SingleShotProgramFFMUX.acquire(Instance_SingleShotProgram)
            finish(
                SingleShotProgramFFMUX,
                Instance_SingleShotProgram,
                data_SingleShotProgram,
                plotDisp=False,
            )
            if data_SingleShotProgram["data"].get("thermal_mode"):
                raise ValueError(
                    "run_t1_ss: the calibration single_shot ran in thermal mode; "
                    "its threshold is not a g/e discriminator"
                )
            angle = data_SingleShotProgram["data"]["angle"][0]
            threshold = data_SingleShotProgram["data"]["threshold"][0]
            _check_t1ss_discriminator(angle, threshold, "calibrated")
            # P(e|g), P(g|e) of the calibration shots under this angle/threshold, for the
            # readout-corrected curve (docs/experiments/t1_single_shot.md#analysis).
            readout_errors = readout_assignment_errors(
                *_extract_iq_from_singleshot_data(data_SingleShotProgram, "g"),
                *_extract_iq_from_singleshot_data(data_SingleShotProgram, "e"),
                angle,
                threshold,
            )
            print(
                f"[T1_SS] calibration P(e|g) = {readout_errors[0]:.4f}, "
                f"P(g|e) = {readout_errors[1]:.4f}"
            )
            # hist_process contrast (labelled fid); display() may overwrite the list with read 0's.
            contrast = np.ravel(np.asarray(Instance_SingleShotProgram.fid, dtype=float))[0]
            if contrast < T1SS_MIN_CALIBRATION_CONTRAST:
                print(
                    f"[T1_SS] WARNING calibration contrast {contrast:.3f} < "
                    f"{T1SS_MIN_CALIBRATION_CONTRAST}: the threshold barely separates g and e"
                )
        else:
            angle = T1SS_params["angle"]
            threshold = T1SS_params["threshold"]
            _check_t1ss_discriminator(angle, threshold, "T1SS_params")
            readout_errors = None
        print(angle, threshold)

        expt_cfg = {
            "start": 0,
            "step": T1SS_params["T1_step"],
            "expts": T1SS_params["T1_expts"],
            "reps": T1SS_params["reps"],
            "pi_gain": ctx.qubit_gain,
            "relax_delay": T1SS_params["relax_delay"],
        }
        cfg = cfg | expt_cfg
        iT1 = T1_SS(
            path="T1SS", cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg, outerFolder=ctx.outerFolder
        )
        dT1 = T1_SS.acquire(iT1, angle=angle, threshold=threshold, readout_errors=readout_errors)
        finish(T1_SS, iT1, dT1, plotDisp=False, figNum=2)

        time.sleep(10)
        ctx.soc.reset_gens()


def run_single_shot(ctx, SS_params):
    cfg = ctx.working_config()
    cfg["number_of_pulses"] = SS_params["number_of_pulses"]
    if SS_params["pi2_SS"]:
        cfg["qubit_gain"] = ctx.pi2_gain
    Instance_SingleShotProgram = SingleShotProgramFFMUX(
        path="SingleShot", outerFolder=ctx.outerFolder, cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg
    )
    data_SingleShotProgram = SingleShotProgramFFMUX.acquire(Instance_SingleShotProgram)
    finish(
        SingleShotProgramFFMUX,
        Instance_SingleShotProgram,
        data_SingleShotProgram,
        reraise=True,
        plotDisp=True,
    )
    print("Angle: ", data_SingleShotProgram["data"]["angle"][0])
    print("threshold: ", data_SingleShotProgram["data"]["threshold"][0])


def run_undriven_single_shot(ctx, US_params=None):
    """Single-shot readout with the qubit drive off, `Repeat` passes; returns per-acquisition data.

    With `readout_gain_sweep` (readout pulse_gain values) and/or `relax_delay_sweep`, each pass
    runs one acquisition per point of their grid, gain-major, each in the given order; the list
    holds Repeat x len(grid) data dicts, pass-major.
    With `charge_park_every` = N, passes 1, N+1, 2N+1, ... start with a charge sweep over the
    voltage_* grid (own files, not in the list) and park the yoko at its best-separated bias;
    the bias the step started at is restored at the end.
    Under yoko_fixed both charge_sweep and charge_park_every are off: every pass is an ordinary
    acquisition at the held bias.
    Uses the single-shot-regime config; `US_params` keys: docs/experiments/undriven_single_shot.md
    """
    US_params = US_params or {}
    overrides = {}
    if "Shots" in US_params:
        overrides["shots"] = US_params["Shots"]
    if "relax_delay" in US_params:
        overrides["relax_delay"] = US_params["relax_delay"]
    if "min_separation_sigma" in US_params:
        overrides["blob_min_separation_sigma"] = US_params["min_separation_sigma"]
    if "average_shots" in US_params:
        overrides["shot_average"] = US_params["average_shots"]
    if "bin_sizes" in US_params:
        overrides["ts_bin_sizes"] = US_params["bin_sizes"]
    # the charge range must come via US_params: the regime-B config has no charge_params
    overrides["charge_sweep"] = US_params.get("charge_sweep", False)
    for key in ("voltage_start", "voltage_end", "voltage_step", "charge_settle_s"):
        if key in US_params:
            overrides[key] = US_params[key]
    # charge tracking: every park_every passes a charge sweep, then park at its best bias
    park_every = _charge_park_every(US_params.get("charge_park_every"))
    if park_every is not None:
        if overrides["charge_sweep"]:
            raise ValueError(
                "charge_park_every runs its own charge sweeps; set charge_sweep=False with it"
            )
        if ctx.yoko is None:
            raise ValueError("charge_park_every needs the charge yoko (ctx.yoko is None)")
    if (overrides["charge_sweep"] or park_every is not None) and bias_held(
        ctx.yoko,
        "UndrivenSingleShot",
        ("charge_sweep" if overrides["charge_sweep"] else "charge_park_every")
        + " is off, every pass is one ordinary acquisition at this bias",
    ):
        overrides["charge_sweep"], park_every = False, None
    # parity proof: a pi-pulsed reference read in every rep (off: the cfg is not touched)
    pi_reference = bool(US_params.get("pi_reference", False))
    if pi_reference:
        for key in ("pi_reference_freq", "charge_period_v", "parity_hmm_max_pairs"):
            if US_params.get(key) is not None:
                overrides[key] = US_params[key]

    # one acquisition per (readout gain, relax_delay) grid point, swept inside each pass;
    # both grids are checked before anything is acquired (None: that knob is not swept)
    grids = {
        "pulse_gain": _readout_gain_grid(US_params.get("readout_gain_sweep")),
        "relax_delay": _relax_delay_grid(US_params.get("relax_delay_sweep")),
    }
    swept = [key for key, grid in grids.items() if grid is not None]
    point_overrides = [overrides]
    for key in swept:
        point_overrides = [p | {key: v} for p in point_overrides for v in grids[key]]

    # live-rate monitor: one window per Python process, fed by every main acquisition (not by
    # the charge-tracking sweeps); docs/experiments/undriven_single_shot.md#live-rate-monitor
    live = None
    if US_params.get("live_rate"):
        live = live_link(
            {
                "window_ms": US_params.get("live_window_ms"),
                "history_s": US_params.get("live_history_s"),
                "burst_llr": US_params.get("live_burst_llr"),
                "burst_trace": US_params.get("live_burst_trace"),
            }
        )

    # event trigger: a tProc marker-pin pulse on chosen shots of every main acquisition (not of
    # the charge-tracking sweeps), to start an external instrument;
    # docs/experiments/undriven_single_shot.md#event-trigger
    event = None
    if US_params.get("event_trigger_shot") is not None:
        event = {
            "shot": US_params.get("event_trigger_shot"),
            "every": US_params.get("event_trigger_every"),
            "pin": US_params.get("event_trigger_pin"),
            "width_us": US_params.get("event_trigger_width_us"),
        }

    def make(cfg, live=None, event=None):
        return UndrivenSingleShot(
            path="UndrivenSingleShot",
            outerFolder=ctx.outerFolder,
            cfg=cfg,
            soc=ctx.soc,
            soccfg=ctx.soccfg,
            yoko=ctx.yoko,
            **({"pi_reference": True} if pi_reference else {}),
            **({"live": live} if live is not None else {}),
            **({"event_trigger": event} if event is not None else {}),
        )

    n_repeat = max(1, int(US_params.get("Repeat", 1)))
    plot_disp = US_params.get("plotDisp", True)
    runs = []
    park = {}  # cfg keys of the parked bias (current_voltage, charge_park_sweep); {}: not parked
    v_home = float(ctx.yoko.query(":SOUR:LEV?")) if park_every is not None else None
    try:
        for k in range(n_repeat):
            if n_repeat > 1:
                print(f"\n[UndrivenSingleShot] pass {k + 1}/{n_repeat}")
            if park_every is not None and k % park_every == 0:
                park = _charge_park(ctx, make, overrides, US_params, park, v_home)
            sweep_rows = []
            for j, point in enumerate(point_overrides):
                if swept:
                    where = ", ".join(_SWEEP_COLUMNS[key][2].format(point[key]) for key in swept)
                    print(
                        f"\n[UndrivenSingleShot] sweep point {j + 1}/{len(point_overrides)}: {where}"
                    )
                # fresh per acquisition: the program mutates it
                inst = make(ctx.working_config(point | park), live=live, event=event)
                data = UndrivenSingleShot.acquire(inst)
                # only the last acquisition on screen: plotDisp blocks until the window is closed
                last = k == n_repeat - 1 and j == len(point_overrides) - 1
                finish(UndrivenSingleShot, inst, data, plotDisp=plot_disp and last)
                runs.append(data)
                if swept:
                    sweep_rows.append(([point[key] for key in swept], data))
            if swept:
                _print_sweep_summary(swept, sweep_rows)
    finally:
        if park_every is not None:
            # back to the bias the step started at: later steps must not inherit the park
            ramp_to(ctx.yoko, v_home)
    return runs


def _charge_park_every(value):
    """Passes per tracking charge sweep (int >= 1), or None when charge parking is off."""
    if value is None or value is False or value == 0:
        return None
    if isinstance(value, bool) or not float(value) == int(value) or int(value) < 1:
        raise ValueError(f"charge_park_every must be a whole number of passes >= 1, got {value!r}")
    return int(value)


def _charge_park(ctx, make, overrides, US_params, park, v_home):
    """Run one tracking charge sweep (own files), ramp to its best bias; return the park cfg keys.

    The sweep uses the step's settings with charge_sweep on and charge_park_shots shots per bias.
    Without a two-blob fit at any bias the previous park is kept (the start bias at first).
    """
    sweep = overrides | {"charge_sweep": True}
    if US_params.get("charge_park_shots") is not None:
        sweep["shots"] = US_params["charge_park_shots"]
    print("\n[UndrivenSingleShot] charge tracking sweep")
    inst = make(ctx.working_config(sweep))
    data = UndrivenSingleShot.acquire(inst)
    finish(UndrivenSingleShot, inst, data, plotDisp=False)
    best = best_charge_bias(data["data"])
    if best is None:
        keep = park.get("current_voltage", v_home)
        print(
            f"[UndrivenSingleShot] charge tracking: no bias shows two blobs; staying at "
            f"{keep:.6f} V"
        )
        ramp_to(ctx.yoko, keep)
        return park
    ramp_to(ctx.yoko, best["voltage"])
    settle_s = float(overrides.get("charge_settle_s", 0.0))
    if settle_s:
        time.sleep(settle_s)
    w = best["weights"]
    print(
        f"[UndrivenSingleShot] charge tracking: parked at {best['voltage']:.6f} V (bias "
        f"{best['index']}, separation {best['separation_sigma']:.2f} sigma, populations "
        f"{w[0]:.2f}/{w[1]:.2f})"
    )
    park_cfg = {"current_voltage": best["voltage"]}
    park_cfg["charge_park_sweep"] = str(inst.fname)  # which sweep chose this bias
    return park_cfg


def _readout_gain_grid(sweep):
    """The readout pulse_gain points [DAC units] of a sweep, or None when it is off.

    Checked before acquiring: integers in 0..GAIN_MAX (a register value, so no silent rounding).
    """
    if sweep is None:
        return None
    gains = np.atleast_1d(np.asarray(sweep, dtype=float)).tolist()
    if not gains:
        raise ValueError("readout_gain_sweep is empty: give the readout gains [DAC units] or None")
    if not all(np.isfinite(g) and g == int(g) and 0 <= g <= GAIN_MAX for g in gains):
        raise ValueError(
            f"readout_gain_sweep must be integers in 0..{GAIN_MAX} DAC units, got {gains}"
        )
    return [int(g) for g in gains]


def _relax_delay_grid(sweep):
    """The relax_delay points [us] of a sweep, or None when it is off; checked before acquiring."""
    if sweep is None:
        return None
    delays = [float(d) for d in np.atleast_1d(np.asarray(sweep, dtype=float))]
    if not delays:
        raise ValueError("relax_delay_sweep is empty: give the relax_delay values [us] or None")
    if not all(np.isfinite(d) and d >= 0 for d in delays):
        raise ValueError(f"relax_delay_sweep must be finite and >= 0 us, got {delays}")
    return delays


def _print_sweep_summary(swept, rows):
    """One line per sweep point and read: shot period, blob count / separation, switching rates.

    `swept` lists the cfg keys swept (_SWEEP_COLUMNS), `rows` holds (values, data) per point.
    """
    title = " x ".join(_SWEEP_COLUMNS[key][0] for key in swept)
    head = "  ".join(_SWEEP_COLUMNS[key][1] for key in swept)
    print(f"\n[UndrivenSingleShot] {title} sweep summary")
    print(f"  {head}  period [us]  read  n_blobs  sep [sigma]  gamma Markov / ACF / HMM [Hz]")
    for values, data in rows:
        point = "  ".join(f"{v:>{len(_SWEEP_COLUMNS[key][1])}g}" for key, v in zip(swept, values))
        d = data["data"]
        if "sweep_voltages" in d:  # charge sweep inside: per-bias rates are in its own file
            print(f"  {point}  (charge sweep: see its file's sweep_* arrays)")
            continue
        period = float(d["scheduled_rep_period_us"])
        for r in np.atleast_1d(d["read_indices"]).tolist():
            rates = [float(d[f"ts_{name}{r}"]) for name in _SUMMARY_RATES]
            print(
                f"  {point}  {period:11.3f}  {r:4d}  {int(d[f'n_blobs{r}']):7d}  "
                f"{float(d[f'separation_sigma{r}']):11.2f}  "
                + " / ".join(f"{g:.1f}" for g in rates)
            )


_SUMMARY_RATES = ("gamma_mean_hz", "acf_gamma_hz", "hmm_gamma_mean_hz")
# swept cfg key -> (summary title, column header, progress-line format), in grid order
_SWEEP_COLUMNS = {
    "pulse_gain": ("readout gain", "readout gain [DAC]", "readout gain {}"),
    "relax_delay": ("relax_delay", "relax_delay [us]", "relax_delay {} us"),
}


def run_undriven_readout_optimize(ctx, USRO_params):
    """Readout frequency x gain map of the undriven parity-blob separation, at the best charge bias.

    The reference point is the working config's readout (Readout.freq / gain of the readout
    qubit); the frequency grid is centered on freq_center (None: that freq). With charge_scan the
    yoko returns to the bias the step started at, also on error or Ctrl-C; under yoko_fixed the
    step runs as with charge_scan=False. Everything is checked before anything is acquired. Returns the data dict; the recommendation is printed, not
    written back. Keys: docs/experiments/undriven_readout_optimize.md
    """
    overrides = {"shots": _whole(USRO_params["shots"], "shots", 1)}
    if USRO_params["relax_delay"] is not None:
        overrides["relax_delay"] = float(USRO_params["relax_delay"])
    cfg = ctx.working_config(overrides)
    ref_freq, ref_gain = float(cfg["pulse_freq"]), int(cfg["pulse_gain"])
    center = ref_freq if USRO_params["freq_center"] is None else float(USRO_params["freq_center"])
    span = float(USRO_params["freq_span"])
    n_freq = _whole(USRO_params["freq_pts"], "freq_pts", 1)
    if not span >= 0:
        raise ValueError(f"freq_span must be >= 0 MHz, got {span}")
    freqs = np.linspace(center - span / 2, center + span / 2, n_freq) if n_freq > 1 else [center]
    gains = np.rint(
        np.linspace(
            float(USRO_params["gain_start"]),
            float(USRO_params["gain_stop"]),
            _whole(USRO_params["gain_pts"], "gain_pts", 1),
        )
    )
    if not all(0 <= g <= GAIN_MAX for g in gains):
        raise ValueError(f"readout gains must lie in 0..{GAIN_MAX} DAC units, got {gains.tolist()}")
    if len(set(gains.tolist())) < gains.size:
        raise ValueError(f"readout gains repeat after rounding to DAC units: {gains.tolist()}")
    voltages = None
    if USRO_params["charge_scan"] and ctx.yoko is None:
        raise ValueError("charge_scan needs the charge yoko (ctx.yoko is None)")
    if USRO_params["charge_scan"] and not bias_held(
        ctx.yoko,
        "UndrivenReadoutOptimize",
        "charge_scan is off, the whole map and the confirmation run at this bias",
    ):
        voltages = _charge_grid(
            USRO_params["voltage_start"], USRO_params["voltage_end"], USRO_params["voltage_step"]
        )
    charge_shots = USRO_params["charge_shots"]
    repark_below = float(USRO_params["repark_below"])
    if not 0 <= repark_below < 1:
        raise ValueError(f"repark_below must be in [0, 1), got {repark_below}")
    plan = {
        "freqs": freqs,
        "gains": gains.astype(int),
        "ref_freq": ref_freq,
        "ref_gain": ref_gain,
        "voltages": voltages,
        "shots": overrides["shots"],
        "charge_shots": overrides["shots"]
        if charge_shots is None
        else _whole(charge_shots, "charge_shots", 1),
        "settle_s": float(USRO_params["charge_settle_s"]),
        "ref_every": _whole(USRO_params["ref_every"], "ref_every", 1),
        "repark_below": repark_below,
        "confirm_shots": _whole(USRO_params["confirm_shots"], "confirm_shots", 0),
        "shuffle": bool(USRO_params["shuffle"]),
        "save_shots": bool(USRO_params["save_shots"]),
    }
    inst = UndrivenReadoutOptimize(
        path="UndrivenReadoutOptimize",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
        yoko=ctx.yoko if voltages is not None else None,
        plan=plan,
    )
    data = UndrivenReadoutOptimize.acquire(inst)
    finish(UndrivenReadoutOptimize, inst, data, plotDisp=USRO_params["plot_disp"])
    return data


def _whole(value, name, minimum):
    """`value` as an int >= minimum; ValueError naming the keyword otherwise."""
    if isinstance(value, bool) or not float(value) == int(value) or int(value) < minimum:
        raise ValueError(f"{name} must be a whole number >= {minimum}, got {value!r}")
    return int(value)


def _charge_grid(start, end, step):
    """np.arange(start, end, step) [V] of a charge scan, checked before the yoko moves."""
    if step == 0:
        raise ValueError("voltage_step must be non-zero")
    v = np.arange(float(start), float(end), float(step))
    if v.size == 0:
        raise ValueError(
            f"empty charge grid: voltage_start={start} voltage_end={end} voltage_step={step} "
            "(check the step sign)"
        )
    if np.any(np.abs(v) > 10):
        raise ValueError(f"charge grid exceeds +-10 V: {v.min()} to {v.max()}")
    return v


def run_readout_optimize(ctx, SS_R_params):
    span = SS_R_params["span"]
    cav_gain_start = SS_R_params["gain_start"]
    cav_gain_stop = SS_R_params["gain_stop"]
    cav_gain_pts = SS_R_params["gain_pts"]
    cav_trans_pts = SS_R_params["trans_pts"]
    cfg = ctx.working_config()
    cfg["number_of_pulses"] = 1
    exp_parameters = {
        "cav_gain_Start": cav_gain_start,
        "cav_gain_Stop": cav_gain_stop,
        "cav_gain_Points": cav_gain_pts,
        "trans_freq_start": cfg["pulse_freq"] - span / 2,
        "trans_freq_stop": cfg["pulse_freq"] + span / 2,
        "TransNumPoints": cav_trans_pts,
    }
    cfg = cfg | exp_parameters
    Instance_SingleShotOptimize = ReadOpt_wSingleShotFF(
        path="SingleShot_OptReadout",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )
    data_SingleShotProgramOptimize = ReadOpt_wSingleShotFF.acquire(Instance_SingleShotOptimize)
    finish(
        ReadOpt_wSingleShotFF,
        Instance_SingleShotOptimize,
        data_SingleShotProgramOptimize,
        reraise=True,
        plotDisp=True,
    )


def run_qubit_optimize(ctx, SS_Q_params, SS_params):
    qubit_frequency_centers = [
        ctx.Qubit_Parameters[str(Q_R)]["Qubit"]["Frequency"] for Q_R in SS_params["Qubit_Pulse"]
    ]
    q_gain_span = SS_Q_params["q_gain_span"]
    q_gain_pts = SS_Q_params["q_gain_pts"]
    q_freq_pts = SS_Q_params["q_freq_pts"]
    q_freq_span = SS_Q_params["q_freq_span"]
    cfg = ctx.working_config()
    cfg["number_of_pulses"] = SS_Q_params["number_of_pulses"]
    if cfg["pi2_SS"]:
        cfg["qubit_gain"] = ctx.pi2_gain
    Qubit_Pulse_Index = 0
    exp_parameters = {
        "qubit_gain_Start": max([0, int(cfg["qubit_gain"] - int(q_gain_span))]),
        "qubit_gain_Stop": min([32767, int(cfg["qubit_gain"] + int(q_gain_span))]),
        "qubit_gain_Points": q_gain_pts,
        "qubit_freq_start": qubit_frequency_centers[Qubit_Pulse_Index] - q_freq_span,
        "qubit_freq_stop": qubit_frequency_centers[Qubit_Pulse_Index] + q_freq_span,
        "QubitNumPoints": q_freq_pts,
        "number_of_pulses": SS_Q_params["number_of_pulses"],
    }
    print(exp_parameters)
    cfg = cfg | exp_parameters
    Instance_SingleShotOptimize = QubitPulseOpt_wSingleShotFF(
        path="SingleShot_OptQubit",
        outerFolder=ctx.outerFolder,
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
    )
    data_SingleShotProgramOptimize = QubitPulseOpt_wSingleShotFF.acquire(
        Instance_SingleShotOptimize, Qubit_Sweep_Index=Qubit_Pulse_Index
    )
    finish(
        QubitPulseOpt_wSingleShotFF,
        Instance_SingleShotOptimize,
        data_SingleShotProgramOptimize,
        reraise=True,
        plotDisp=True,
    )
    print(exp_parameters)
