"""Four matched spectroscopy maps using the same QICK backend as P3a/b."""
import hashlib
from pathlib import Path

import numpy as np

from ..CoreLib.Experiment import ExperimentClass
from ..Helpers.step_response.full_pulse import (
    save_full_pulse_outputs, save_full_pulse_spectra, track_full_pulse,
)
from ..Helpers.step_response.pulse import matched_blocks, validate_timing
from ..Helpers.step_response.ripple_tracker import reference_template_on_grid
from ..active_reset_OPX.qua_order import (
    QUAFluxSpectroscopyProgram, acquire_passive_flux_spectroscopy_grid,
)


def _axis(window, name):
    if window is None:
        raise ValueError(f"Set full_pulse['{name}'] to (min, max, step) in absolute MHz")
    low, high, step = map(float, window)
    if not np.all(np.isfinite(window)) or not 0 < low < high or step <= 0:
        raise ValueError(f"Invalid {name} window")
    n = round((high - low) / step)
    if n < 4 or not np.isclose(low + n*step, high, rtol=0, atol=1e-6):
        raise ValueError(f"{name} must span at least four whole frequency steps")
    return low + np.arange(n+1) * step


def run_full_pulse(soc, soccfg, cfg, p, qubit, folder, target, correction):
    """Compare native target probes and fixed-hold park probes. No correction fitting."""
    if not correction or not cfg.get("p3_matched"):
        raise ValueError("Full pulse requires a reviewed correction and matched park readout")
    validate_timing(cfg, correction)
    full = p["full_pulse"]
    probe, read, rearm = cfg["qubit_length"], cfg["read_length"], p["baseline_rearm_us"]
    blocks = matched_blocks(p["t_vec_us"], probe, read, rearm,
                            full["pre_step_us"], full["return_us"])
    hold = blocks["target_ON"][-1] + probe
    native = np.linspace(cfg["qubit_freq_start"], cfg["qubit_freq_stop"], cfg["qubit_freq_expts"])
    off = full.get("uncorrected_mhz")
    uncorrected = native if off is None else _axis(off, "uncorrected_mhz")
    park = _axis(full.get("park_mhz"), "park_mhz")
    # The ON trace must be a subwindow of the OFF reference, at identical spacing.
    if not (np.isclose(native[1]-native[0], uncorrected[1]-uncorrected[0], rtol=0, atol=1e-6)
            and np.all(np.isin(np.round(native, 6), np.round(uncorrected, 6)))):
        raise ValueError("ON and OFF frequency grids must be aligned and OFF must cover ON")
    ref = correction.get("metadata", {}).get("ripple_frequency_reference")
    if ref:
        reference_template_on_grid(native, ref, anchor_mhz=ref["template_anchor_mhz"])

    # Compile every case before the first board call, including signed DAC and PMEM checks.
    jobs = []
    for name, delays in blocks.items():
        region, condition = name.split("_")
        on, at_park = condition == "ON", region == "park"
        shots = full["shots_park" if at_park else "shots_corrected" if on else "shots_uncorrected"]
        if int(shots) != shots or shots <= 0:
            raise ValueError("P3 needs positive integer shots")
        warmup = int(at_park)
        run = dict(cfg, flux_tail_compensation=correction if on else None,
                   p3_park_hold_us=hold if at_park else None, shots=shots+warmup,
                   reps=shots+warmup, p3_block=name, p3_warmup=warmup)
        frequencies = park if at_park else native if on else uncorrected
        run.update(qubit_freq_start=float(frequencies[0]), qubit_freq_stop=float(frequencies[-1]),
                   qubit_freq_expts=len(frequencies), ff_gain=target,
                   p3_delays_us=delays.tolist(), p3_region=region, p3_condition=condition)
        args = dict(frequencies_mhz=frequencies,
                    dc_gains=[target], hold_times_us=delays,
                    read_frequencies_mhz=[cfg["read_pulse_freq"]], order="shot_frequency_dc_time",
                    baseline_rearm_us=rearm, post_readout_reset_us=0., readout_after_park=True)
        program = QUAFluxSpectroscopyProgram(soccfg, run, shots=run["shots"], **args)
        seconds = sum(pt.cycle_us for pt in program.flux_points[0])*1e-6*run["shots"]*len(args["frequencies_mhz"])
        print(f"[P3] {name} compiled, {seconds/60:.1f} min minimum")
        jobs.append((region, condition, run, args))

    maps = {"OFF": {}, "ON": {}}
    metadata = dict(label=qubit, return_mode="tls_stateful", target_dac=target,
                    park_dac=cfg["ff_park_gain"], raw_blocks={}, correction=correction,
                    comparison="Variable target holds, fixed longest excursion for park controls")
    base = None
    for region, condition, run, args in jobs:
        name = run["p3_block"]
        exp = ExperimentClass(path=qubit, outerFolder=folder, suffix="P3_full_"+name, cfg=run)
        if base is None:
            base = exp.dname.removesuffix("_"+name)
            if correction.get("source"):
                raw = Path(correction["source"]).read_bytes()
                Path(base+"_source.json").write_bytes(raw)
                metadata["source_sha256"] = hashlib.sha256(raw).hexdigest()
        print("[P3] Acquiring", name, flush=True)
        i, q, telemetry = acquire_passive_flux_spectroscopy_grid(soc, soccfg, run, **args)
        z = np.mean((i+1j*q)[:, 0, :, run["p3_warmup"]:], axis=2)
        times = args["hold_times_us"].copy()
        if region == "park":
            times += hold
            times[len(full["return_us"]):] -= hold + 5. + read + rearm
        order = np.argsort(times)
        z = z[:, order]
        block = dict(time_us=times[order], frequency_mhz=args["frequencies_mhz"],
                     magnitude_dbm=20*np.log10(np.maximum(abs(z), 1e-12)), I=z.real, Q=z.imag)
        maps[condition][region] = block
        exp.data = dict(block, telemetry=telemetry, config=run, target_dac=target)
        exp.pickle_data()
        exp.save_data(dict(block, target_dac=target))
        exp.save_config()
        metadata["raw_blocks"][name] = exp.pname
        print("[P3] Saved", exp.pname, flush=True)

    info = dict(hold_ns=round(hold*1000), probe_ns=round(probe*1000), metadata=metadata)
    paths = save_full_pulse_spectra(base, maps, **info)
    print("[P3] Spectra:", paths["spectra_png"])
    polarity = ref["polarity"] if ref else "bright"
    tracks = {"OFF": track_full_pulse(maps["OFF"], polarity=polarity)}
    tracks["ON"] = track_full_pulse(maps["ON"], reference_tracks=tracks["OFF"], polarity=polarity)
    save_full_pulse_outputs(base, tracks, **info)
    return maps
