"""Small controller-neutral bridge for saved and live 3A/3B maps."""

from __future__ import annotations

import numpy as np

from . import __version__
from .core import StepMap, TraceConfig, evaluate_trace_quality, extract_step_trace


def validate_applied_correction(prior, *, baseline_dc, target_dc, flux_channel):
    """Reject a 3B residual fit unless the exact applied step is identified."""
    if not isinstance(prior, dict) or prior.get("multiplier_clipped", False):
        raise ValueError("prior correction is missing or clipped")
    metadata = prior.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("prior correction has no step/channel metadata")
    try:
        baseline = float(metadata["baseline_dc_offset"])
        target = float(metadata["dc_offset"])
        channel = int(metadata["flux_channel"])
        edges = np.asarray(prior["segment_edges_ns"], dtype=float)
        levels = np.asarray(prior["multipliers"], dtype=float)
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError(f"prior correction metadata is incomplete: {exc}") from exc
    if (not np.isclose(baseline, baseline_dc, rtol=0, atol=1e-6) or
            not np.isclose(target, target_dc, rtol=0, atol=1e-6) or
            channel != int(flux_channel)):
        raise ValueError("prior correction does not match the measured step/channel")
    if (edges.size == 0 or edges.size != levels.size or edges[0] != 0 or
            not np.all(np.isfinite(edges)) or not np.all(np.isfinite(levels)) or
            np.any(np.diff(edges) <= 0)):
        raise ValueError("prior correction has an invalid piecewise waveform")


def analyze_native_map(frequency_ghz, time_ns, magnitude_dbm, phase_rad,
                       baseline_ghz, target_ghz, *, solve_window_us=None,
                       branch_preference="auto", polarity="auto",
                       max_jump_mhz=8.0, min_support_fraction=0.80):
    """Return only measured trace points and an explicit candidate-JSON gate.

    Native QUA and QICK delay vectors are in ns. No pulse or acquisition
    settings enter this function, and the raw map is never modified.
    """
    time_us = np.asarray(time_ns, dtype=float) / 1000.0
    scan = StepMap(np.asarray(frequency_ghz, dtype=float), time_us,
                   np.asarray(magnitude_dbm, dtype=float),
                   None if phase_rad is None else np.asarray(phase_rad, dtype=float))
    config = TraceConfig(branch_preference=branch_preference,
                         polarity=polarity, max_jump_mhz=max_jump_mhz,
                         min_support_fraction=min_support_fraction)
    trace = extract_step_trace(scan, baseline_ghz=float(baseline_ghz),
                               target_ghz=float(target_ghz), config=config)
    window = (float(time_us[0]), float(time_us[-1])) if solve_window_us is None else solve_window_us
    quality = evaluate_trace_quality(trace, scan, window, config=config)
    return {
        "trace_algorithm_version": __version__,
        "trace_tracking_mode": "consensus_v1",
        "trace_effective_polarity": config.polarity,
        "trace_effective_max_jump_mhz": config.max_jump_mhz,
        "trace_effective_min_support_fraction": config.min_support_fraction,
        "trace_signal_source": trace.signal_source,
        "trace_branch": trace.branch,
        "trace_candidates": trace.candidates,
        "trace_supported": trace.supported,
        "trace_ambiguity": trace.ambiguity,
        "trace_score": trace.score,
        "trace_lower_ghz": trace.lower_ghz,
        "trace_upper_ghz": trace.upper_ghz,
        "trace_quality_accepted": quality.accepted,
        "trace_quality_reasons": quality.reasons,
        "trace_quality_coverage": quality.coverage,
        "trace_quality_max_gap_us": quality.max_unsupported_gap_us,
        "trace_quality_edge_margin_mhz": quality.edge_margin_mhz,
        "extracted_qubit_frequency_ghz": trace.frequency_ghz,
    }


def analyze_ripple_map(frequency_ghz, time_ns, magnitude_dbm, target_ghz, *,
                       polarity="bright", min_support_fraction=0.80, reference=None):
    """Track actual spectral peaks; reference only their relative motion for inversion.

    The finite late-time median is assigned to the flux model's target. This is
    an explicit convention, NOT a measurement of the bare qubit frequency or
    proof that the step has settled. Reuse the saved reference for P3b, so an
    offset remaining after correction cannot disappear through reanchoring.
    """
    from .ripple_tracker import Settings, track_map

    time_us = np.asarray(time_ns, dtype=float) / 1000.0
    frequency_mhz = np.asarray(frequency_ghz, dtype=float) * 1000.0
    config = Settings(minimum_coverage=max(0.80, min_support_fraction))
    anchor = None
    if reference is not None:
        if (reference.get("method") != "finite_tail_median_v1" or
                not np.isclose(reference["target_frequency_ghz"], target_ghz,
                               rtol=0, atol=1e-9)):
            raise ValueError("Applied ripple reference does not match the target frequency")
        anchor = float(reference["template_anchor_mhz"])
        if not np.isfinite(reference["offset_ghz"]):
            raise ValueError("Applied ripple reference has no finite offset")
        polarity = reference["polarity"]
    candidates = [track_map(time_us, frequency_mhz, magnitude_dbm,
                            polarity=p, anchor_mhz=anchor, settings=config,
                            template_reference=reference)
                  for p in (["bright", "dark"] if polarity == "auto" else [polarity])]
    result = max(candidates, key=lambda r: (r["quality_accepted"], r["coverage"],
                                            np.nanmedian(r["registration_correlation"])))
    measured = result["frequency_mhz"] / 1000.0
    reasons = list(result["quality_reasons"])
    missing = np.flatnonzero(~result["supported"])
    max_gap = 0.0
    for group in np.split(missing, np.flatnonzero(np.diff(missing) > 1) + 1):
        if group.size:
            left, right = max(0, group[0]-1), min(len(time_us)-1, group[-1]+1)
            cadence = float(np.median(np.diff(time_us[left:right+1])))
            gap = float(time_us[group[-1]] - time_us[group[0]] + cadence)
            max_gap = max(max_gap, gap)
            allowed_gap = max(10.0, 2.0 * cadence)
            if gap > allowed_gap:
                reasons.append(f"unsupported gap {gap:g} us > {allowed_gap:g} us")
    if reference is None:
        start = time_us[-1] - config.tail_fraction * (time_us[-1] - time_us[0])
        tail = (time_us >= start) & result["supported"]
        count = int(np.count_nonzero(tail))
        required = max(3, int(np.ceil(.8 * np.count_nonzero(time_us >= start))))
        if count < required:
            reasons.append("insufficient_late_reference")
        center = float(np.median(measured[tail])) if count >= required else float("nan")
        reference = {
            "method": "finite_tail_median_v1",
            "interval_us": [float(start), float(time_us[-1])],
            "supported_points": count,
            "measured_reference_ghz": center,
            "reference_spread_mhz": float(np.std(result["frequency_mhz"][tail])) if count else None,
            "target_frequency_ghz": float(target_ghz),
            "offset_ghz": float(target_ghz - center),
            "template_anchor_mhz": float(result["anchor_mhz"]),
            "template_frequency_mhz": result["frequency_axis_mhz"].tolist(),
            "template_profile": result["template"].tolist(),
            "tracking_settings": result["settings"],
            "polarity": result["polarity"],
            "absolute_qubit_frequency_calibrated": False,
            "note": "Finite late-time reference; candidate corrects relative drift, not absolute DC calibration.",
        }
    aligned = measured + reference["offset_ghz"]
    return {
        "trace_algorithm_version": result["method"],
        "trace_tracking_mode": "ripple_template_v1",
        "trace_signal_source": "magnitude",
        "trace_branch": f"template_peak_{result['branch_index']}",
        "trace_supported": result["supported"],
        "trace_ambiguity": result["registration_ambiguous"],
        "trace_score": result["registration_correlation"],
        "trace_quality_accepted": not reasons,
        "trace_quality_reasons": reasons,
        "trace_quality_coverage": result["coverage"],
        "trace_quality_max_gap_us": max_gap,
        "ripple_tracking": result,
        "ripple_frequency_reference": reference,
        "measured_ripple_frequency_ghz": measured,
        "extracted_qubit_frequency_ghz": measured,
        "correction_frequency_ghz": aligned,
    }
