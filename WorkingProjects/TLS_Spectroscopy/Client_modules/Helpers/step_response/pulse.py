"""QICK timing for a variable target probe and matched full-excursion controls."""
from dataclasses import dataclass

import numpy as np

from ..ff_pulse import compensation_round_trip_segments


@dataclass(frozen=True)
class Point:
    events: tuple  # (absolute microseconds, signed DAC count), including return to park
    probe_us: float
    read_us: float
    cycle_us: float


def _grid(values):
    v = np.asarray(values, dtype=float)
    if v.ndim != 1 or not v.size or not np.all(np.isfinite(v)) or np.any(np.diff(v) <= 0):
        raise ValueError("Provide a finite, strictly increasing P3 time grid")
    return v


def matched_blocks(delays, probe, read, rearm, before, after, recovery=5.):
    """Park controls precede the *next* rising edge, after a real full excursion."""
    target, pre, post = map(_grid, (delays, before, after))
    baseline = recovery + read + rearm + pre
    if (min(len(pre), len(post), len(target)) < 3 or target[0] <= 0 or
            post[0] < recovery or baseline[0] <= post[-1] or pre[-1] + probe + read >= 0):
        raise ValueError("P3 park controls must fit after recovery and before the next edge")
    park = np.r_[post, baseline]
    return dict(target_ON=target, target_OFF=target, park_ON=park, park_OFF=park)


def plan_point(delay, probe, read, rearm, park, target, correction,
               *, park_hold_us=None, recovery=5.):
    """All times in us. A target probe is inside the excursion, a park probe is outside."""
    hold = delay + probe if park_hold_us is None else park_hold_us
    if not np.all(np.isfinite([delay, probe, read, rearm, hold, park, target, recovery])) or min(
            delay, probe, read, rearm, hold, recovery) <= 0:
        raise ValueError("Invalid P3 timing or flux gain")
    if correction is not None and (not correction.get('enabled', True) or
                                   correction.get('multiplier_clipped', False) or correction.get('gain_sweep_multiplier_clipped', False)):
        raise ValueError("Disabled or clipped P3 correction")
    cycle = hold + recovery + read + rearm
    start = delay if park_hold_us is None else hold + delay
    read_at = hold + recovery if park_hold_us is None else start + probe
    if (park_hold_us is not None and delay < recovery) or read_at + read >= cycle:
        raise ValueError("Probe/readout outside the fixed park cycle")
    events = []

    def add(t, gain):
        if not np.isfinite(gain) or abs(gain) > 32767:
            raise ValueError(f"Flux command {gain} outside signed DAC range at {t:g} us")
        code = round(float(gain))
        if not events or events[-1][1] != code:
            events.append((float(t), code))

    out, back = compensation_round_trip_segments(correction, hold, recovery)
    for t, segments in ((0., out), (hold, back)):
        for level, length in segments:
            add(t, park + level * (target - park))
            t += length
    add(t, park)
    return Point(tuple(events), start, read_at, cycle)


def validate_timing(cfg, correction):
    """Keep matched validation on the timing and park frequency used to fit P3a."""
    metadata = correction.get("metadata", {})
    for key, value in metadata.get("p3_timing", {}).items():
        if value is not None and cfg.get(key) != value:
            raise ValueError(f"P3 timing changed for {key}: expected {value}, got {cfg.get(key)}")
    if "p3_read_mhz" in metadata and not np.isclose(
            metadata["p3_read_mhz"], cfg["read_pulse_freq"], rtol=0, atol=1e-6):
        raise ValueError("P3 park readout frequency changed since the correction was fitted")
