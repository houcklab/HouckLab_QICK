"""Hardware-free tests: the ModifiedRamsey showcase trace (`<data>_trace.png`).

A parity record's moving average hops between two mixtures of g and e (the mapping), not
between the readout blobs, so the trace fits the two levels of the average and draws them when
resolved. A null record (no parity contrast) must draw without claiming a second level, and a
failure must only print. See docs/experiments/modified_ramsey.md#outputs.

    python -m pytest tests/test_mr_trace.py
"""

import os

import numpy as np
import pytest

import qicklab.experiments.modified_ramsey as mr_mod
from qicklab.analysis.telegraph_trace import pick_trace_window, trace_point_quality

DT_US = 42.0  # nucell Q6 rep period with active reset (2026-11-05 runner)
SIGMA = 0.1


def _mr_record(n, mapping=(0.2, 0.8), rate_hz=600.0, sep_sigma=3.0, seed=2):
    """Parity telegraph (rate_hz each way); each shot reads e with the parity's mapping
    probability and lands in the g or e blob, sep_sigma apart along I."""
    rng = np.random.default_rng(seed)
    flips = rng.random(n) < rate_hz * DT_US * 1e-6
    parity = np.cumsum(flips) % 2
    p_e = np.where(parity == 1, mapping[1], mapping[0])
    e = rng.random(n) < p_e
    i = 1.0 + (e - 0.5) * sep_sigma * SIGMA + rng.normal(0, SIGMA, n)
    q = 0.5 + rng.normal(0, SIGMA, n)
    return i, q, np.arange(n) * DT_US


def test_fitted_levels_sit_at_the_mapping_mixtures():
    i, q, t = _mr_record(50_000)
    qual = trace_point_quality(i, q, t)
    assert qual["separation_sigma"] == pytest.approx(3.0, abs=0.3)
    win = pick_trace_window(
        t, qual["z"], qual["keep"], qual["separation_sigma"], smooth_us=12 * DT_US, fit_levels=True
    )
    lo, hi = win["levels"]
    # z blobs at +-1.5: the levels are -1.5 + 3 p_e, smeared a little by the switching
    assert lo == pytest.approx(-0.9, abs=0.25) and hi == pytest.approx(0.9, abs=0.25)
    assert win["levels_separation"] > mr_mod._TRACE_LEVELS_MIN_SEPARATION
    s0, n = win["start"], win["n_shots"]
    seg = win["smoothed"][s0 : s0 + n]
    assert seg.min() < 0.5 * (lo + hi) < seg.max()  # both levels in the window


def test_default_levels_are_the_blob_means():
    """Without fit_levels the hysteresis is the UndrivenSingleShot one (blobs at +-sep/2)."""
    i, q, t = _mr_record(20_000)
    qual = trace_point_quality(i, q, t)
    win = pick_trace_window(t, qual["z"], qual["keep"], qual["separation_sigma"])
    sep = qual["separation_sigma"]
    assert win["levels"] == (-sep / 2, sep / 2) and np.isnan(win["levels_separation"])


def _display(tmp_path, i, q, cfg=None):
    exp = mr_mod.ModifiedRamsey(
        path="ModifiedRamsey", outerFolder=str(tmp_path / "Q6") + "/", cfg=cfg or {}
    )
    data = {
        "data": {
            "shots_i": i,
            "shots_q": q,
            "shot_time_us": np.arange(i.size) * DT_US,
            "scheduled_rep_period_us": DT_US,
            "tau_us": 1.171,
            "effective_tau_us": 1.171,
            "wait_us": 1.011,
            "df": 0.427,
            "use_pi_pulse": False,
        }
    }
    attrs = set(vars(exp))
    exp.display(data, plotDisp=False)
    assert set(vars(exp)) == attrs  # the trace sets no attribute (golden records them)
    return exp.iname[: -len(".png")] + "_trace.png"


def test_display_saves_the_trace_with_levels(tmp_path, capsys):
    trace = _display(tmp_path, *_mr_record(50_000)[:2], cfg={"current_voltage": 0.001})
    assert os.path.getsize(trace) > 10_000
    out = capsys.readouterr().out
    assert "[ModifiedRamsey] trace figure:" in out and "two levels" in out


def test_null_record_draws_without_a_second_level(tmp_path, capsys):
    """drive_off-like record: every shot a 50/50 mixture, no parity contrast."""
    trace = _display(
        tmp_path, *_mr_record(50_000, mapping=(0.5, 0.5))[:2], cfg={"mr_control_type": "drive_off"}
    )
    assert os.path.getsize(trace) > 10_000
    out = capsys.readouterr().out
    assert "no second level resolved" in out and "skipped" not in out


def test_short_record_shows_all_of_itself(tmp_path, capsys):
    """A 2000-shot diagnostic record (84 ms) is longer than the window; 100 shots (4 ms) is not."""
    _display(tmp_path, *_mr_record(100)[:2])
    out = capsys.readouterr().out
    assert "[ModifiedRamsey] trace figure:" in out and "skipped" not in out


def test_trace_failure_never_raises(tmp_path, capsys):
    exp = mr_mod.ModifiedRamsey(path="ModifiedRamsey", outerFolder=str(tmp_path) + "/", cfg={})
    exp._save_trace_figure({})
    assert "trace figure skipped" in capsys.readouterr().out
