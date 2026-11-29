"""Burst trace of the live-rate monitor: decoded switching before / during a flagged burst.

docs/experiments/undriven_single_shot.md#burst-trace. Simulated records of the 2026-11-11 Q1
model; the window is drawn on a plain matplotlib Figure (no GUI backend).
"""

import json

import numpy as np
import pytest
from matplotlib.figure import Figure

from qicklab.analysis import live_burst as lb
from qicklab.analysis import live_rate as lr
from qicklab.analysis.live_rate_monitor import MonitorCore, MonitorWindow

T_US = 71.06
DT = T_US * 1e-6
# 2026-11-11 15:05 Q1 pass, model 0 of the live estimator (rounded), as in test_live_rate.py
MODEL = dict(
    g01_hz=317.0,
    g10_hz=434.0,
    Q=[[[0.81, 0.19], [0.59, 0.41]], [[0.49, 0.51], [0.26, 0.74]]],
    mu=[-1.43, 1.79],
    sig=[1.14, 0.90],
)
RATE = 0.5 * (MODEL["g01_hz"] + MODEL["g10_hz"])
# projection = I: the trace sees z itself
IDENTITY = dict(MODEL, center=np.zeros(2), axis=np.array([1.0, 0.0]), mid=0.0, sigma=1.0)
IDENTITY["rate_hz"] = RATE


def _record(n, a, b, factor, rng):
    scale = np.ones(n)
    scale[a:b] = factor
    z, states = lr.simulate_record(n, MODEL, DT, rate_scale=scale, rng=rng)
    return z, states // 2


def test_trace_span_keeps_the_burst_and_context():
    a, b = 100_000, 100_000 + int(0.2 / DT)
    a0, b0 = lb.trace_span(a, b, DT, pre_ms=300.0, post_ms=150.0, max_s=3.0)
    assert (a - a0) * DT == pytest.approx(0.3, abs=1e-3)  # 300 ms > the 200 ms burst
    assert (b0 - b) * DT == pytest.approx(0.15, abs=1e-3)
    a0, b0 = lb.trace_span(a, a + int(5.0 / DT), DT, max_s=3.0)  # a 5 s burst: capped at 3 s
    assert (a - a0) * DT == pytest.approx(lb.PRE_MAX_S, abs=1e-3)
    assert (b0 - a0) * DT == pytest.approx(3.0, abs=1e-3)


def test_viterbi_follows_a_well_resolved_telegraph():
    model = dict(MODEL, Q=[[[0.99, 0.01], [0.99, 0.01]], [[0.01, 0.99], [0.01, 0.99]]])
    model.update(mu=[-4.0, 4.0], sig=[1.0, 1.0])
    n = 20_000
    z, states = lr.simulate_record(n, model, DT, rng=5)
    P, _ = lr.grid_matrices(dict(model, rate_hz=RATE), lr.RATE_GRID_HZ, DT)
    g = int(np.argmin(np.abs(lr.RATE_GRID_HZ - RATE)))
    s = lb.viterbi_slow_state(z, model, P, np.full(n, g))
    assert np.mean(s == states // 2) > 0.97


def test_burst_trace_shows_clean_then_elevated_switching():
    n = int(1.6 / DT)
    a, b = int(1.0 / DT), int(1.15 / DT)  # 150 ms at 10x the rate
    z, _ = _record(n, a, b, 10.0, rng=3)
    rows = np.column_stack([z, np.zeros(n)])
    a0, b0 = lb.trace_span(a, b, DT)
    tr = lb.burst_trace(rows[a0:b0], IDENTITY, DT, a0, a, b, rates_hz=lr.RATE_GRID_HZ)
    assert tr["t_ms"].size == b0 - a0 and tr["t_ms"][a - a0] == pytest.approx(0.0)
    assert set(np.unique(tr["state"])) <= {0, 1}
    before, during = tr["zooms"]
    assert before["b"] <= a - a0 <= during["a"] + 1  # A ends at the burst, B starts inside
    assert during["n_switches"] > 2 * max(before["n_switches"], 1)
    assert tr["rate_before"][0] == pytest.approx(RATE, rel=0.5)
    assert tr["rate_during"][0] > 4 * tr["rate_before"][0]
    windows = [round(rt["window_ms"]) for rt in tr["rate_traces"]]
    assert windows == [20, 100] and tr["decode_window_ms"] == pytest.approx(20, abs=0.1)
    # the sliding rate rises inside the burst and is back down well after it
    rt = tr["rate_traces"][1]
    inside = (rt["t_ms"] > 50) & (rt["t_ms"] < 100)
    quiet = rt["t_ms"] < -100
    assert np.median(rt["rate"][inside, 0]) > 4 * np.median(rt["rate"][quiet, 0])
    s = lb.trace_summary(tr)
    assert s["rate_ratio"] > 4 and s["switches_during"] == during["n_switches"]
    json.dumps(s)  # loggable


def test_draw_burst_trace_and_describe(tmp_path):
    n = int(1.0 / DT)
    a, b = int(0.5 / DT), int(0.6 / DT)
    z, _ = _record(n, a, b, 30.0, rng=8)
    tr = lb.burst_trace(
        np.column_stack([z, np.zeros(n)]), IDENTITY, DT, 0, a, b, rates_hz=lr.RATE_GRID_HZ
    )
    burst = dict(rep_start=a, rep_end=b, peak_llr=42.0, window_bins=10, suspect=True)
    title, sub, foot = lb.describe(tr, burst, label="x", qubit=1, wall=1.8e9, model_index=2)
    assert "Q1" in title and "LLR 42.0" in sub and "100 ms" in sub and "SUSPECT" in sub
    assert "P(high blob)" in foot
    fig = lb.draw_burst_trace(Figure(figsize=(13.5, 8.6)), tr, title, sub, foot)
    path = tmp_path / "trace.png"
    fig.savefig(path, dpi=60)
    assert path.stat().st_size > 10_000
    assert lb.fmt_rate(20_000.0, np.nan, np.nan, (20.0, 20_000.0)).startswith(">=")
    assert lb.fmt_rate(500.0, 400.0, 600.0, (20.0, 20_000.0)) == "500 Hz (400 Hz - 600 Hz)"


class _FakePlt:
    """What MonitorWindow uses of pyplot, on plain Figures (no GUI)."""

    def figure(self, figsize=None):
        return Figure(figsize=figsize)


def _monitor_with_a_burst(tmp_path, **options):
    """(MonitorCore, burst start rep) after a 16 s record with a 300 ms 30x burst at 13 s."""
    n = int(16 / DT)
    a = int(13 / DT)
    z, _ = _record(n, a, a + int(0.3 / DT), 30.0, rng=11)
    rows = np.column_stack([z, np.zeros(n)]).astype(np.float32)
    core = MonitorCore(dict(options, log_dir=str(tmp_path)), echo=False)
    wall0 = 1_800_000_000.0
    core.handle(
        dict(
            kind="start",
            label="x",
            fname=str(tmp_path / "UndrivenSingleShot_2026_11_12_16_00_00_data.h5"),
            qubit=1,
            rep_period_us=T_US,
            shots=n,
            wall=wall0,
        )
    )
    for k in range(0, n, 1400):
        m = min(1400, n - k)
        core.handle(
            dict(
                kind="chunk",
                n0=k,
                iu=rows[k : k + m, 0],
                qu=rows[k : k + m, 1],
                wall=wall0 + (k + m) * DT,
            )
        )
        core.work(5.0)
    core.handle(dict(kind="stop", n=n, wall=wall0 + n * DT, reason="done"))
    while not core.acq.finalized:
        core.work(5.0)
    return core, a


def test_monitor_traces_a_burst_end_to_end(tmp_path):
    core, a = _monitor_with_a_burst(tmp_path)
    bursts = [bb for bb in core.acq.bursts if bb["rep_end"] >= a]
    assert bursts and all("trace" in bb for bb in core.acq.bursts)
    assert bursts[0]["trace"]["rate_ratio"] > 4
    log = [json.loads(line) for line in open(core._log_path, encoding="utf-8")]
    assert [r for r in log if r["kind"] == "trace"]
    npz = np.load(str(tmp_path / "UndrivenSingleShot_2026_11_12_16_00_00_live.npz"))
    assert "rate_during_hz" in json.loads(str(npz["bursts"]))[-1]["trace"]

    window = MonitorWindow(core, _FakePlt())
    window.show_traces()
    pngs = sorted(tmp_path.glob("live_burst_*.png"))
    assert len(pngs) == core.trace_seq and len(core.traces) == 1
    window.show_traces()  # nothing new: nothing redrawn
    assert len(sorted(tmp_path.glob("live_burst_*.png"))) == len(pngs)
    window.show_traces(again=True)  # key b
    assert window.burst_fig is not None


def test_burst_trace_off_still_flags_the_burst(tmp_path):
    """live_burst_trace=False (monitor option burst_trace): the burst is flagged and logged,
    but nothing is decoded, drawn or saved for it."""
    core, a = _monitor_with_a_burst(tmp_path, burst_trace=False)
    assert [bb for bb in core.acq.bursts if bb["rep_end"] >= a]
    assert not any("trace" in bb for bb in core.acq.bursts)
    assert core.trace_seq == 0 and not core.traces and not core._pending_traces
    log = [json.loads(line) for line in open(core._log_path, encoding="utf-8")]
    assert [r for r in log if r["kind"] == "burst"] and not [r for r in log if r["kind"] == "trace"]
    window = MonitorWindow(core, _FakePlt())
    window.show_traces()
    window.show_traces(again=True)  # key b: nothing to show
    assert window.burst_fig is None and not list(tmp_path.glob("live_burst_*.png"))
    assert "burst traces off" in window._side_text(core.now())
