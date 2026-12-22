"""Live switching-rate monitor: estimator, stream tap, monitor core, experiment hook.

docs/experiments/undriven_single_shot.md#live-rate-monitor. No window and no subprocess: the
monitor core runs headless and the experiment streams into a recording stand-in link.
"""

import json
import os
import time

import h5py
import numpy as np
import pytest
from matplotlib.figure import Figure

from qicklab.analysis import live_rate as lr
from qicklab.analysis.live_rate_monitor import LiveRateLink, MonitorCore, MonitorWindow
from qicklab.core.acquisition import StreamTap
from qicklab.core.fakes import FakeSoc, FakeSocCfg
from qicklab.experiments import undriven_single_shot as us_mod

T_US = 71.06
DT = T_US * 1e-6
# 2026-11-11 15:05 Q1 pass, model 0 of the live estimator (rounded)
MODEL = dict(
    g01_hz=317.0,
    g10_hz=434.0,
    Q=[[[0.81, 0.19], [0.59, 0.41]], [[0.49, 0.51], [0.26, 0.74]]],
    mu=[-1.43, 1.79],
    sig=[1.14, 0.90],
)
RATE = 0.5 * (MODEL["g01_hz"] + MODEL["g10_hz"])


def _iq(z, center=(0.1, -0.2), axis=(0.8, 0.6), sigma=0.15):
    """IQ shots whose projection on `axis` (from `center`) is z * sigma."""
    axis = np.asarray(axis) / np.linalg.norm(axis)
    perp = np.array([-axis[1], axis[0]])
    rng = np.random.default_rng(7)
    across = rng.normal(0.0, sigma, z.size)
    iq = np.asarray(center) + np.outer(z * sigma, axis) + np.outer(across, perp)
    return iq[:, 0].astype(np.float32), iq[:, 1].astype(np.float32)


def test_slow_flip_inverts():
    F = lr.slow_flip(300.0, 500.0, DT)
    assert np.allclose(F.sum(-1), 1.0)
    g01, g10 = lr.rates_from_flip(F, DT)
    assert g01 == pytest.approx(300.0) and g10 == pytest.approx(500.0)


def test_hmm_fit_recovers_the_rate():
    z, _ = lr.simulate_record(120_000, MODEL, DT, rng=1)
    fit = lr.fit_parity_blob_hmm(z, DT, mu=(-1.5, 1.5), sig=(1.0, 1.0))
    assert fit["rate_hz"] == pytest.approx(RATE, rel=0.15)
    assert fit["mu"] == pytest.approx(MODEL["mu"], abs=0.1)


def test_hmm_fit_converges_at_a_long_rep_period():
    """At 318 us per rep the blobs resolve the slow state poorly and plain EM gains little per
    iteration while far from the maximum: the fit used to stop there and read the rate low."""
    dt = 318e-6
    z, _ = lr.simulate_record(int(10 / dt), MODEL, dt, rng=4)
    fit = lr.HMMFit(z, dt, mu=(-1.5, 1.5), sig=(1.0, 1.0))
    ref = lr.HMMFit(z, dt, mu=(-1.5, 1.5), sig=(1.0, 1.0), tol=0.0, max_iter=400)
    for f in (fit, ref):
        while not f.done:
            f.step()
    assert ref.ll - fit.ll < 0.1
    assert fit.result()["rate_hz"] == pytest.approx(ref.result()["rate_hz"], rel=0.03)


def test_ml_rate_finds_the_peak_of_a_parabola():
    rates = lr.RATE_GRID_HZ
    x = np.log(rates)
    curve = -0.5 * ((x - np.log(500.0)) / 0.2) ** 2
    r, lo, hi = lr.ml_rate(curve, rates)
    assert r == pytest.approx(500.0, rel=0.01)
    assert np.log(hi / r) == pytest.approx(0.2, rel=0.05)


def _run_estimator(z, chunk=1400, **kw):
    est = lr.LiveRateEstimator(T_US, **kw)
    i, q = _iq(z)
    for a in range(0, z.size, chunk):
        est.feed(i[a : a + chunk], q[a : a + chunk])
        est.work(5.0)
    while not est.idle():
        est.work(5.0)
    est.close_burst()
    return est


def test_estimator_tracks_the_rate_and_flags_a_burst():
    n = int(40 / DT)  # 40 s
    scale = np.ones(n)
    a = int(25 / DT)
    b = a + int(0.3 / DT)  # 300 ms at 30x the rate
    scale[a:b] = 30.0
    z, _ = lr.simulate_record(n, MODEL, DT, rate_scale=scale, rng=3)
    est = _run_estimator(z)
    assert est.models and est.models[0]["reason"] == "first"
    quiet = est.rep_start.a < a - int(1 / DT)
    assert np.median(est.rate_slow.a[quiet, 0]) == pytest.approx(RATE, rel=0.25)
    assert len(est.bursts) == 1
    burst = est.bursts[0]
    assert burst["rep_start"] <= b and burst["rep_end"] >= a  # overlaps the injected window
    assert burst["peak_llr"] > 30 and not burst["suspect"]
    assert burst["peak_rate_hz"] > 5 * RATE


def test_estimator_recalibrates_after_a_jump():
    """An offset-charge jump moves the blobs: the model mismatch triggers a recalibration on
    the data after the jump, and no burst is flagged."""
    n = int(30 / DT)
    z, _ = lr.simulate_record(n, MODEL, DT, rng=5)
    jump = int(18 / DT)
    i, q = _iq(z)
    i2, q2 = _iq(z, center=(0.1 + 0.08, -0.2 + 0.06))
    i[jump:], q[jump:] = i2[jump:], q2[jump:]
    est = lr.LiveRateEstimator(T_US)
    for k in range(0, n, 1400):
        est.feed(i[k : k + 1400], q[k : k + 1400])
        est.work(5.0)
    while not est.idle():
        est.work(5.0)
    reasons = [m["reason"] for m in est.models]
    assert "model mismatch" in reasons
    after = [m for m in est.models if m["reason"] == "model mismatch"][0]
    assert after["rep_from"] >= jump - int(2 / DT)
    assert after["rate_hz"] == pytest.approx(RATE, rel=0.3)
    assert est.mismatches and est.mismatches[0][1] is not None
    assert not [b for b in est.bursts if not b["suspect"]]


def test_first_calibration_waits_for_cal_s_of_data():
    est = lr.LiveRateEstimator(T_US, cal_s=10.0)
    z, _ = lr.simulate_record(int(5 / DT), MODEL, DT, rng=2)
    est.feed(*_iq(z))
    est.work(5.0)
    assert est.model is None and est.idle() and est.llr.n == 0


# ------------------------------------------------------------------------------------------
# stream tap
# ------------------------------------------------------------------------------------------


class _Soc:
    def __init__(self):
        self.calls = []

    def start_readout(self, total, counter_addr=1, **kw):
        self.calls.append(("start_readout", total))

    def poll_data(self):
        self.calls.append(("poll_data",))
        return [(2, ([np.zeros((2, 2))], None))]

    def reload_mem(self):
        self.calls.append(("reload_mem",))
        return "ok"


def test_stream_tap_forwards_and_reports():
    soc, seen = _Soc(), []
    tap = StreamTap(
        soc, on_start=lambda total, **kw: seen.append(total), on_chunk=lambda d: seen.append(len(d))
    )
    assert tap.reload_mem() == "ok"
    tap.start_readout(5, counter_addr=1)
    out = tap.poll_data()
    assert out[0][0] == 2  # what the board returned, unchanged
    assert seen == [5, 1]
    assert ("start_readout", 5) in soc.calls


def test_stream_tap_switches_a_failing_callback_off(capsys):
    soc = _Soc()

    def boom(_):
        raise RuntimeError("monitor bug")

    tap = StreamTap(soc, on_chunk=boom)
    assert tap.poll_data()[0][0] == 2
    assert tap.poll_data()[0][0] == 2  # still forwarded
    assert isinstance(tap.callback_error, RuntimeError)
    assert capsys.readouterr().out.count("switched off") == 1


# ------------------------------------------------------------------------------------------
# monitor core (headless)
# ------------------------------------------------------------------------------------------


def test_monitor_core_end_to_end(tmp_path):
    n = int(25 / DT)
    scale = np.ones(n)
    a = int(18 / DT)
    scale[a : a + int(0.3 / DT)] = 30.0
    z, _ = lr.simulate_record(n, MODEL, DT, rate_scale=scale, rng=11)
    i, q = _iq(z)
    core = MonitorCore({"log_dir": str(tmp_path)}, echo=False)
    fname = str(tmp_path / "UndrivenSingleShot_2026_11_11_16_00_00_data.h5")
    wall0 = 1_800_000_000.0
    core.handle(
        dict(
            kind="start",
            label="x",
            fname=fname,
            qubit=1,
            bias_v=0.003,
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
                iu=i[k : k + m],
                qu=q[k : k + m],
                wall=wall0 + (k + m) * DT + 0.05,
            )
        )
        core.work(5.0)
        if k <= a < k + 1400:
            core.mark("source", wall=wall0 + a * DT)
    core.handle(dict(kind="stop", n=n, wall=wall0 + n * DT, reason="done"))
    while not core.acq.finalized:
        core.work(5.0)
    acq = core.acq
    assert acq.t0 == pytest.approx(wall0, abs=0.06)  # latency of the first chunk
    assert acq.markers[0]["rep"] == pytest.approx(a, abs=1500)
    assert len(acq.bursts) == 1 and acq.bursts[0]["wall_start"] == pytest.approx(
        wall0 + a * DT, abs=0.5
    )
    npz = np.load(str(tmp_path / "UndrivenSingleShot_2026_11_11_16_00_00_live.npz"))
    assert npz["rate_slow_hz"].shape[1] == 3 and npz["wall"].size == npz["llr"].size
    assert json.loads(str(npz["bursts"]))[0]["peak_llr"] > 30
    log = [json.loads(line) for line in open(core._log_path, encoding="utf-8")]
    kinds = [r["kind"] for r in log]
    assert kinds[0] == "start" and "marker" in kinds and "burst" in kinds and kinds[-1] == "stop"
    assert core.over["wall"].n >= 3  # session overview filled


def test_monitor_core_restarts_after_a_gap():
    core = MonitorCore({}, echo=False)
    z, _ = lr.simulate_record(30_000, MODEL, DT, rng=4)
    i, q = _iq(z)
    core.handle(
        dict(kind="start", label="g", fname=None, rep_period_us=T_US, shots=60_000, wall=1.0e9)
    )
    core.handle(dict(kind="chunk", n0=0, iu=i[:10_000], qu=q[:10_000], wall=1.0e9 + 1))
    core.handle(dict(kind="chunk", n0=15_000, iu=i[15_000:], qu=q[15_000:], wall=1.0e9 + 2))
    assert core.acq.offset == 15_000 and len(core.acq.segments) == 1
    assert core.acq.est.n_received == 15_000


def test_monitor_window_draws_when_the_strip_chart_is_empty():
    """Earlier bins all older than history_s (a calibration step ran between two USS passes;
    the new pass has no model yet): the strip chart is empty and must still draw."""

    class _FakePlt:  # what MonitorWindow uses of pyplot, on a plain Figure (no GUI)
        def figure(self, figsize=None):
            return Figure(figsize=figsize)

    core = MonitorCore({}, echo=False)
    wall0, k = 1.0e9, 5
    for name, g in core.fine.items():
        g.extend(np.full((k, 3), 300.0) if name.startswith("rate") else np.ones(k))
    core.fine["wall"] = lr._Grow()
    core.fine["wall"].extend(wall0 + 0.01 * np.arange(k))
    core.last_data_wall = wall0 + 3 * core.opts["history_s"]  # now: the bins scrolled out
    core.last_data_real = time.time()
    window = MonitorWindow(core, _FakePlt())
    window.refresh()  # was: IndexError, boolean index of size 1 on an empty array
    assert window.l_fast.get_xdata().size == 0


def test_link_without_a_monitor_drops_quietly():
    link = LiveRateLink()
    link.send({"kind": "chunk"})
    link.mark("x")
    assert link.dropped == 2 and not link.alive


# ------------------------------------------------------------------------------------------
# experiment hook, real program on the fake board
# ------------------------------------------------------------------------------------------


class _RecLink:
    def __init__(self):
        self.msgs = []

    def send(self, msg):
        self.msgs.append(msg)


def _cfg(shots):
    from qicklab.hardware.board import BaseConfig

    cfg = dict(BaseConfig)
    cfg.update(
        length=3.3,
        readout_length=3.0,
        adc_trig_offset=0.3,
        pulse_freq=7095.4,
        pulse_gain=1500,
        relax_delay=20.0,
        shots=shots,
        ts_bin_sizes=(1, 2),
        Read_Indeces=1,
        current_voltage=0.004,
    )
    return cfg


@pytest.mark.parametrize("live", [False, True])
def test_experiment_streams_its_shots(tmp_path, live):
    link = _RecLink() if live else None
    exp = us_mod.UndrivenSingleShot(
        path="UndrivenSingleShot",
        outerFolder=str(tmp_path) + os.sep,
        cfg=_cfg(3000),
        soc=FakeSoc(),
        soccfg=FakeSocCfg("A"),
        **({"live": link} if live else {}),
    )
    data = exp._acquire_at_bias()["data"]
    with h5py.File(exp.fname, "r") as f:
        saved = set(f.keys())
    if not live:
        assert "live_chunk_wall_clock" not in data and "live_chunk_wall_clock" not in saved
        assert "live" not in exp.__dict__
        return
    kinds = [m["kind"] for m in link.msgs]
    assert kinds[0] == "start" and kinds[-1] == "stop" and "chunk" in kinds
    start = link.msgs[0]
    assert start["qubit"] == 1 and start["bias_v"] == 0.004 and start["shots"] == 3000
    assert start["rep_period_us"] == pytest.approx(data["scheduled_rep_period_us"])
    chunks = [m for m in link.msgs if m["kind"] == "chunk"]
    iu = np.concatenate([m["iu"] for m in chunks])
    assert iu.size == 3000 and chunks[0]["n0"] == 0
    assert np.allclose(iu, data["i_raw1"], atol=1e-5)  # the same numbers as the saved shots
    assert data["live_chunk_count"][-1] == 3000 and "live_chunk_wall_clock" in saved
    assert link.msgs[-1]["reason"] == "done"


class _Yoko:
    def __init__(self):
        self.level = 0.0

    def query(self, _cmd):
        return str(self.level)


def test_charge_sweep_streams_each_bias(tmp_path, monkeypatch):
    """charge_sweep: one live acquisition per bias, each with its own bias, label and npz."""
    yoko = _Yoko()
    monkeypatch.setattr(us_mod, "ramp_to", lambda y, v: setattr(y, "level", v))
    link = _RecLink()
    cfg = _cfg(3000) | dict(
        charge_sweep=True, voltage_start=0.0, voltage_end=0.002, voltage_step=0.001
    )
    exp = us_mod.UndrivenSingleShot(
        path="UndrivenSingleShot",
        outerFolder=str(tmp_path) + os.sep,
        cfg=cfg,
        soc=FakeSoc(),
        soccfg=FakeSocCfg("A"),
        yoko=yoko,
        live=link,
    )
    data = exp.acquire()["data"]
    starts = [m for m in link.msgs if m["kind"] == "start"]
    assert [s["bias_v"] for s in starts] == [0.0, 0.001]
    assert [s["part"] for s in starts] == ["V0", "V1"]
    assert starts[0]["label"].endswith("_V0") and starts[1]["label"].endswith("_V1")
    assert [m["reason"] for m in link.msgs if m["kind"] == "stop"] == ["done", "done"]
    assert data["V0_live_chunk_count"][-1] == 3000 and data["V1_live_chunk_count"][-1] == 3000
    assert yoko.level == 0.0  # restored
    core = MonitorCore({}, echo=False)
    paths = {core._npz_path(type("A", (), {"meta": s})) for s in starts}
    stem = str(exp.fname)[: -len("_data.h5")]
    assert paths == {stem + "_V0_live.npz", stem + "_V1_live.npz"}
