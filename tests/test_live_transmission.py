"""Live transmission window: its state, a headless draw, the CavitySpecFF hook on the fake board,
replay of a saved file and the recipe / run wiring. docs/experiments/transmission_fit.md#live-plot.
"""

import os
import tempfile

import h5py
import numpy as np
import pytest

from qicklab.analysis import live_transmission_monitor as ltm
from qicklab.analysis.fitting import hanger_model_db
from qicklab.core.context import Context
from qicklab.core.fakes import FakeSoc, FakeSocCfg
from qicklab.experiments.transmission import CavitySpecFF
from qicklab.hardware.board import BaseConfig
from qicklab.runs import groups as G
from qicklab.runs import recipes as R
from qicklab.runs import resonator as res_runs

CENTER = 7095.0


class _RecLink:
    def __init__(self):
        self.msgs = []

    def send(self, msg):
        self.msgs.append(msg)


def _sweep(f0, n=101, half=2.0, lo_mhz=0.0, fit=True, wall=1.0e9, center=CENTER, fname=None):
    """Messages of one synthetic sweep with a 0.3 MHz wide dip at f0 (absolute MHz)."""
    fpts = np.linspace(center - half, center + half, n) - lo_mhz
    s21 = 0.01 * (1 - 0.8 / (1 + 2j * (fpts + lo_mhz - f0) / 0.3))
    msgs = [dict(kind="start", label="t", fname=fname, fpts_mhz=fpts, lo_mhz=lo_mhz, wall=wall)]
    msgs += [
        dict(kind="point", i=k, I=s21[k].real, Q=s21[k].imag, wall=wall + 0.1 * (k + 1))
        for k in range(n)
    ]
    msgs.append(dict(kind="stop", reason="done", wall=wall + 0.1 * n))
    if fit:
        msgs.append(
            dict(kind="fit", failed=False, f_min_mhz=f0 - lo_mhz, f0_mhz=f0 - lo_mhz,
                 kappa_mhz=0.3, qint=3e4, qext=2e4, wall=wall)
        )  # fmt: skip
    return msgs


def test_core_tracks_points_dips_and_fit():
    core = ltm.TransmissionCore({"max_rows": 2})
    assert core.status() == "waiting for the first sweep"
    msgs = _sweep(7095.31, lo_mhz=1000.0)
    for m in msgs[:41]:
        core.handle(m)
    cur = core.current
    assert cur.n == 40 and cur.reason is None and "point 40/101" in core.status()
    assert cur.s_per_point() == pytest.approx(0.1)
    for m in msgs[41:]:
        core.handle(m)
    assert cur.raw_dip()[0] == pytest.approx(7095.31, abs=0.021)  # within half a grid step
    assert cur.dip() == (pytest.approx(7095.31), "fit")  # fit minimum + cavity_LO
    for f0 in (7095.2, 7095.1):
        for m in _sweep(f0, fit=False):
            core.handle(m)
    assert [s.number for s in core.sweeps] == [2, 3]  # trimmed to max_rows
    assert core.current.dip()[1] == "raw"


def test_window_draws_headless(tmp_path):
    core = ltm.TransmissionCore({"max_rows": 3, "snapshot_dir": str(tmp_path)})
    plt, win = ltm._make_window(core, headless=True)
    try:
        win.refresh(force=True)  # the window opens before the first sweep
        for k, f0 in enumerate((7095.30, 7095.32, 7095.36)):
            for m in _sweep(f0, n=101 + 50 * k, wall=1.0e9 + 100 * k):  # grids differ
                core.handle(m)
        for m in _sweep(7095.40, wall=1.0e9 + 400)[:30]:  # a fourth sweep, still running
            core.handle(m)
        win.refresh(force=True)
        assert sorted(win.meshes) == [2, 3, 4]  # one row per kept sweep
        ((_, fit_markers, _),) = win.dr_lines.values()  # one resonator (no Q<n> in the path)
        x, y = fit_markers.get_data()
        assert list(y) == [2, 3] and np.allclose(x, [0.0, 40.0])  # kHz from sweep 2's dip
        assert len(win.l_cur.get_xdata()) == 101 and win.l_now.get_xdata()  # newest point
        path = win.snapshot("test")
        assert os.path.isfile(path) and os.path.dirname(path) == str(tmp_path)
    finally:
        plt.close(win.fig)


# a qubit loop: three resonators far apart, each visited in turn, each drifting its own way
LOOP = {1: (7095.0, 10.0), 2: (7334.3, -20.0), 5: (7651.5, 0.0)}  # q: (centre MHz, kHz / visit)


def _loop_msgs(rounds=3):
    msgs = []
    for r in range(rounds):
        for k, (q, (c, step)) in enumerate(LOOP.items()):
            fname = os.path.join("V:", "data", f"Q{q}", "TransmissionFF", f"T_{r}_data.h5")
            msgs += _sweep(
                c + 0.1 + r * step * 1e-3, center=c, fname=fname, wall=1e9 + 10 * (3 * r + k)
            )
    return msgs


def test_qubit_loop_keeps_one_drift_per_resonator(tmp_path):
    core = ltm.TransmissionCore({"max_rows": 2})
    for m in _loop_msgs():
        core.handle(m)
    assert [g.label for g in core.groups.values()] == ["Q1", "Q2", "Q5"]
    assert [(s.group.label, s.visit) for s in core.sweeps] == [
        ("Q1", 2),
        ("Q2", 2),
        ("Q5", 2),
        ("Q1", 3),
        ("Q2", 3),
        ("Q5", 3),
    ]  # trimmed to max_rows per resonator, not overall
    for g in core.groups.values():  # each from its own first kept dip, in kHz
        step = LOOP[int(g.label[1:])][1]
        assert [(v, round(dk, 6)) for v, _, _, dk in core.drift(g)] == [(2, 0.0), (3, step)]
    assert "Q5 visit 3" in core.status()

    plt, win = ltm._make_window(core, headless=True)
    try:
        win.refresh(force=True)
        assert sorted(win.meshes) == [6, 9]  # the waterfall holds the current resonator (Q5) only
        assert win.ax_wf.get_xlim() == pytest.approx((7651.5 - 2.0, 7651.5 + 2.0))
        assert set(win.dr_lines) == {"Q1", "Q2", "Q5"}
        for key, (_, fit_markers, _) in win.dr_lines.items():
            assert np.allclose(fit_markers.get_xdata(), [0.0, LOOP[int(key[1:])][1]])
        assert win.ax_dr.get_xlim()[1] < 100  # kHz drifts, not the 556 MHz between resonators
        prev = [ln.get_xdata() for ln in win.l_prev if len(ln.get_xdata())]
        assert len(prev) == 1 and np.ptp(prev[0]) < 5  # Q5's earlier sweep, not Q1's or Q2's
        assert "Q2" in win._side_text() and "kHz" in win._side_text()
    finally:
        plt.close(win.fig)


def test_unlabelled_sweeps_group_by_grid():
    core = ltm.TransmissionCore()
    for c in (7095.0, 7334.3, 7095.0, 7095.5):  # 7095.5 overlaps the 7095.0 grid: same one
        for m in _sweep(c + 0.1, center=c):
            core.handle(m)
    assert [g.label for g in core.groups.values()] == ["7095", "7334"]
    assert [s.visit for s in core.sweeps] == [1, 1, 2, 3]


def _cfg(n=5):
    cfg = dict(BaseConfig)
    cfg.update(
        length=3.3,
        readout_length=3.0,
        adc_trig_offset=0.3,
        pulse_freq=CENTER,
        pulse_gain=1500,
        TransSpan=1.0,
        TransNumPoints=n,
        cav_relax_delay=30,
        reps=2,
        rounds=1,
        cavity_LO=0,
    )
    return cfg


@pytest.mark.parametrize("live", [False, True])
def test_cavity_spec_streams_its_points(tmp_path, live):
    link = _RecLink() if live else None
    exp = CavitySpecFF(
        path="TransmissionFF",
        outerFolder=str(tmp_path) + os.sep,
        cfg=_cfg(),
        soc=FakeSoc(),
        soccfg=FakeSocCfg("A"),
        **({"live": link} if live else {}),
    )
    data = exp.acquire()
    exp.save_data(data)
    with h5py.File(exp.fname, "r") as f:
        saved = set(f.keys())
    if not live:
        assert "live" not in exp.__dict__
        assert not {"point_wall_start", "point_wall_end"} & (set(data["data"]) | saved)
        return
    t0, t1 = data["data"]["point_wall_start"], data["data"]["point_wall_end"]
    assert t0.shape == t1.shape == (5,) and np.all(t1 >= t0) and np.all(np.diff(t0) > 0)
    assert np.all(t0[1:] >= t1[:-1])  # one point after the other
    assert {"point_wall_start", "point_wall_end"} <= saved
    kinds = [m["kind"] for m in link.msgs]
    assert kinds == ["start"] + ["point"] * 5 + ["stop"]
    assert np.allclose(link.msgs[0]["fpts_mhz"], data["data"]["fpts"])
    got_i = [m["I"] for m in link.msgs if m["kind"] == "point"]
    assert np.allclose(got_i, data["data"]["results"][0][0][0])  # the saved numbers
    assert link.msgs[-1]["reason"] == "done"
    exp.display(data, plotDisp=False, fit=True)
    assert link.msgs[-1]["kind"] == "fit"  # fitted or failed, the window is told
    replayed = ltm.replay_messages(exp.fname)
    assert [m["kind"] for m in replayed][:7] == kinds
    assert np.allclose([m["I"] for m in replayed if m["kind"] == "point"], got_i)


def test_replay_writes_nothing_next_to_the_raw_data(tmp_path, monkeypatch):
    raw, temp = tmp_path / "raw", tmp_path / "temp"
    raw.mkdir(), temp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(temp))
    exp = CavitySpecFF(
        path="TransmissionFF",
        outerFolder=str(raw) + os.sep,
        cfg=_cfg(),
        soc=FakeSoc(),
        soccfg=FakeSocCfg("A"),
    )
    exp.save_data(exp.acquire())
    before = sorted(raw.rglob("*"))
    ltm.replay([exp.fname], point_s=0, headless=True)
    assert sorted(raw.rglob("*")) == before
    assert len(list(temp.rglob("live_transmission_*_replay.png"))) == 1


class _BadLink:
    def send(self, msg):
        if msg["kind"] == "point":
            raise RuntimeError("pipe broke")


def test_a_failing_live_link_never_stops_the_sweep(tmp_path, capsys):
    exp = CavitySpecFF(
        path="TransmissionFF",
        outerFolder=str(tmp_path) + os.sep,
        cfg=_cfg(),
        soc=FakeSoc(),
        soccfg=FakeSocCfg("A"),
        live=_BadLink(),
    )
    data = exp.acquire()
    assert np.asarray(data["data"]["results"]).shape[-1] == 5  # every point measured
    assert capsys.readouterr().out.count("switched off") == 1


FIT_MIN = 7095.3989
POPT = [7095.3, 7095.3 / 0.4, 7095.3 / 0.4 / 0.8, 0.0, -35.0]


class _Trans:
    """CavitySpecFF stand-in with a clean hanger dip and a 'fit' at FIT_MIN."""

    made = []

    def __init__(self, path=None, cfg=None, soc=None, soccfg=None, outerFolder=None, live=None):
        self.cfg, self.live = cfg, live
        _Trans.made.append(self)

    def acquire(self):
        fpts = np.linspace(CENTER - 5, CENTER + 5, 201)
        y = hanger_model_db(fpts, *POPT)
        results = np.zeros((1, 1, 2, fpts.size))
        results[0, 0, 0] = 10 ** (y / 20)
        self.peakFreq_min, self.peakFreq_max = fpts[np.argmin(y)], fpts[np.argmax(y)]
        return {"config": self.cfg, "data": {"fpts": fpts, "results": results}}

    def display(self, data=None, **kw):
        data["data"]["hanger_fit_min_freq_mhz"] = np.asarray(FIT_MIN)
        data["data"]["hanger_fit_popt"] = np.asarray(POPT)

    def save_data(self, data=None):
        pass

    def save_config(self):
        pass


class _Ctx:
    working_config = Context.working_config

    def __init__(self):
        self.config = {"pulse_freq": CENTER, "reps": 10}
        self.cavity_min = True
        self.resonator_frequency_center = CENTER
        self.outerFolder = "unused/"
        self.soc = self.soccfg = None


@pytest.mark.parametrize("run", ["fit", "sweep"])
@pytest.mark.parametrize("live_plot", [None, True])
def test_runs_open_the_window_only_when_asked(monkeypatch, run, live_plot):
    link = _RecLink()
    monkeypatch.setattr(res_runs, "transmission_link", lambda: link)
    monkeypatch.setattr(res_runs, "CavitySpecFF", _Trans)
    _Trans.made = []
    ctx = _Ctx()
    params = {"reps": 20, "rounds": 1} | ({"live_plot": True} if live_plot else {})
    getattr(res_runs, f"run_transmission_{run}")(ctx, params)
    assert ctx.config["pulse_freq"] == FIT_MIN
    if live_plot:
        assert _Trans.made[0].live is link
        assert link.msgs[-1]["kind"] == "note" and "7095.3989" in link.msgs[-1]["text"]
    else:
        assert _Trans.made[0].live is None and not link.msgs


def test_recipes_pass_live_plot_only_when_set():
    groups = {"transmission": G.transmission()}
    for step in (R.transmission_fit, R.transmission_sweep):
        assert step().arguments(groups) == [G.transmission()]  # off: exactly the group
        assert step(live_plot=True).arguments(groups)[0] == G.transmission() | {"live_plot": True}
    assert "live_plot" not in R.charge_transmission_sweep().arguments({})[0]
    assert R.charge_transmission_sweep(live_plot=True).arguments({})[0]["live_plot"] is True


def test_link_without_a_window_drops_quietly():
    link = ltm.LiveTransmissionLink()
    link.send({"kind": "point"})
    assert link.dropped == 1 and not link.alive
