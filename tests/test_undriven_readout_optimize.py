"""Hardware-free tests: the undriven readout optimizer (undriven_readout_optimize).

The point score (qicklab.analysis.uss_readout) must recover a known blob separation, tell a parity
telegraph (ms dwell) from a qubit |g>/|e> split (T1 ~0.2 ms), and the optimizer, run on a fake
board whose separation is A(charge) x B(frequency, gain), must park at the best charge, find the
(frequency, gain) optimum, re-park when the offset charge jumps, and restore the yoko.
See docs/experiments/undriven_readout_optimize.md.

    python -m pytest tests/test_undriven_readout_optimize.py
"""

import os
import types

import h5py
import numpy as np
import pytest

import qicklab.experiments.undriven_readout_optimize as uro
import qicklab.hardware.yoko as yoko_mod
from qicklab.analysis import uss_readout
from qicklab.analysis.undriven import analyze_undriven_cloud, analyze_undriven_timeseries
from qicklab.analysis.uss_readout import (
    BACKACTION_W_MINOR_TOL,
    PARITY_LIKE_MIN,
    backaction_ok,
    interpolate_reference,
    interpolate_reference_separation,
    parity_rate,
    rate_change,
    score_uss_point,
    slow_fraction,
)
from qicklab.runs import recipes as R
from qicklab.runs import single_shot

DT_US = 35.0
SIGMA = 0.1


def _states(n, rate_up_hz, rate_down_hz, rng):
    """Two-state telegraph sampled every DT_US: exponential dwells, rate_up leaves state 0."""
    s = np.empty(n, np.int8)
    p1 = rate_up_hz / (rate_up_hz + rate_down_hz)
    cur, pos = int(rng.random() < p1), 0
    while pos < n:
        rate = rate_up_hz if cur == 0 else rate_down_hz
        dwell = max(1, int(round(rng.exponential(1e6 / rate / DT_US))))
        s[pos : pos + dwell] = cur
        pos, cur = pos + dwell, 1 - cur
    return s


def _record(n, sep_sigma, rate_up_hz=350.0, rate_down_hz=350.0, seed=0, noise=SIGMA):
    rng = np.random.default_rng(seed)
    s = _states(n, rate_up_hz, rate_down_hz, rng)
    i = 1.0 + (s - 0.5) * sep_sigma * SIGMA + rng.normal(0, noise, n)
    q = 0.5 + rng.normal(0, noise, n)
    return i, q, np.arange(n) * DT_US


# ---------------------------------------------------------------- the point score


def test_score_recovers_the_separation_and_its_parts():
    out = score_uss_point(*_record(200_000, 3.0))
    assert out["sep_sigma"] == pytest.approx(3.0, abs=0.25)
    assert 0 < out["sep_err"] < 0.2
    assert out["balance"] > 0.9 and out["w_minor"] > 0.4
    assert out["spacing_iq"] == pytest.approx(3.0 * SIGMA, rel=0.1)
    assert out["blob_sigma_iq"] == pytest.approx(SIGMA, rel=0.1)
    assert out["across_sigma_iq"] == pytest.approx(SIGMA, rel=0.05)
    assert out["center_i"] == pytest.approx(1.0, abs=0.05)
    assert not out["modulated"] and out["kept_fraction"] == 1.0


def test_noise_and_signal_show_up_in_different_parts():
    """Half the signal and twice the noise both halve the separation; the parts tell them apart."""
    signal = score_uss_point(*_record(200_000, 1.5, seed=1))  # spacing 0.15, width 0.1
    noise = score_uss_point(*_record(200_000, 3.0, seed=1, noise=2 * SIGMA))  # 0.6 / 0.2
    assert signal["sep_sigma"] == pytest.approx(noise["sep_sigma"], abs=0.3)
    assert signal["across_sigma_iq"] == pytest.approx(SIGMA, rel=0.05)
    assert noise["across_sigma_iq"] == pytest.approx(2 * SIGMA, rel=0.05)


def test_slow_fraction_tells_parity_from_qubit():
    parity = score_uss_point(*_record(200_000, 3.0, seed=2))
    # thermal |e>: T1 180 us, P(e) 0.23
    down = 1e6 / 180.0
    qubit = score_uss_point(*_record(200_000, 3.0, down * 0.23 / 0.77, down, seed=2))
    assert 0.55 < parity["slow_fraction"] < 0.9  # exp(-700/s * 455 us) = 0.73
    assert qubit["slow_fraction"] < 0.2 < PARITY_LIKE_MIN
    assert np.isnan(
        slow_fraction(np.random.default_rng(0).normal(size=50_000), np.ones(50_000, bool), DT_US)
    )


def test_sep_err_needs_blocks_that_resolve_two_blobs():
    """200 shots resolve a 3 sigma pair, blocks of 50 do not: the error is unknown, not 0."""
    out = score_uss_point(*_record(200, 3.0, 3000.0, 3000.0, seed=3))
    assert out["sep_sigma"] == pytest.approx(3.0, abs=0.3)
    assert np.isnan(out["sep_err"])


def test_score_never_raises():
    out = score_uss_point(np.zeros(10), np.zeros(10), np.arange(10.0))
    assert np.isnan(out["sep_sigma"]) and np.isnan(out["slow_fraction"])


def test_reference_is_interpolated_within_its_own_park():
    t = np.array([1.0, 2.0, 5.0, 6.0])
    seg = np.array([0, 0, 1, 1])
    ref = interpolate_reference(t, seg, [0.0, 3.0, 4.0, 7.0], [3.0, 2.0, 1.0, 1.0], [0, 0, 1, 1])
    assert ref == pytest.approx([3.0 - 1 / 3, 3.0 - 2 / 3, 1.0, 1.0])
    assert np.isnan(interpolate_reference([1.0], [2], [0.0], [3.0], [0])[0])


# ---------------------------------------------------------------- the switching rate of a record


def test_parity_rate_does_not_count_e_excursions():
    """350 Hz parity, 5 % thermal |e> (T1 180 us) that swaps the blobs: every excursion looks like
    two fast switches to a two-state HMM; parity_rate must still read the parity rate."""
    n, rng = 200_000, np.random.default_rng(5)
    s = _states(n, 350.0, 350.0, rng)
    e = _states(n, 1e6 / 180 * 0.05 / 0.95, 1e6 / 180, rng)
    i = 3.0 * SIGMA * np.where(e == 1, 1 - s, s) + rng.normal(0, SIGMA, n)
    out = parity_rate(i, rng.normal(0, SIGMA, n), DT_US)
    assert out["rate_hz"] == pytest.approx(350.0, rel=0.15)
    assert 0 < out["rate_err_hz"] < 50
    assert out["rate_lo_hz"] <= out["rate_hz"] <= out["rate_hi_hz"]
    cloud = analyze_undriven_cloud(i, np.zeros(n))
    two_state = analyze_undriven_timeseries(cloud, DT_US, hmm_max_samples=50_000)
    assert two_state["hmm_gamma_mean_hz"] > 1.5 * out["rate_hz"]


def test_parity_rate_is_nan_without_two_blobs():
    rng = np.random.default_rng(0)
    for n in (50_000, 100, 0):  # one blob; too short; empty
        out = parity_rate(rng.normal(size=n), rng.normal(size=n), DT_US)
        assert all(np.isnan(v) for v in out.values())
    i, q, _ = _record(4_000, 4.0)  # two blobs, but blocks too short to fit
    assert np.isnan(parity_rate(i, q, DT_US)["rate_hz"])


@pytest.mark.parametrize(("shots", "fitted"), [(20_000, 5_000), (50_000, 5_000), (200_000, 20_000)])
def test_parity_rate_uses_more_of_a_longer_record(monkeypatch, shots, fitted):
    """The report advises a larger confirm_shots when the rates are not known well enough."""
    used = []

    def fit(z, *args, **kwargs):
        used.append(z.size)
        return {"g01_hz": 350.0, "g10_hz": 350.0}

    monkeypatch.setattr(uss_readout, "RATE_BLOCK_SHOTS", 5_000)
    monkeypatch.setattr(uss_readout, "fit_parity_blob_hmm", fit)
    i, q, _ = _record(shots, 4.0)
    parity_rate(i, q, DT_US)
    assert used == [fitted] * 4


def _rate(hz, err=10.0):
    return {"rate_hz": hz, "rate_err_hz": err}


@pytest.mark.parametrize(
    ("new", "ref", "verdict"),
    [
        ((350.0, 370.0), _rate(355.0), "same"),
        ((400.0, 420.0), _rate(350.0), "same"),  # x1.17
        ((700.0, 700.0), _rate(350.0), "changed"),  # passes backaction_ok
        ((240.0, 250.0), _rate(350.0), "changed"),  # slower counts too
        ((350.0, 350.0), _rate(350.0, err=80.0), "unknown"),  # not known to 15 %
        ((100.0, 600.0), _rate(350.0), "unknown"),  # the two records disagree
        ((350.0, np.nan), _rate(350.0), "unknown"),
        ((3200.0, 2640.0), _rate(2610.0), "unknown"),  # both see only the |e> cloud (Qcage Q2)
        ((300.0, 310.0), _rate(3010.0), "unknown"),  # the reference does
        ((1500.0, 1500.0), _rate(350.0), "changed"),
        ((350.0, 350.0), _rate(np.nan, np.nan), "unknown"),
    ],
)
def test_rate_change_verdicts(new, ref, verdict):
    ratio, _, got = rate_change([_rate(v) for v in new], ref)
    assert got == verdict
    if verdict != "unknown":
        assert ratio == pytest.approx(np.mean(new) / ref["rate_hz"])


# ---------------------------------------------------------------- the optimizer on a fake board

F_REF, G_REF = 6842.1, 1500
F_OPT, G_OPT, V_OPT, PERIOD_V = F_REF + 0.2, 2000, 0.003, 0.008


def test_points_next_to_a_one_blob_reference_get_no_ratio():
    # references at 0, 10, 20, 30; the one at 20 showed one blob (the charge jumped)
    ref_t, ref = np.array([0.0, 10.0, 20.0, 30.0]), np.array([3.0, 3.2, 0.0, 3.1])
    t = np.array([5.0, 10.0, 19.0, 21.0, 30.0])
    slow = np.array([0.6, 0.6, np.nan, 0.6])
    segs = np.zeros(5, int), np.zeros(4, int)
    got = interpolate_reference_separation(t, segs[0], ref_t, ref, segs[1], slow)
    np.testing.assert_allclose(got, [3.1, 3.2, np.nan, np.nan, 3.1])
    # the same jump with a thermal |e> cloud further out: the separation rises, the split is fast
    ref[2], slow[2] = 4.0, 0.07
    got = interpolate_reference_separation(t, segs[0], ref_t, ref, segs[1], slow)
    np.testing.assert_allclose(got, [3.1, 3.2, np.nan, np.nan, 3.1])
    # never parity-like (switching above ~1 kHz): the slow fraction says nothing
    got = interpolate_reference_separation(t, segs[0], ref_t, ref, segs[1], slow * 0.2)
    assert np.isfinite(got).all()


class _Board:
    """sep = 4 A(V) B(f, g): A = |cos(pi (V - v0) / PERIOD_V)|, B peaks (1) at F_OPT, G_OPT."""

    v0 = V_OPT
    jump_after = None  # acquisitions after which the offset charge jumps by a quarter period
    n = 0
    yoko = None
    perturb_from_gain = None  # readout back-action: from this gain on, P(minority) 0.26, not 0.5
    double_from_gain = None  # readout back-action: from this gain on, both rates 700, not 350 Hz
    p_e = 0.0  # thermal |e> population (T1 180 us), 7 B(f, g) sigma across the parity axis


class _Yoko:
    def __init__(self, level=0.0005):
        self.level = level

    def query(self, cmd):
        return repr(self.level)

    def write(self, cmd):
        self.level = float(cmd.split()[1])


def _sep(f, g, v):
    a = abs(np.cos(np.pi * (v - _Board.v0) / PERIOD_V))
    x = g / G_OPT
    b = 2 * x / (1 + x**2) * np.exp(-(((f - F_OPT) / 0.3) ** 2))
    return 4 * a * b


class _Prog:
    def __init__(self, soccfg, cfg):
        self.cfg = cfg

    def acquire(self, soc, load_pulses=True):
        _Board.n += 1
        if _Board.jump_after is not None and _Board.n == _Board.jump_after:
            _Board.v0 += PERIOD_V / 2  # a node moves onto the park
        sep = _sep(self.cfg["pulse_freq"], self.cfg["pulse_gain"], _Board.yoko.level)
        rates = (350.0, 350.0)
        if (
            _Board.perturb_from_gain is not None
            and self.cfg["pulse_gain"] >= _Board.perturb_from_gain
        ):
            rates = (350.0, 1000.0)  # the readout drives the odd state out: occupation 0.26
        if (
            _Board.double_from_gain is not None
            and self.cfg["pulse_gain"] >= _Board.double_from_gain
        ):
            rates = (700.0, 700.0)
        i, q, _ = _record(int(self.cfg["shots"]), sep, *rates, seed=_Board.n)
        if _Board.p_e:
            down = 1e6 / 180.0
            up = down * _Board.p_e / (1 - _Board.p_e)
            b = _sep(self.cfg["pulse_freq"], self.cfg["pulse_gain"], _Board.v0) / 4
            q = q + 7 * b * SIGMA * _states(q.size, up, down, np.random.default_rng([_Board.n, 1]))
        return [[i]], [[q]]

    def scheduled_rep_period_us(self):
        return DT_US


@pytest.fixture
def board(monkeypatch):
    _Board.v0, _Board.jump_after, _Board.n, _Board.yoko = V_OPT, None, 0, _Yoko()
    _Board.perturb_from_gain, _Board.double_from_gain, _Board.p_e = None, None, 0.0
    monkeypatch.setattr(uro, "UndrivenReadoutOptimizeProgram", _Prog)
    monkeypatch.setattr(yoko_mod.time, "sleep", lambda s: None)
    return _Board


def _ctx(tmp_path, yoko):
    base = {"pulse_freq": F_REF, "pulse_gain": G_REF, "relax_delay": 20.0, "readout_length": 15}
    return types.SimpleNamespace(
        outerFolder=str(tmp_path) + "/",
        soc=types.SimpleNamespace(stop_tproc=lambda: None),
        soccfg=None,
        yoko=yoko,
        working_config=lambda o=None: base | (o or {}),
    )


def _params(**kw):
    (p,) = R.undriven_readout_optimize(
        **{
            "freq_span": 1.2,
            "freq_pts": 7,
            "gain_start": 1000,
            "gain_stop": 3000,
            "gain_pts": 5,
            "shots": 20_000,
            "voltage_start": 0.0,
            "voltage_end": 0.008,
            "voltage_step": 0.001,
            "charge_settle_s": 0,
            "ref_every": 5,
            "confirm_shots": 40_000,
            "plot_disp": False,
            **kw,
        }
    ).arguments({})
    return p


def test_finds_the_optimum_parks_at_the_best_charge_and_restores(board, tmp_path, capsys):
    ctx = _ctx(tmp_path, board.yoko)
    data = single_shot.run_undriven_readout_optimize(ctx, _params())
    d = data["data"]
    assert d["best_freq"] == pytest.approx(F_OPT, abs=0.21)  # grid step 0.2 MHz
    assert d["best_gain"] in (1500, 2000, 2500)  # B within 4 % of its peak there
    assert d["chg0_best_v"] == pytest.approx(V_OPT, abs=0.001)
    assert d["n_charge_scans"] == 2 and d["chg1_label"] == "confirm"
    assert d["confirm_gain_factor"] > 1.4  # 4.0 / 2.46 at the best charge
    assert board.yoko.level == 0.0005  # restored
    assert data["config"]["pulse_freq"] == F_REF and data["config"]["pulse_gain"] == G_REF
    # relative map: the reference interpolates to ~1 at the reference point itself
    assert np.nanmedian(d["ref_interp_mat"]) == pytest.approx(_sep(F_REF, G_REF, V_OPT), rel=0.15)
    assert d["confirm_rate_verdict"] == "same"
    assert d["confirm_new_rate_hz"].shape == (2,) and d["confirm_rate_ratio_max"] == 1.3
    out = capsys.readouterr().out
    assert "confirm switching rate" in out and "passes (within x1.3" in out
    assert "device file: readout=Readout(freq=" in out
    folder = tmp_path / "UndrivenReadoutOptimize"
    files = os.listdir(folder / os.listdir(folder)[0])
    h5 = next(f for f in files if f.endswith(".h5"))
    assert any(f.endswith(".png") for f in files) and any(f.endswith(".json") for f in files)
    with h5py.File(folder / os.listdir(folder)[0] / h5, "r") as f:
        assert f["shots_g0_f0_i"].dtype == np.float32 and f["shots_g0_f0_i"].size == 20_000
        assert f["sep_sigma_mat"].shape == (5, 7) and "provenance" in f.attrs
        assert f["confirm_rate_verdict"][()] == b"same"


def test_reparks_when_the_offset_charge_jumps(board, tmp_path, capsys):
    board.jump_after = 8 + 1 + 12  # start scan, first reference, then 12 map points
    data = single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params())
    d = data["data"]
    assert d["n_charge_scans"] == 3 and d["chg1_label"].startswith("re-park")
    assert d["chg1_best_v"] == pytest.approx(V_OPT + PERIOD_V / 2, abs=0.001)
    assert set(np.unique(d["ref_segment"])) == {0.0, 1.0}
    # the relative map survives the jump
    assert d["best_freq"] == pytest.approx(F_OPT, abs=0.21)


def test_reparks_when_only_the_e_cloud_is_left(board, tmp_path, capsys):
    """5 % thermal |e> further out than the parity pair: after the jump the reference sits at a parity
    node and its separation does not fall, but its split is the fast |g>/|e> one."""
    board.p_e, board.jump_after = 0.05, 8 + 1 + 12
    d = single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params())["data"]
    assert d["chg0_best_v"] == pytest.approx(V_OPT, abs=0.001)
    assert d["n_charge_scans"] == 3 and d["chg1_label"].startswith("re-park")
    assert d["chg1_best_v"] == pytest.approx(V_OPT + PERIOD_V / 2, abs=0.001)
    assert "parity split lost" in capsys.readouterr().out


def test_backaction_screen_compares_with_the_reference():
    ok = backaction_ok(
        [0.48, 0.30, 0.45, np.nan, 0.48],
        [0.70, 0.70, 0.40, 0.70, 0.70],
        0.50,
        [0.72] * 4 + [np.nan],
    )
    # same; occupation moved 0.20; slow fraction 0.56 of the reference's; NaN point; NaN reference
    assert ok.tolist() == [True, False, False, False, False]
    # a fit to one unresolved blob (~1.5 sigma, weight ~0.5) cannot show its occupation
    assert backaction_ok([0.49, 0.49], [0.7, 0.7], 0.5, 0.72, sep_sigma=[1.55, 3.0]).tolist() == [
        False,
        True,
    ]


def test_recommendation_skips_readouts_that_change_the_parity_statistics(board, tmp_path, capsys):
    """Gains >= 2000 change the occupation (0.26 vs 0.5 at the reference): the contrast optimum
    sits there, the recommendation must not, and the figure marks those points."""
    board.perturb_from_gain = 2000
    data = single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params())
    d = data["data"]
    assert d["contrast_best_gain"] in (2000, 2500)
    assert d["best_gain"] < 2000 and d["best_freq"] == pytest.approx(F_OPT, abs=0.21)
    high = (np.asarray(d["gains"]) >= 2000)[:, None] & np.ones_like(d["backaction_ok_mat"])
    assert not d["backaction_ok_mat"][high].any()  # perturbed, or unresolved (cannot show it)
    resolved_low = ~high & (d["sep_sigma_mat"] >= 2.5)
    assert d["backaction_ok_mat"][resolved_low].all()
    assert abs(d["confirm_new_w_minor"] - d["confirm_ref_w_minor"]).max() < BACKACTION_W_MINOR_TOL
    out = capsys.readouterr().out
    assert "left out by the back-action screen" in out and "contrast optimum" in out
    assert "passes the screen" in out


def test_confirmation_withholds_a_readout_that_doubles_the_rate(board, tmp_path, capsys):
    """Gains >= 1500 above the reference switch at 700 Hz each way instead of 350: same occupation,
    and a slow fraction the map's screen passes. The confirmation compares the rates."""
    board.double_from_gain = G_REF + 1
    data = single_shot.run_undriven_readout_optimize(
        _ctx(tmp_path, board.yoko), _params(confirm_shots=150_000)
    )
    d = data["data"]
    assert d["best_gain"] > G_REF and d["backaction_ok_mat"][d["gains"] == d["best_gain"]].any()
    assert d["confirm_rate_ratio"] == pytest.approx(2.0, rel=0.2)
    assert d["confirm_rate_verdict"] == "changed"
    out = capsys.readouterr().out
    assert "passes the screen" in out and "this readout changes the rate" in out
    assert "REJECTED for rate measurements" in out and "device file:" not in out


def test_no_qualified_point_means_no_recommendation(board, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(uro, "backaction_ok", lambda *a, **k: np.zeros(np.shape(a[0]), bool))
    data = single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params())
    d = data["data"]
    assert np.isnan(d["best_freq"]) and not d["confirm_done"]
    assert d["contrast_best_freq"] == pytest.approx(F_OPT, abs=0.21)  # still reported
    out = capsys.readouterr().out
    assert "no recommendation" in out and "device file:" not in out


def _report_payload(w_new, w_ref=0.50, slow_new=0.70, slow_ref=0.70, rate="same", ratio=1.05):
    """A finished map with one sweep-qualified candidate (resolved blobs, parity-like, passes the
    sweep's back-action screen) and an A/B/A confirmation with the given statistics."""
    return {
        "ref_sep_sigma": np.array([4.0, 4.0]),
        "n_charge_scans": 2,
        "sep_sigma_mat": np.full((1, 1), 4.5),
        "parity_like_mat": np.ones((1, 1), bool),
        "backaction_ok_mat": np.ones((1, 1), bool),
        "contrast_best_freq": F_OPT,
        "contrast_best_gain": G_OPT,
        "best_freq": F_OPT,
        "best_gain": G_OPT,
        "objective": "separation relative to the reference",
        "best_objective": 1.8,
        "best_objective_err": 0.1,
        "best_sep_sigma": 4.5,
        "tied_mask": np.ones((1, 1), bool),
        "confirm_done": True,
        "confirm_new_sep_sigma": np.array([4.4, 4.5]),
        "confirm_ref_sep_sigma": 2.5,
        "confirm_ref_voltage": 0.003,
        "confirm_gain_factor": 1.8,
        "confirm_new_spacing_iq": np.array([0.4, 0.4]),
        "confirm_ref_spacing_iq": 0.3,
        "confirm_new_blob_sigma_iq": np.array([0.1, 0.1]),
        "confirm_ref_blob_sigma_iq": 0.1,
        "confirm_new_w_minor": np.array([w_new, w_new]),
        "confirm_ref_w_minor": w_ref,
        "confirm_new_slow_fraction": np.array([slow_new, slow_new]),
        "confirm_ref_slow_fraction": slow_ref,
        "confirm_new_rate_hz": np.array([ratio * 350.0, ratio * 350.0]),
        "confirm_new_rate_err_hz": np.array([10.0, 10.0]),
        "confirm_ref_rate_hz": 350.0,
        "confirm_ref_rate_err_hz": 10.0,
        "confirm_rate_ratio": ratio,
        "confirm_rate_ratio_err": 0.04,
        "confirm_rate_verdict": rate,
    }


def _run_report(payload):
    exp = object.__new__(uro.UndrivenReadoutOptimize)  # _report needs only the plan and the edges
    exp.plan = {"ref_freq": F_REF, "ref_gain": G_REF}
    exp._edges = []
    exp._report(payload)


def test_report_withholds_the_setting_when_the_confirmation_fails(capsys):
    """A candidate that passes the sweep but whose A/B/A confirmation moves the minority weight
    (0.20 vs 0.50) is rejected for rate measurements: no copy-ready device-file line. The
    measured sweep optimum stays in the payload for analysis."""
    d = _report_payload(w_new=0.20)
    _run_report(d)
    out = capsys.readouterr().out
    assert "device file:" not in out and "Readout(" not in out
    assert "FAILS the screen" in out and "do not use this readout for rate measurements" in out
    assert "REJECTED" in out and "measured sweep optimum" in out
    assert d["best_freq"] == F_OPT and d["best_gain"] == G_OPT  # kept for analysis


def test_report_withholds_the_setting_when_the_confirmation_shows_no_gain(capsys):
    """The recommendation is the maximum of a noisy map. When the back-to-back confirmation
    separates no better than the reference, no copy-ready device-file line is printed."""
    d = _report_payload(w_new=0.48)
    d |= {"confirm_new_sep_sigma": np.array([2.00, 2.02]), "confirm_ref_sep_sigma": 2.55}
    d["confirm_gain_factor"] = float(np.mean([2.00, 2.02]) / 2.55)
    _run_report(d)
    out = capsys.readouterr().out
    assert "passes the screen" in out and "NOT CONFIRMED" in out and "x0.79" in out
    assert "device file:" not in out and "Readout(" not in out
    assert d["best_freq"] == F_OPT and d["best_gain"] == G_OPT  # kept for analysis


@pytest.mark.parametrize(
    ("rate", "ratio", "text"),
    [("changed", 2.0, "changes the rate"), ("unknown", np.nan, "cannot be compared")],
)
def test_report_withholds_the_setting_when_the_rate_is_not_the_same(capsys, rate, ratio, text):
    d = _report_payload(w_new=0.48, rate=rate, ratio=ratio)
    _run_report(d)
    out = capsys.readouterr().out
    assert "passes the screen" in out and text in out and "REJECTED" in out
    assert "device file:" not in out and "Readout(" not in out
    assert d["best_freq"] == F_OPT and d["best_gain"] == G_OPT  # kept for analysis


def test_report_prints_the_setting_when_the_confirmation_passes(capsys):
    _run_report(_report_payload(w_new=0.48))
    out = capsys.readouterr().out
    assert "passes the screen" in out and "REJECTED" not in out
    assert f"device file: readout=Readout(freq={F_OPT:.4f}, gain={G_OPT})" in out


def test_without_charge_scan_the_yoko_is_not_needed(board, tmp_path):
    board.v0 = board.yoko.level = 0.0  # session bias already at the best charge
    data = single_shot.run_undriven_readout_optimize(
        _ctx(tmp_path, None), _params(charge_scan=False, confirm_shots=0)
    )
    d = data["data"]
    assert d["n_charge_scans"] == 0 and not d["confirm_done"]
    assert d["best_freq"] == pytest.approx(F_OPT, abs=0.21)


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"freq_pts": 0}, "freq_pts"),
        ({"gain_stop": 40000}, "0..32767"),
        ({"gain_start": 1000, "gain_stop": 1001, "gain_pts": 5}, "repeat"),
        ({"voltage_step": 0}, "non-zero"),
        ({"voltage_step": -0.001}, "empty charge grid"),
        ({"repark_below": 1.2}, "repark_below"),
        ({"ref_every": 0}, "ref_every"),
    ],
)
def test_bad_settings_raise_before_acquiring(board, tmp_path, kw, match):
    with pytest.raises(ValueError, match=match):
        single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params(**kw))
    assert board.n == 0 and board.yoko.level == 0.0005


def test_charge_scan_needs_the_yoko(board, tmp_path):
    with pytest.raises(ValueError, match="yoko"):
        single_shot.run_undriven_readout_optimize(_ctx(tmp_path, None), _params())


def test_abort_saves_the_points_and_restores_the_bias(board, tmp_path, monkeypatch):
    real = _Prog.acquire

    def boom(self, soc, load_pulses=True):
        if _Board.n == 14:
            raise KeyboardInterrupt
        return real(self, soc, load_pulses)

    monkeypatch.setattr(_Prog, "acquire", boom)
    with pytest.raises(KeyboardInterrupt):
        single_shot.run_undriven_readout_optimize(_ctx(tmp_path, board.yoko), _params())
    assert board.yoko.level == 0.0005
    folder = tmp_path / "UndrivenReadoutOptimize"
    day = folder / os.listdir(folder)[0]
    h5 = next(f for f in os.listdir(day) if f.endswith(".h5"))
    with h5py.File(day / h5, "r") as f:
        assert f["n_points_done"][()] == 14 - 8 - 1  # minus the start scan and first reference
        assert "aborted" in f.attrs["config"]


@pytest.mark.parametrize(
    ("rows", "best"),
    [
        ([(1.8, 0.5, 0.7), (5.0, 0.2, 0.5), (0.0, 0.0, 0.5)], 0),  # not the thermal |e> cloud
        ([(1.7, 0.5, 0.01), (3.0, 0.4, 0.01), (0.0, 0.0, 0.0)], 1),  # nothing slow: the best score
        ([(0.0, 0.0, 0.5), (0.0, 0.0, 0.5), (0.0, 0.0, 0.5)], -1),  # one blob everywhere: stays
    ],
)
def test_charge_scan_parks_at_the_largest_slow_signal(rows, best):
    exp = object.__new__(uro.UndrivenReadoutOptimize)
    exp.plan = {"voltages": np.array([0.0, 0.001, 0.002]), "settle_s": 0, "charge_shots": 100}
    exp.yoko, exp._scans, exp._v_park, exp._v_home = _Yoko(0.0), [], 0.0015, 0.0
    points = iter(rows)

    def point(freq, gain, shots, tag):
        sep, w, slow = next(points)
        balance = 4 * w * (1 - w)
        row = dict.fromkeys(uro.POINT_SCALARS, np.nan) | dict.fromkeys(uro._SCAN_KEYS, np.nan)
        row |= {"sep_sigma": sep, "w_minor": w, "balance": balance, "score": sep * balance}
        return row | {"slow_signal": slow}

    exp._acquire_point = point
    scan = exp._charge_scan(6842.0, 1500, "start")
    assert scan["best_index"] == best
    parked = 0.0015 if best < 0 else [0.0, 0.001, 0.002][best]
    assert exp._v_park == scan["best_v"] == pytest.approx(parked)
    assert exp.yoko.level == pytest.approx(parked)
