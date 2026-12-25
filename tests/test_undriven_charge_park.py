"""undriven_single_shot charge_park_every: tracking sweeps, parking at the best bias, restore."""

import numpy as np
import pytest

from qicklab.analysis.uss_readout import park_index
from qicklab.experiments.undriven_single_shot import best_charge_bias
from qicklab.runs import recipes as R
from qicklab.runs import single_shot


class _Yoko:
    def __init__(self, level=0.002):
        self.level = level

    def query(self, cmd):
        assert cmd == ":SOUR:LEV?"
        return str(self.level)


class _Ctx:
    outerFolder = soc = soccfg = None

    def __init__(self, yoko):
        self.yoko = yoko

    def working_config(self, overrides=None):
        return {"relax_delay": 300, "shots": 1000, **(overrides or {})}


def _fake_data(inst):
    d = {"read_indices": np.asarray([0])}
    if inst.cfg.get("charge_sweep"):
        d["sweep_voltages"] = np.asarray([0.0, 0.01, 0.02])
    return {"config": inst.cfg, "data": d}


class _FakeUSS:
    made = []  # cfg of every instance, sweeps included

    def __init__(self, cfg=None, **_):
        self.cfg = cfg
        _FakeUSS.made.append(cfg)
        self.fname = f"file{len(_FakeUSS.made)}.h5"

    acquire = staticmethod(_fake_data)


@pytest.fixture
def fake(monkeypatch):
    log = {"ramps": [], "sweeps": [], "parks": iter([0.01, 0.02, 0.0])}
    _FakeUSS.made = []
    monkeypatch.setattr(single_shot, "UndrivenSingleShot", _FakeUSS)
    monkeypatch.setattr(single_shot, "finish", lambda cls, inst, data, plotDisp: None)

    def ramp(yoko, v):
        log["ramps"].append(v)
        yoko.level = v

    def best(d):
        log["sweeps"].append(d)
        v = next(log["parks"])
        return {"index": 0, "voltage": v, "separation_sigma": 3.0, "weights": [0.5, 0.5]}

    monkeypatch.setattr(single_shot, "ramp_to", ramp)
    monkeypatch.setattr(single_shot, "best_charge_bias", best)
    return log


def test_sweeps_every_n_passes_parks_and_restores(fake):
    ctx = _Ctx(_Yoko(0.002))
    (us,) = R.undriven_single_shot(
        shots=1000, charge_park_every=2, charge_park_shots=50, charge_settle_s=0, repeat=5
    ).arguments({})
    runs = single_shot.run_undriven_single_shot(ctx, us)
    assert len(runs) == 5  # the tracking sweeps are not in the list
    assert len(fake["sweeps"]) == 3  # before passes 1, 3, 5
    assert [r["config"]["current_voltage"] for r in runs] == [0.01, 0.01, 0.02, 0.02, 0.0]
    assert all(not r["config"]["charge_sweep"] for r in runs)
    assert runs[0]["config"]["charge_park_sweep"] == "file1.h5"
    assert runs[2]["config"]["charge_park_sweep"] == "file4.h5"
    sweeps = [c for c in _FakeUSS.made if c["charge_sweep"]]
    assert [c["shots"] for c in sweeps] == [50, 50, 50]
    assert all(r["config"]["shots"] == 1000 for r in runs)  # charge_park_shots: sweeps only
    assert fake["ramps"][-1] == 0.002 and ctx.yoko.level == 0.002


def test_no_two_blobs_keeps_the_previous_park(fake, monkeypatch):
    answers = iter([{"index": 1, "voltage": 0.01, "separation_sigma": 3, "weights": [0.5, 0.5]}])
    monkeypatch.setattr(single_shot, "best_charge_bias", lambda d: next(answers, None))
    ctx = _Ctx(_Yoko(0.002))
    runs = single_shot.run_undriven_single_shot(
        ctx, {"charge_park_every": 1, "Repeat": 2, "charge_settle_s": 0}
    )
    assert [r["config"]["current_voltage"] for r in runs] == [0.01, 0.01]
    assert ctx.yoko.level == 0.002


def test_restores_the_start_bias_on_error(fake, monkeypatch):
    def boom(inst):
        if not inst.cfg.get("charge_sweep"):
            raise KeyboardInterrupt
        return _fake_data(inst)

    monkeypatch.setattr(_FakeUSS, "acquire", staticmethod(boom))
    ctx = _Ctx(_Yoko(0.002))
    with pytest.raises(KeyboardInterrupt):
        single_shot.run_undriven_single_shot(ctx, {"charge_park_every": 1, "charge_settle_s": 0})
    assert fake["ramps"] == [0.01, 0.002]


@pytest.mark.parametrize(
    ("params", "match"),
    [
        ({"charge_park_every": 1, "charge_sweep": True}, "charge_sweep=False"),
        ({"charge_park_every": -1}, "whole number"),
        ({"charge_park_every": 1.5}, "whole number"),
    ],
)
def test_bad_settings_raise_before_acquiring(fake, params, match):
    with pytest.raises(ValueError, match=match):
        single_shot.run_undriven_single_shot(_Ctx(_Yoko()), params)
    assert fake["ramps"] == [] and _FakeUSS.made == []


def test_needs_the_yoko(fake):
    with pytest.raises(ValueError, match="yoko"):
        single_shot.run_undriven_single_shot(_Ctx(None), {"charge_park_every": 1})


def test_off_by_default_touches_no_yoko(fake):
    (us,) = R.undriven_single_shot(repeat=2).arguments({})
    assert "charge_park_every" not in us
    runs = single_shot.run_undriven_single_shot(_Ctx(None), us)
    assert len(runs) == 2 and all("current_voltage" not in r["config"] for r in runs)


def _blobs(rng, n, sep, w1):
    z = rng.normal(size=(n, 2))
    z[: int(w1 * n), 0] += sep
    return z[:, 0], z[:, 1]


def test_best_charge_bias_picks_the_best_separated_balanced_bias():
    rng = np.random.default_rng(1)
    d = {"sweep_voltages": np.array([0.0, 0.005, 0.01]), "read_indices": np.array([3])}
    for k, (sep, w1) in enumerate([(0.0, 0.5), (8.0, 0.5), (8.0, 0.03)]):
        i, q = _blobs(rng, 20_000, sep, w1)
        perm = rng.permutation(i.size)
        d[f"V{k}_i_raw3"], d[f"V{k}_q_raw3"] = i[perm], q[perm]
        d[f"V{k}_shot_time_us3"] = np.arange(i.size) * 10.0
    best = best_charge_bias(d)
    assert best["index"] == 1 and best["voltage"] == 0.005
    assert best["separation_sigma"] > 6


def _sweep(*blobs, n=40_000):
    """Charge-sweep dict with one (separation, upper weight) per bias."""
    rng = np.random.default_rng(1)
    d = {"sweep_voltages": 0.005 * np.arange(len(blobs)), "read_indices": np.array([3])}
    for k, (sep, w1) in enumerate(blobs):
        i, q = _blobs(rng, n, sep, w1)
        perm = rng.permutation(n)
        d[f"V{k}_i_raw3"], d[f"V{k}_q_raw3"] = i[perm], q[perm]
        d[f"V{k}_shot_time_us3"] = np.arange(n) * 10.0
    return d


def test_a_thermal_e_cloud_does_not_win_over_the_parity_pair():
    # 6 % |e> at 5 sigma scores 5 x 4 (0.06) (0.94) = 1.13; the balanced 1.8 sigma pair scores 1.8
    assert best_charge_bias(_sweep((0.0, 0.5), (1.8, 0.5), (5.0, 0.06)))["index"] == 1


def test_a_glitch_shot_does_not_win_over_the_parity_pair():
    d = _sweep((1.8, 0.5), (0.0, 0.5))
    d["V1_i_raw3"][7] += 15 * np.std(d["V1_i_raw3"])
    assert best_charge_bias(d)["index"] == 0


def test_no_bias_with_two_blobs_keeps_the_park():
    assert best_charge_bias(_sweep((0.0, 0.5), (0.0, 0.5))) is None


def _telegraph(n, rate_up_hz, rate_down_hz, dt_us, rng):
    s = np.empty(n, np.int8)
    cur, pos = int(rng.random() < rate_up_hz / (rate_up_hz + rate_down_hz)), 0
    while pos < n:
        dwell = max(
            1, int(round(rng.exponential(1e6 / (rate_down_hz if cur else rate_up_hz) / dt_us)))
        )
        s[pos : pos + dwell] = cur
        pos, cur = pos + dwell, 1 - cur
    return s


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_the_e_cloud_at_the_parity_node_does_not_win(seed):
    """6 % thermal |e> (T1 180 us) 5 sigma out at every bias, parity splitting 2.8, 2.0 and 0 sigma:
    at the node the |e> cloud is the only second blob and scores highest. Its split is fast, the
    parity split slow."""
    rng, n, dt = np.random.default_rng(seed), 40_000, 25.0
    down = 1e6 / 180.0
    d = {"sweep_voltages": np.array([0.0, 0.001, 0.002]), "read_indices": np.array([3])}
    for k, split in enumerate((2.8, 2.0, 0.0)):
        e = _telegraph(n, down * 0.06 / 0.94, down, dt, rng)
        x = split * (_telegraph(n, 350.0, 350.0, dt, rng) - 0.5) + 5.0 * e
        d[f"V{k}_i_raw3"], d[f"V{k}_q_raw3"] = x + rng.normal(size=n), rng.normal(size=n)
        d[f"V{k}_shot_time_us3"] = np.arange(n) * dt
    assert best_charge_bias(d)["index"] != 2


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_a_long_lived_e_cloud_does_not_win_either(seed):
    """T1 500 us, 5 % |e> at 45 degrees to a parity pair of 2.2, 1.1 and 0 sigma: the slow fraction of
    the |e> cloud alone, exp(-500/500) = 0.37, passes PARITY_LIKE_MIN and its score is the highest."""
    rng, n, dt = np.random.default_rng(seed), 60_000, 25.0
    down = 1e6 / 500.0
    d = {"sweep_voltages": np.array([0.0, 0.001, 0.002]), "read_indices": np.array([3])}
    for k, split in enumerate((2.2, 1.1, 0.0)):
        e = 5.0 * np.sqrt(0.5) * _telegraph(n, down * 0.05 / 0.95, down, dt, rng)
        x = split * (_telegraph(n, 350.0, 350.0, dt, rng) - 0.5)
        d[f"V{k}_i_raw3"] = x + e + rng.normal(size=n)
        d[f"V{k}_q_raw3"] = e + rng.normal(size=n)
        d[f"V{k}_shot_time_us3"] = np.arange(n) * dt
    assert best_charge_bias(d)["index"] == 0


@pytest.mark.parametrize(
    ("t1_us", "p_e", "rate_hz", "angle_deg"),
    [
        (800.0, 0.04, 900.0, 40.0),  # the |e> cloud outlives the parity state
        (150.0, 0.10, 400.0, 0.0),  # a hot qubit: 10 % |e> along the parity axis
        (1000.0, 0.10, 150.0, 90.0),
    ],
)
@pytest.mark.parametrize("seed", [4, 5])
def test_the_park_follows_the_parity_splitting(seed, t1_us, p_e, rate_hz, angle_deg):
    """A full charge period, splitting up to 3 sigma, |e> 6 sigma out at every bias. The splitting at
    the park is at least 0.8 of the largest."""
    rng, n, dt = np.random.default_rng([seed, int(t1_us)]), 40_000, 60.0
    down, angle = 1e6 / t1_us, np.deg2rad(angle_deg)
    split = 3.0 * np.abs(np.cos(2 * np.pi * (np.arange(8) / 8 + 0.03 * seed)))
    d = {"sweep_voltages": 0.001 * np.arange(8), "read_indices": np.array([3])}
    for k in range(8):
        e = 6.0 * _telegraph(n, down * p_e / (1 - p_e), down, dt, rng)
        x = split[k] * (_telegraph(n, rate_hz, rate_hz, dt, rng) - 0.5)
        d[f"V{k}_i_raw3"] = x + e * np.cos(angle) + rng.normal(size=n)
        d[f"V{k}_q_raw3"] = e * np.sin(angle) + rng.normal(size=n)
        d[f"V{k}_shot_time_us3"] = np.arange(n) * dt
    assert split[best_charge_bias(d)["index"]] > 0.8 * split.max()


@pytest.mark.parametrize(
    ("scores", "slow", "best"),
    [
        ([0.4, 1.2], [0.6, 0.3], 0),  # the slow signal decides, not the score
        ([0.4, 1.2], [0.03, 0.02], 1),  # no slow signal at all: the score
        ([0.4, np.nan], [np.nan, 0.6], 0),  # a bias with one blob never wins
        ([0.4, 0.0], [0.2, 0.6], 0),
        ([0.0, 0.0], [np.nan, np.nan], 0),
    ],
)
def test_park_index(scores, slow, best):
    assert park_index(scores, slow) == best
