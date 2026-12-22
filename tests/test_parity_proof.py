"""Hardware-free tests of the parity proof (UndrivenSingleShot pi_reference).

The analysis (qicklab.analysis.parity_proof) runs on records simulated with the same
four-state model it fits; the program is compiled against the synthetic boards; the
experiment runs end to end on a stand-in program (single bias and a charge sweep).
docs/experiments/undriven_single_shot.md#parity-proof

    python -m pytest tests/test_parity_proof.py
"""

import os
import types

import h5py
import numpy as np
import pytest

import qicklab.core.acquisition as acquisition
import qicklab.experiments.undriven_single_shot as us_mod
import qicklab.hardware.yoko as yoko_mod
from qicklab.analysis.parity_proof import (
    analyze_parity_reference,
    fit_parity_period,
    parity_pair_correlation,
    parity_split_model,
    simulate_interleaved_record,
)
from tests.regression import capture

REP_US, OFFSET_US = 50.0, 25.0
# |g> pair 3.3 sigma apart, |e> pair 6.7 sigma apart, |g>-|e> ~18 sigma (sigma 0.3)
MEANS = np.array([[0.0, 0.0], [1.0, 0.0], [4.0, 3.0], [6.0, 3.0]])


def _analyze(iq_u, iq_pi, **kw):
    return analyze_parity_reference(
        iq_u[:, 0], iq_u[:, 1], iq_pi[:, 0], iq_pi[:, 1], REP_US, OFFSET_US, **kw
    )


@pytest.mark.parametrize("seed", [1, 2])
def test_parity_record_passes_the_pair_test_and_the_hmm_recovers_the_rates(seed):
    """300 Hz parity, T1 200 us with 20 % thermal |e>, imperfect pi: E0 must pair with G0
    (in both streams, whichever |e> blob EM called E0) and the HMM must separate the rates."""
    iq_u, iq_pi, _, _ = simulate_interleaved_record(
        5000, REP_US, OFFSET_US, 300, 300, 1000, 4000, eta=(0.95, 0.9), means=MEANS, seed=seed
    )
    out = _analyze(iq_u, iq_pi, hmm_max_pairs=5000)
    assert out["pair_ok"] == 1
    assert out["pair_phi"] > 0.8 and out["pair_z"] > 5
    # relax_delay < T1 leaves both streams ~50 % |e>; the free evolution still finds |g>
    assert np.allclose(out["means"][:2, 1], 0.0, atol=0.1)
    assert 0.1 < out["p_e_free_evolution"] < 0.3
    np.testing.assert_allclose(out["sep_g_sigma"], 1.0 / 0.3, rtol=0.1)
    np.testing.assert_allclose(out["sep_e_sigma"], 2.0 / 0.3, rtol=0.1)
    # E_p sits 4..6 to the right of G_p: the pairing put the nearer |e> blob on G0's parity
    g_side = np.sign(out["means"][1, 0] - out["means"][0, 0])
    assert np.sign(out["means"][3, 0] - out["means"][2, 0]) == g_side
    assert out["hmm_ok"] == 1
    assert 200 < out["hmm_gamma01_hz"] < 420 and 200 < out["hmm_gamma10_hz"] < 420
    assert 150 < out["hmm_t1_us"] < 260
    assert 0.12 < out["hmm_p_e_thermal"] < 0.3
    assert np.all((out["hmm_eta"] > 0.8) & (out["hmm_eta"] < 1.0))


def test_no_parity_fails_the_pair_test_and_skips_the_hmm():
    """Both parities give the same blob: no splitting, phi ~ 0, no HMM."""
    m = np.array([[0.0, 0.0], [0.0, 0.0], [4.0, 3.0], [4.0, 3.0]])
    iq_u, iq_pi, _, _ = simulate_interleaved_record(
        4000, 400.0, 200.0, 300, 300, 1000, 4000, eta=(0.95, 0.95), means=m, seed=4
    )
    out = analyze_parity_reference(
        iq_u[:, 0], iq_u[:, 1], iq_pi[:, 0], iq_pi[:, 1], 400.0, 200.0, hmm_max_pairs=4000
    )
    assert out["pair_ok"] == 0
    assert out["hmm_n_pairs"] == 0 and np.isnan(out["hmm_gamma01_hz"])
    assert any("HMM skipped" in w for w in out["warnings"])


def test_thermal_minority_blob_is_flagged():
    """An undriven 'second blob' sitting on the pi |e> blob is thermal |e>, not parity."""
    iq_u, iq_pi, _, _ = simulate_interleaved_record(
        3000, 400.0, 200.0, 300, 300, 1000, 4000, eta=(0.95, 0.95), means=MEANS, seed=5
    )
    cloud = {
        "n_blobs": 2,
        "blob_centers_iq": np.array([[0.5, 0.0], [5.0, 3.0]]),
        "blob_weights": np.array([0.8, 0.2]),
    }
    out = _analyze(iq_u, iq_pi, undriven_cloud=cloud, hmm_max_pairs=0)
    assert out["minority_to_e_sigma"] < out["minority_to_g_sigma"]
    assert any("thermal |e>" in w for w in out["warnings"])


def test_failed_pi_pulse_is_reported():
    iq_u, iq_pi, _, _ = simulate_interleaved_record(
        2000, REP_US, OFFSET_US, 300, 300, 10, 4000, eta=(0.0, 0.0), means=MEANS, seed=6
    )
    out = _analyze(iq_u, iq_pi, hmm_max_pairs=2000)
    assert out["pair_ok"] == 0 and out["hmm_n_pairs"] == 0
    assert any("did not reach |e>" in w for w in out["warnings"])


def test_pi_read_without_effect_is_not_a_reference():
    """Two i.i.d. blobs in both streams (the pi pulse does nothing): the blobs could pass for
    g / e by position, but nothing flips, so no pair test and no HMM."""
    rng = np.random.default_rng(8)

    def blobs(n):
        hi = rng.random(n) < 0.4
        return np.where(hi[:, None], [5.0, 2.5], [-5.0, -2.5]) + rng.normal(0, 1.0, (n, 2))

    out = _analyze(blobs(3000), blobs(3000), hmm_max_pairs=3000)
    assert abs(out["pi_contrast"]) < 0.1
    assert out["pair_ok"] == 0 and out["hmm_n_pairs"] == 0
    assert any("did not reach |e>" in w for w in out["warnings"])


def test_pair_correlation_counts_only_flipped_reps():
    su = np.array([0, 0, 1, 1, 2, 0])
    sp = np.array([2, 2, 3, 3, 0, 0])  # last rep: pi failed (g -> g), not counted
    out = parity_pair_correlation(su, sp)
    assert out["n_pairs"] == 5
    assert out["table"].tolist() == [[3, 0], [0, 2]]
    assert out["phi"] == pytest.approx(1.0) and not out["swapped"]


def test_period_fit_recovers_the_2e_period_and_its_nodes():
    v = np.arange(0.0, 0.03, 0.001)
    rng = np.random.default_rng(0)
    g = parity_split_model(v, 0.012, 0.002, 3.0, 0.4) + rng.normal(0, 0.15, v.size)
    e = parity_split_model(v, 0.012, 0.002, 7.0, 0.4) + rng.normal(0, 0.15, v.size)
    fit = fit_parity_period(v, {"g": g, "e": e}, period_hint=0.012)
    assert fit["periodic"] and fit["period_consistent"]
    assert fit["period_v"] == pytest.approx(0.012, rel=0.01)
    # nodes of |cos(2 pi (v - v0) / P)| at v0 + P/4 + n P/2
    np.testing.assert_allclose(fit["nodes_v"], 0.005 + 0.006 * np.arange(5), atol=2e-4)
    assert fit["warnings"] == []
    free = fit_parity_period(v, {"g": g, "e": e})
    assert free["period_v"] == pytest.approx(0.012, rel=0.01)


def test_period_fit_rejects_a_flat_splitting_and_flags_undersampling():
    v = np.arange(0.0, 0.03, 0.005)
    flat = 2.0 + np.random.default_rng(1).normal(0, 0.15, v.size)
    fit = fit_parity_period(v, {"g": flat}, period_hint=0.015)
    assert not fit["periodic"]
    assert any("undersampled" in w for w in fit["warnings"])


@pytest.mark.parametrize("case", ["step", "line"])
def test_period_fit_rejects_a_step_and_a_line(case):
    """A readout jump or drift during the sweep moves both splittings, but does not repeat."""
    rng = np.random.default_rng(3)
    v = np.arange(0.0, 0.024, 0.001)
    shape = 1 - 0.3 * (v > 0.0095) if case == "step" else 1 - 0.3 * v / v[-1]
    curves = {k: a * shape + rng.normal(0, 0.05, v.size) for k, a in (("g", 2.5), ("e", 4.0))}
    fit = fit_parity_period(v, curves, period_hint=0.012)
    assert fit["delta_bic"] > 10  # the flat line alone does not rule it out
    assert not fit["periodic"]


@pytest.mark.parametrize(
    ("end", "step", "period"), [(0.013, 0.001, 0.01274), (0.008, 0.001, 0.0078)]
)
def test_period_fit_accepts_a_half_open_grid_of_one_period(end, step, period):
    """np.arange(0, P, step) stops one step before P, but holds a whole 2e period (two repeats of
    the splitting): the grid the docs recommend."""
    rng = np.random.default_rng(5)
    v = np.arange(0.0, end, step)
    curves = {
        k: parity_split_model(v, period, 0.001, a, 0.4) + rng.normal(0, 0.05, v.size)
        for k, a in (("g", 2.5), ("e", 4.0))
    }
    fit = fit_parity_period(v, curves, period_hint=period)
    assert fit["period_v"] == pytest.approx(period, rel=0.03)
    assert fit["periodic"] and fit["period_consistent"]
    assert not any("period" in w and "undersampled" not in w for w in fit["warnings"])


def test_period_fit_needs_a_sweep_that_covers_the_period():
    v = np.arange(0.0, 0.0082, 0.0004)  # 0.68 periods
    curves = {"g": parity_split_model(v, 0.012, 0.001, 3.0, 0.4)}
    fit = fit_parity_period(v, curves, period_hint=0.012)
    assert fit["period_v"] == pytest.approx(0.012, rel=0.02)
    assert not fit["periodic"] and any("does not cover one period" in w for w in fit["warnings"])


def test_period_fit_needs_enough_points():
    fit = fit_parity_period([0.0, 0.001, 0.002], {"g": [1, 2, 1], "e": [2, 3, 2]})
    assert not fit["ok"] and fit["warnings"]


# ------------------------------------------------------------------------------------------
# program
# ------------------------------------------------------------------------------------------


@pytest.fixture(params=capture.VARIANTS)
def soccfg(request):
    return capture.FakeSocCfg(request.param)


def _cfg(**overrides):
    from qicklab.hardware.board import BaseConfig

    cfg = dict(BaseConfig)
    cfg.update(
        {
            "length": 15.3,
            "readout_length": 15.0,
            "adc_trig_offset": 0.3,
            "pulse_freq": 7095.4,
            "pulse_gain": 1500,
            "f_ge": 2651.0,
            "sigma": 0.08,
            "qubit_gain": 4200,
            "flattop_length": None,
            "relax_delay": 300,
            "shots": 4,
        }
    )
    cfg.update(overrides)
    return cfg


def test_program_without_pi_reference_is_unchanged(soccfg):
    """The base program is the readout-only one (its schedule is pinned in
    test_program_timing); the flag is a class attribute, not a cfg key."""
    plain = us_mod.UndrivenSingleShotProgram(soccfg, _cfg())
    assert not plain.pi_reference and not hasattr(plain, "pi_shots")
    assert [ro["trigs"] for ro in plain.ro_chs.values()] == [1]
    assert not any(i.get("label") == "PI_READOUT" for i in plain.prog_list)


def test_program_with_pi_reference_reads_twice_per_rep(soccfg):
    plain = us_mod.UndrivenSingleShotProgram(soccfg, _cfg())
    prog = us_mod.UndrivenSingleShotPiRefProgram(soccfg, _cfg())
    assert [ro["trigs"] for ro in prog.ro_chs.values()] == [2]
    assert prog.pi_freq_mhz == 2651.0
    # the pi read follows one full undriven shot (readout + relax_delay) and the pi pulse
    half = plain.scheduled_rep_period_cycles()
    offset = prog.scheduled_pi_offset_cycles()
    pi_cycles = prog.us2cycles(4 * 0.08 + 0.05)
    assert half < offset <= half + pi_cycles + 4
    assert prog.scheduled_rep_period_cycles() == offset + half
    assert prog.scheduled_pi_offset_us() == pytest.approx(offset / soccfg["tprocs"][0]["f_time"])
    other = us_mod.UndrivenSingleShotPiRefProgram(soccfg, _cfg(pi_reference_freq=2650.5))
    assert other.pi_freq_mhz == 2650.5


def test_collect_shots_splits_the_interleaved_reads(soccfg):
    reps = 3
    prog = us_mod.UndrivenSingleShotPiRefProgram(soccfg, _cfg(shots=reps))
    prog.readout_window_cycles = {0: 10}
    # read slot s of rep r carries 10 * (10 r + s)
    raw = np.array([10.0 * (10 * r + s) for r in range(reps) for s in range(2)])
    prog.di_buf, prog.dq_buf = [raw], [-raw]
    i, q = prog.collect_shots()
    pi_i, pi_q = prog.pi_shots
    assert i[0].tolist() == [[0.0, 10.0, 20.0]] and q[0].tolist() == [[-0.0, -10.0, -20.0]]
    assert pi_i[0].tolist() == [[1.0, 11.0, 21.0]] and pi_q[0].tolist() == [[-1.0, -11.0, -21.0]]


# ------------------------------------------------------------------------------------------
# experiment, on a stand-in program
# ------------------------------------------------------------------------------------------

PERIOD_V = 0.012


@pytest.fixture(autouse=True)
def _no_sleep(monkeypatch):
    monkeypatch.setattr(yoko_mod.time, "sleep", lambda s: None)
    monkeypatch.setattr(acquisition.time, "sleep", lambda s: None)
    monkeypatch.setattr(us_mod.time, "sleep", lambda s: None)


class _Yoko:
    def __init__(self):
        self.level = 0.0

    def query(self, cmd):
        return f"{self.level}"

    def write(self, cmd):
        self.level = float(cmd.split()[1])


def _stand_in_program(n_pairs):
    """Interleaved four-state record whose parity splittings follow |cos(2 pi V / P)|."""

    class _Prog:
        pi_reference = True
        pi_freq_mhz = 2651.0

        def __init__(self, soccfg, cfg):
            self.cfg = cfg

        def acquire(self, soc, load_pulses=True):
            v = float(self.cfg.get("current_voltage", 0.0))
            c = abs(np.cos(2 * np.pi * v / PERIOD_V))
            means = np.array([[0.0, 0.0], [1.2 * c, 0.0], [4.0, 3.0], [4.0 + 2.4 * c, 3.0]])
            seed = int(round(v * 1e5)) + 7
            iq_u, iq_pi, _, _ = simulate_interleaved_record(
                n_pairs, REP_US, OFFSET_US, 300, 300, 1000, 4000, (0.95, 0.9), means, seed=seed
            )
            self.pi_shots = ([iq_pi[None, :, 0]], [iq_pi[None, :, 1]])
            return [iq_u[None, :, 0]], [iq_u[None, :, 1]]

        def scheduled_rep_period_us(self):
            return REP_US

        def scheduled_pi_offset_us(self):
            return OFFSET_US

    return _Prog


def _experiment(tmp_path, monkeypatch, n_pairs, **cfg):
    monkeypatch.setattr(us_mod, "UndrivenSingleShotPiRefProgram", _stand_in_program(n_pairs))
    base = {"ts_bin_sizes": (1, 2), "parity_hmm_max_pairs": 2000}
    base.update(cfg)
    exp = us_mod.UndrivenSingleShot(
        path="Undriven",
        outerFolder=str(tmp_path) + "/",
        cfg=base,
        soc=types.SimpleNamespace(stop_tproc=lambda: None),
        yoko=_Yoko(),
        pi_reference=True,
    )
    assert exp.cfg["pi_reference"] is True
    exp.cfg.update({"readout_length": 15.0, "pulse_freq": 7095.4, "pulse_gain": 1500})
    exp.cfg.update({"relax_delay": 10.0})
    return exp


def test_single_bias_saves_the_pi_stream_and_the_parity_results(tmp_path, monkeypatch):
    exp = _experiment(tmp_path, monkeypatch, 3000)
    data = exp.acquire()
    d = data["data"]
    assert d["pi_shot_offset_us"] == OFFSET_US and d["pi_i_raw0"].size == 3000
    assert d["pr_pair_ok0"] == 1 and d["pr_hmm_n_pairs0"] == 2000
    exp.save_data(data)
    exp.display(data)
    with h5py.File(exp.fname, "r") as f:
        assert f["pi_i_raw0"].dtype == np.float32
        assert f["pr_states_pi0"].dtype == np.uint8 and f["pr_states_pi0"].shape == (3000,)
        assert f["pr_means0"].shape == (4, 2)
        assert float(f["pr_hmm_gamma01_hz0"][()]) > 0
    assert os.path.exists(exp._parity_path())


def test_charge_sweep_fits_the_2e_period(tmp_path, monkeypatch, capsys):
    exp = _experiment(
        tmp_path,
        monkeypatch,
        1500,
        charge_sweep=True,
        voltage_start=0.0,
        voltage_end=0.024,
        voltage_step=0.001,
        charge_period_v=PERIOD_V,
        parity_hmm_max_pairs=0,
    )
    data = exp.acquire()
    d = data["data"]
    assert d["sweep_pr_sep_g_sigma0"].shape == (24,)
    assert d["pr_period_periodic0"] == 1 and d["pr_period_consistent0"] == 1
    assert d["pr_period_v0"] == pytest.approx(PERIOD_V, rel=0.03)
    assert "follows |cos| with 2e period" in capsys.readouterr().out
    exp.save_data(data)
    exp.display(data)
    assert os.path.exists(exp._parity_path())
    with h5py.File(exp.fname, "r") as f:
        assert f["V3_pi_i_raw0"].dtype == np.float32
        assert "pr_period_nodes_v0" in f
