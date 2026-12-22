"""The converged two-Gaussian fit (qicklab/analysis/mixture.py) and the blob fits built on it.

sklearn's GaussianMixture at its default tolerance stopped while a small minority blob was still
merged into the majority: 3 sigma and 10 % read as one blob, 1.45 sigma apart.
"""

import numpy as np
import pytest

from qicklab.analysis.mixture import fit_two_gaussians, upper_blob_probability
from qicklab.analysis.readout import calibrate_readout_from_record
from qicklab.analysis.telegraph_trace import (
    fit_two_blobs_1d,
    pick_trace_window,
    trace_point_quality,
)
from qicklab.analysis.undriven import analyze_undriven_cloud
from qicklab.analysis.uss_readout import score_uss_point
from qicklab.analysis.zero_span_checks import projected_histogram_snr

MINORITY = [(2.5, 0.10), (3.0, 0.10), (3.0, 0.15), (3.0, 0.90), (4.5, 0.05), (4.5, 0.13)]


def _shots(sep, w_upper, n=60_000, seed=1):
    """(samples, blob 1?) of a two-blob projection with unit blob width."""
    rng = np.random.default_rng(seed)
    upper = rng.random(n) < w_upper
    return sep * upper + rng.normal(size=n), upper


def _loglik(x, means, sigmas, weights):
    u = (x[:, None] - np.asarray(means)) / np.asarray(sigmas)
    return np.sum(np.log((np.asarray(weights) / sigmas * np.exp(-0.5 * u**2)).sum(1)))


@pytest.mark.parametrize(("sep", "w"), MINORITY)
def test_minority_blob_is_found(sep, w):
    x, _ = _shots(sep, w)
    fit = fit_two_gaussians(x)
    assert fit["two_blobs"]
    assert np.diff(fit["means"])[0] == pytest.approx(sep, abs=0.2)
    assert fit["weights"][1] == pytest.approx(w, abs=0.02)
    assert fit["sigmas"] == pytest.approx([1.0, 1.0], abs=0.1)
    # a maximum: no less likely than the parameters the shots were drawn with
    truth = _loglik(x, [0.0, sep], [1.0, 1.0], [1 - w, w])
    assert _loglik(x, fit["means"], fit["sigmas"], fit["weights"]) >= truth - 0.5


@pytest.mark.parametrize("n", [1_000, 60_000])
def test_one_gaussian_shows_one_blob(n):
    for seed in range(5):
        x, _ = _shots(0.0, 0.0, n, seed)
        assert not fit_two_gaussians(x)["two_blobs"]
    means, sigmas, weights = fit_two_blobs_1d(x)
    assert means[0] == means[1] == pytest.approx(np.mean(x))
    assert sigmas == pytest.approx([np.std(x)] * 2) and weights.tolist() == [1.0, 0.0]


def test_fit_does_not_depend_on_units():
    x, _ = _shots(3.0, 0.1)
    ref = fit_two_gaussians(x)
    for scale, offset in ((1e-4, 7.0), (1e6, 0.0), (1.0, -3e3)):
        fit = fit_two_gaussians(scale * x + offset)
        assert fit["means"] == pytest.approx(scale * ref["means"] + offset, rel=1e-4)
        assert fit["sigmas"] == pytest.approx(scale * ref["sigmas"], rel=1e-3)
        assert fit["weights"] == pytest.approx(ref["weights"], abs=1e-4)


def test_narrow_blobs_far_apart_are_resolved():
    # 200 sigma apart: the first histogram is far too coarse for the blob widths
    fit = fit_two_gaussians(_shots(200.0, 0.3)[0])
    assert np.diff(fit["means"])[0] == pytest.approx(200.0, abs=0.1)
    assert fit["sigmas"] == pytest.approx([1.0, 1.0], abs=0.03)


def test_a_broad_background_does_not_hide_the_second_blob():
    # 16 % second blob at 5 sigma on a 10 % background 4 times wider than the blobs: with free
    # widths the best fit is one narrow and one broad Gaussian, 1.4 sigma apart
    rng = np.random.default_rng(0)
    which = rng.choice(3, 60_000, p=[0.74, 0.16, 0.10])
    x = np.array([0.0, 5.0, 1.5])[which] + np.array([1.0, 1.0, 4.0])[which] * rng.normal(
        size=60_000
    )
    fit = fit_two_gaussians(x)
    assert max(fit["sigmas"]) <= 1.201 * min(fit["sigmas"])
    assert np.diff(fit["means"])[0] / np.mean(fit["sigmas"]) > 2


@pytest.mark.parametrize("third", [4.0, -2.0])
def test_a_third_cloud_does_not_unbalance_the_parity_pair(third):
    # balanced parity blobs 2.2 sigma apart and a 9 % |e> cloud
    rng = np.random.default_rng(0)
    which = rng.choice(3, 60_000, p=[0.455, 0.455, 0.09])
    fit = fit_two_gaussians(np.array([0.0, 2.2, third])[which] + rng.normal(size=60_000))
    assert fit["weights"].min() > 0.4
    assert np.diff(fit["means"])[0] / np.mean(fit["sigmas"]) == pytest.approx(2.0, abs=0.2)


def test_one_glitch_shot_is_not_a_blob():
    rng = np.random.default_rng(2)
    x = np.where(rng.random(20_000) < 0.5, 2.3, 0.0) + rng.normal(size=20_000)
    x[0] = 40.0
    fit = fit_two_gaussians(x)
    assert np.diff(fit["means"])[0] == pytest.approx(2.3, abs=0.1)
    assert fit["weights"].min() == pytest.approx(0.5, abs=0.05)
    single = rng.normal(size=20_000)
    single[0] = 15.0
    assert not fit_two_gaussians(single)["two_blobs"]
    # 40 shots of a real blob are kept
    far = np.where(np.arange(20_000) < 40, 12.0, 0.0) + rng.normal(size=20_000)
    fit = fit_two_gaussians(far)
    assert fit["two_blobs"] and fit["weights"].min() == pytest.approx(0.002, abs=2e-4)


def test_record_calibration_survives_a_glitch_shot():
    rng = np.random.default_rng(3)
    x = np.where(rng.random(20_000) < 0.4, 3.0, 0.0) + rng.normal(size=20_000)
    x[0] = 40.0
    cal = calibrate_readout_from_record(2500 * x, 2500 * rng.normal(size=20_000))
    assert cal["w_e"] == pytest.approx(0.4, abs=0.03)
    assert cal["snr_analog"] == pytest.approx(3.0, abs=0.2)


def test_unusable_input_gives_none():
    assert fit_two_gaussians(np.zeros(100)) is None
    assert fit_two_gaussians(np.arange(5.0)) is None
    assert fit_two_gaussians([]) is None
    assert fit_two_blobs_1d(np.full(50, np.nan)) is None


def test_undriven_cloud_counts_a_minority_blob():
    x, upper = _shots(3.0, 0.10)
    q = np.random.default_rng(2).normal(size=x.size)
    cloud = analyze_undriven_cloud(x, q)
    assert cloud["n_blobs"] == 2
    assert cloud["separation_sigma"] == pytest.approx(3.0, abs=0.15)
    assert cloud["secondary_population"] == pytest.approx(0.10, abs=0.01)
    assert np.mean(cloud["labels"] == upper) > 0.96  # Bayes error 3 sigma, 10 %: 3.4 %
    single = analyze_undriven_cloud(q, np.roll(q, 1))
    assert single["n_blobs"] == 1 and single["separation_sigma"] == 0.0
    assert single["blob_sigmas_proj"][0] == pytest.approx(1.0, abs=0.02)


def test_trace_and_optimizer_scores():
    x, _ = _shots(3.0, 0.10)
    q = np.random.default_rng(2).normal(size=x.size)
    t = np.arange(x.size) * 20.0
    qual = trace_point_quality(x, q, t)
    assert qual["separation_sigma"] == pytest.approx(3.0, abs=0.15)
    assert qual["score"] == pytest.approx(3.0 * 4 * 0.1 * 0.9, abs=0.1)
    point = score_uss_point(x, q, t)
    assert point["w_minor"] == pytest.approx(0.10, abs=0.01) and point["sep_err"] < 0.15
    # one blob: measured, with separation and score 0
    single = score_uss_point(q, np.roll(q, 1), t)
    assert single["sep_sigma"] == single["score"] == single["w_minor"] == 0.0
    assert single["blob_sigma_iq"] == pytest.approx(1.0, abs=0.02)


def test_one_level_trace_shows_no_second_level():
    # moving average of uncorrelated g/e shots: one level, however many (correlated) samples
    for seed in range(4):
        x, _ = _shots(3.0, 0.4, 100_000, seed)
        t = np.arange(x.size) * 20.0
        win = pick_trace_window(t, x - 1.5, np.ones(x.size, bool), 3.0, fit_levels=True)
        assert win["start"] is not None
        assert not win["levels_separation"] >= 2.5  # NaN: one level


def test_record_calibration_finds_a_small_e_cloud():
    x, _ = _shots(3.0, 0.08, 40_000)
    q = np.random.default_rng(2).normal(size=x.size)
    # raw accumulator sums: g and e along a tilted axis
    i, q = 2500 * (0.6 * x - 0.8 * q) + 12_000, 2500 * (0.8 * x + 0.6 * q) - 3_000
    cal = calibrate_readout_from_record(i, q)
    assert cal["w_e"] == pytest.approx(0.08, abs=0.01)
    assert cal["snr_analog"] == pytest.approx(3.0, abs=0.15)
    assert np.allclose(cal["e_center"] - cal["g_center"], [4500, 6000], atol=400)


def test_zero_span_histogram_with_uneven_occupation():
    h = projected_histogram_snr(_shots(3.0, 0.15)[0])
    assert h["is_bimodal"] and h["separation_snr"] == pytest.approx(3.0, abs=0.15)
    assert h["weights"][1] == pytest.approx(0.15, abs=0.01)

    # a null control reads no separation, whatever split of the one Gaussian the fit returns
    for seed in range(5):
        null = projected_histogram_snr(np.random.default_rng(seed).normal(size=50_000))
        assert null["separation_snr"] == 0.0 and null["overlap"] == 1.0 and not null["is_bimodal"]


def test_upper_blob_probability():
    p = upper_blob_probability([-5.0, 1.5, 8.0], [0.0, 3.0], [1.0, 1.0], [0.5, 0.5])
    assert p == pytest.approx([0.0, 0.5, 1.0], abs=1e-6)
