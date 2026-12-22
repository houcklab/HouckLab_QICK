"""Maximum-likelihood two-Gaussian fit of a 1-D projection, with the one- vs two-blob BIC test.

Every blob fit of the package goes through `fit_two_gaussians`. sklearn's GaussianMixture is not
used on its own: its default stopping rule (mean log-likelihood gain per iteration < 1e-3) ends
the fit while a minority blob below ~20 % is still merged into the majority, whatever the number
of shots (3 sigma and 10 % read as one blob, 1.5 sigma apart). Here the likelihood is maximized
by L-BFGS-B on a fine histogram, so the cost hardly depends on the number of shots.
"""

import numpy as np
from scipy import optimize

# Two blobs at least this many mean blob sigma apart count as resolved.
RESOLVED_SIGMA = 2.0
# Histogram bin in units of the narrower fitted sigma: it widens a sigma by < 0.05 %.
_BIN_PER_SIGMA = 0.1
_MAX_BINS = 1 << 16
# Bound on the ratio of the two widths. Both blobs carry the same readout noise. With freer widths a
# third cloud (|e>) turns the fit into one narrow and one wide blob: a balanced parity pair 2.2
# sigma apart with a 9 % |e> cloud read w 0.21 to 0.25 at a bound of 2, and 0.45 to 0.47 at 1.2. A
# true ratio of 1.4 costs 9 % in the separation (3.0 reads 3.3 sigma) and under 10 % in the rates; at
# 1.6 and 2.5 sigma the HMM rate reads ~1.5 times too high. In 481 recorded two-blob biases (BFC
# cooldown) the ratio with a bound of 2 is 1.10 in the median, 1.35 at the 90th percentile.
# Limit: one cloud with symmetric non-Gaussian tails (2 % of the shots 3 times wider) reads as two
# blobs, the second about 1 % or less in weight. Of 488 recorded biases 2 are better described by
# tails, both with blobs under 1 sigma apart.
_MAX_WIDTH_RATIO = 1.2
# Isolated far shots (readout glitches) are left out of the fit, or one of them would become a blob:
# at most this fraction of the samples (at least one shot), further than this many robust sigma.
_GLITCH_FRACTION = 1e-3
_GLITCH_SIGMA = 8.0
# Starting points, in units of the total standard deviation from the mean: (blob means, weight of
# the upper blob). Balanced, a small upper blob, a small lower blob.
_STARTS = (((-1.0, 1.0), 0.5), ((0.0, 3.0), 0.1), ((-3.0, 0.0), 0.9))


def isolated_glitches(x):
    """Mask of the isolated far samples of x (_GLITCH_FRACTION, _GLITCH_SIGMA). More far samples
    than that are a blob, and the mask is empty."""
    q1, mid, q3 = np.percentile(x, [25, 50, 75])
    far = np.abs(x - mid) > _GLITCH_SIGMA * (q3 - q1) / 1.349
    if q3 > q1 and far.sum() <= max(1.0, _GLITCH_FRACTION * x.size):
        return far
    return np.zeros(x.shape, bool)


def _binned(z, width):
    """(centers, counts) of the occupied bins of about `width`."""
    lo, hi = float(z.min()), float(z.max())
    n_bins = int(np.clip(np.ceil((hi - lo) / width), 1, _MAX_BINS))
    counts, edges = np.histogram(z, n_bins, range=(lo, hi))
    occupied = counts > 0
    return 0.5 * (edges[1:] + edges[:-1])[occupied], counts[occupied].astype(float)


def _components(theta):
    """(means, ln sigmas, ln weights) of theta = (mean 0, mean 1, ln sigma 0, ln(sigma 1 / sigma 0),
    logit of the weight of blob 1)."""
    log_sd = np.array([theta[2], theta[2] + theta[3]])
    return theta[:2], log_sd, -np.logaddexp(0.0, np.array([theta[4], -theta[4]]))


def _negative_loglik(theta, x, counts, n):
    """-ln L / n of the binned data and its gradient."""
    mu, log_sd, log_w = _components(theta)
    u = (x[:, None] - mu) * np.exp(-log_sd)
    lp = log_w - log_sd - 0.5 * np.log(2 * np.pi) - 0.5 * u**2
    total = np.logaddexp(lp[:, 0], lp[:, 1])
    r = np.exp(lp - total[:, None]) * counts[:, None]
    d_mu = (r * u).sum(0) * np.exp(-log_sd)
    d_log_sd = (r * (u**2 - 1.0)).sum(0)
    d_logit = r[:, 1].sum() - n * np.exp(log_w[1])
    grad = np.array([*d_mu, d_log_sd.sum(), d_log_sd[1], d_logit])
    return -float(counts @ total) / n, -grad / n


def _maximize(x, counts, starts):
    span = (float(x[0]), float(x[-1]))
    log_ratio = np.log(_MAX_WIDTH_RATIO)
    bounds = [span, span, (np.log(1e-4), 1.0), (-log_ratio, log_ratio), (-20.0, 20.0)]
    n = float(counts.sum())
    fits = [
        optimize.minimize(
            _negative_loglik,
            np.clip(start, [b[0] for b in bounds], [b[1] for b in bounds]),
            args=(x, counts, n),
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": 2000, "ftol": 1e-4 / n, "gtol": 1e-2 / n},  # ~1e-4 nat in total
        )
        for start in starts
    ]
    return min(fits, key=lambda res: res.fun)


def fit_two_gaussians(x):
    """Two-Gaussian maximum-likelihood fit of the samples x, and whether they need two.

    Returns None for fewer than 20 finite samples or zero spread, else a dict: means, sigmas,
    weights (sorted by mean), bic_1, bic_2 (one and two Gaussians) and two_blobs = bic_2 < bic_1.
    With two_blobs False the two components are arbitrary (any split of one Gaussian fits it
    equally well), so do not read a separation or a weight from them. Isolated far samples are left
    out (isolated_glitches). The BIC counts every sample
    as independent: thin a smoothed trace to one sample per smoothing length first.
    """
    x = np.asarray(x, dtype=float).ravel()
    x = x[np.isfinite(x)]
    if x.size:
        x = x[~isolated_glitches(x)]
    n = x.size
    mean, std = (float(np.mean(x)), float(np.std(x))) if n else (np.nan, 0.0)
    if n < 20 or not std > 0:
        return None
    z = (x - mean) / std
    q1, q3 = np.percentile(z, [25, 75])
    width = _BIN_PER_SIGMA * float(np.clip((q3 - q1) / 1.349, 0.05, 1.0))
    starts = [[*mu, np.log(0.7), 0.0, np.log(w / (1 - w))] for mu, w in _STARTS]
    for _ in range(4):
        centers, counts = _binned(z, width)
        res = _maximize(centers, counts, starts)
        narrow = float(np.exp(_components(res.x)[1].min()))
        if width <= 1.5 * _BIN_PER_SIGMA * narrow:
            break
        # the blobs are narrower than the spread suggested: finer bins, from this solution on
        width, starts = _BIN_PER_SIGMA * narrow, [res.x, *starts]

    mu, log_sd, log_w = _components(res.x)
    order = np.argsort(mu)
    # both likelihoods on the same histogram, so that its bin width cancels in the comparison
    spread = float(np.sqrt(counts @ (centers - counts @ centers / n) ** 2 / n))
    bic_1 = 2 * np.log(n) + 2 * n * (np.log(std * spread) + 0.5 * np.log(2 * np.pi) + 0.5)
    bic_2 = 5 * np.log(n) + 2 * n * (np.log(std) + float(res.fun))
    return {
        "means": mean + std * mu[order],
        "sigmas": std * np.exp(log_sd[order]),
        "weights": np.exp(log_w[order]),
        "bic_1": float(bic_1),
        "bic_2": float(bic_2),
        "two_blobs": bool(bic_2 < bic_1),
    }


def upper_blob_probability(x, means, sigmas, weights):
    """P(sample belongs to blob 1 | x) for each sample, from a two-Gaussian fit."""
    x = np.asarray(x, dtype=float).ravel()
    means, sigmas, weights = (np.asarray(v, dtype=float) for v in (means, sigmas, weights))
    with np.errstate(divide="ignore"):
        lp = np.log(weights) - np.log(sigmas) - 0.5 * ((x[:, None] - means) / sigmas) ** 2
    return np.exp(lp[:, 1] - np.logaddexp(lp[:, 0], lp[:, 1]))
