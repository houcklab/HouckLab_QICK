"""Parity switching rate against the time after a quasiparticle pulse, from single reads.

The quantity taken from the data is the persistence of a pair of consecutive reads,
p = 2 P(the later read is in the blob of the earlier one) - 1 = c exp(-2 int Gamma dt), mean over the
two blobs, with Gamma the mean of the two switching rates and c the loss through misread blobs and
through flips that the reads themselves cause. The pulse adds Gamma_x(t) = A u(t); c and the steady
rate drop out of the ratio to the arm without a pulse. Quasiparticles x' = -a x - r x^2 give
int u dt = ln(1 + b E) / b with E = (1 - exp(-a t)) / a and b = r x(0); b = 0 is the single
exponential. Rates per second, times in us from the end of the pulse.

Formulas, assumptions and simulated precision: docs/experiments/parity_recovery.md.
"""

import numpy as np
from scipy import optimize
from scipy.stats import chi2, norm

from qicklab.analysis.mixture import fit_two_gaussians

ARMS = ("on", "far", "zero")  # pulse; far-detuned pulse of the same power; pulse amplitude zero
MIN_SEPARATION = 2.0  # blob sigma; below it the reads are not assigned to blobs
MIN_SHOTS = 300  # with fewer, P_FALSE does not hold (2.5 % at 100 shots)
P_FALSE = 0.01  # chance to report an excess, or recombination, where there is none
P_DISTURBED = 1e-3  # chance to call any read of an undisturbed record disturbed
P_UNEQUAL = 1e-5  # chance to call the recoveries out of the two blobs different (Gaussian errors)
N_RATES = 25  # recovery rates tried in the search for an excess


def assign_blobs(iq, reference):
    """(labels 0/1, iq in blob sigma along + 1j across the line between the blobs, separation).
    The blobs are taken from the reads in `reference`."""
    ref = np.ravel(reference)
    xy = np.stack([ref.real, ref.imag], axis=-1)
    axis = np.linalg.eigh(np.cov(xy.T))[1][:, 1]
    turn = np.conj(complex(*axis))
    fit = fit_two_gaussians((ref * turn).real)
    if fit is None or not fit["two_blobs"]:
        raise ValueError("the reads show one blob: no parity contrast to analyze")
    sigma = fit["sigmas"].mean()
    separation = np.diff(fit["means"])[0] / sigma
    if separation < MIN_SEPARATION:
        raise ValueError(f"the blobs are {separation:.1f} sigma apart, {MIN_SEPARATION} are needed")
    z = (iq * turn - fit["means"].mean() - 1j * np.median((ref * turn).imag)) / sigma
    return (z.real > 0).astype(np.int8), z, float(separation)


def persistence(first, second):
    """(p, influence) of pairs of 0/1 reads, arrays (shots, pairs). The covariance of the p of
    several pairs is influence.T @ influence; pairs of different shots are independent."""
    x, y = first - first.mean(0), second - second.mean(0)
    var = (x**2).mean(0)
    p = (x * y).mean(0) / var
    return p, (x * y - p * x**2) / var / len(x)


def staying(labels, sides=(0, 1)):
    """(p, influence, scale): p = 2 P(next read in the same blob) - 1, mean over the blobs in
    `sides`, for every read but the first and the last; var(p) = scale (1 - p^2).

    Only reads that lie in the same blob as the read before them count. A single misread read of
    the other blob would look like a switch out of this one, and the share of such reads changes
    with the population of the blobs.
    """
    p, influence, scale = 0.0, 0.0, 0.0
    for side in sides:
        w = (labels[:, :-2] == side) & (labels[:, 1:-1] == side)
        n = np.maximum(w.sum(0), 1)
        same = 2.0 * (labels[:, 2:] == side) - 1
        mean = (same * w).sum(0) / n
        p, influence = p + mean / len(sides), influence + (same - mean) * w / n / len(sides)
        scale = scale + 1 / n / len(sides) ** 2
    return p, influence, scale


def excess_integral(t_us, a, b):
    """Integral of u from 0 to t (us), u(0) = 1; a, b in 1/s."""
    t, a = np.asarray(t_us, float) * 1e-6, max(a, 1e-3)
    e = -np.expm1(-a * t) / a
    return 1e6 * (np.log1p(b * e) / b if b > 1e-3 else e)


def _interval(t_us, a, b=0.0):
    return np.diff(excess_integral(t_us, a, b)) * 1e-6


def disturbed_reads(z_on, z_zero, labels_on, labels_zero):
    """(number of reads after the pulse to leave out, common shift of the two blobs per read).

    A tail of the pulse in the resonator, or a qubit in level 1, moves both blobs. A switch during
    a read pulls the two blobs toward each other, which the mean over the two does not see.
    """
    shift, var = np.zeros(z_on.shape[1], complex), np.zeros((2, z_on.shape[1]))
    for sign, z, lab in ((1, z_on, labels_on), (-1, z_zero, labels_zero)):
        for side in (0, 1):
            w = lab == side
            n = np.maximum(w.sum(0), 2)
            mean = (z * w).sum(0) / n
            d = (z - mean) * w
            shift += sign * mean / 2
            var += np.stack([(d.real**2).sum(0), (d.imag**2).sum(0)]) / n**2 / 4
    stat = shift.real**2 / var[0] + shift.imag**2 / var[1]
    bad = chi2.sf(stat, 2) < P_DISTURBED / len(stat)
    skip = 0
    while bad[skip : skip + 2].any():  # two good reads in a row end it
        skip += 1
    return skip, shift


def background(labels, period_us):
    """Steady switching rate from the arm without a pulse: (rate, error, contrast), the slope of
    ln p against the distance of the two reads. Flips caused by the reads count in this rate."""
    n = labels.shape[1]
    lags = np.unique(np.geomspace(1, max(n // 2, 1), 8).round().astype(int))
    lnp, influence = [], []
    for lag in lags:
        first, second = labels[:, :-lag].astype(float), labels[:, lag:].astype(float)
        x, y = first - labels.mean(), second - labels.mean()
        var = (x**2).mean()
        p = (x * y).mean() / var
        lnp.append(np.log(max(p, 1e-9)))
        influence.append((x * y - p * x**2).mean(1) / var / p / len(x))
    cov = np.array(influence) @ np.array(influence).T + 1e-14 * np.eye(len(lags))
    design = np.stack([np.ones(len(lags)), -2e-6 * lags * period_us], axis=1)
    inv = np.linalg.pinv(cov, hermitian=True)
    errors = np.linalg.inv(design.T @ inv @ design)
    c, rate = errors @ design.T @ inv @ np.array(lnp)
    return float(rate), float(np.sqrt(errors[1, 1])), float(np.exp(c))


class _Pairs:
    """Pairs of consecutive reads of one arm next to those of the arm without a pulse.

    t_us: the reads, without the one in front of the first pair. A pair of reads flips in few
    shots, so a variance estimated pair by pair would give the largest weight to the pairs that
    happened to flip least: it is taken from the persistence of the model instead. A misread read
    enters one pair only, so the pairs are independent.
    """

    def __init__(self, arm, zero, t_us, sides=(0, 1)):
        self.t = t_us
        self.p, _, self.scale = staying(arm, sides)
        # the arm without a pulse is steady: one persistence for all of its pairs. An arm in which
        # no read changes counts as one with a single flip
        p0, influence, _ = staying(zero, sides)
        one_flip = 2 / influence.size
        self.p0 = min(float(p0.mean()), 1 - one_flip)
        self.p0_err = max(float(np.sqrt(np.sum(influence.mean(1) ** 2))), one_flip)
        self.weigh(self.p0)

    def weigh(self, p_model):
        """Set the errors for the persistence p_model."""
        self.error = np.sqrt(self.scale * np.maximum(1 - p_model**2, 1 - self.p0**2))

    def residuals(self, p0, excess):
        """Residuals / error for the integrated excess rate of every pair, plus that of p0."""
        r = (self.p - p0 * np.exp(-2 * excess)) / self.error
        return np.append(r, (p0 - self.p0) / self.p0_err)

    def _matched(self, rates):
        """(filters, error, weight of p0): filters @ (p - p0) is the amplitude A at each recovery
        rate; the part of the response that a change of p0 can take up is projected out."""
        rows = np.array([-2 * self.p0 * _interval(self.t, a) for a in rates])
        w = np.column_stack([rows / self.error, np.zeros(len(rows))])
        ref = np.append(1 / self.error, -1 / self.p0_err)
        ref /= np.linalg.norm(ref)
        w -= np.outer(w @ ref, ref)
        size = np.linalg.norm(w, axis=1)
        return w[:, :-1] / self.error / size[:, None] ** 2, 1 / size, w[:, -1] / size**2

    def amplitude(self, rates):
        """(amplitude, error) at each recovery rate, weighted for no excess."""
        filters, err, _ = self._matched(rates)
        return filters @ (self.p - self.p0), err

    def threshold(self, rates, rng):
        """The largest amplitude / error over all rates that steady switching exceeds with the
        probability P_FALSE, from numbers of flips drawn at random."""
        filters, err, w0 = self._matched(rates)
        n, flip = (1 / self.scale).round().astype(int), (1 - self.p0) / 2
        noise = -2 * (rng.binomial(n, flip, (4000, len(n))) - n * flip) / n
        z = (noise @ filters.T + rng.normal(size=(len(noise), 1)) * w0) / err
        return float(np.quantile(z.max(1), 1 - P_FALSE))


def _fit(pairs, amplitude, a, recombination, rounds=0):
    """Least squares over p0, ln A, ln a (and ln b): (parameters, covariance, chi square,
    residuals). `rounds` times the weights are set from the fitted model."""
    span = pairs.t[-1] - pairs.t[0]
    step = np.diff(pairs.t).min()
    low, high = np.log(0.05e6 / span), np.log(5e6 / step)
    start = [pairs.p0, np.log(max(amplitude, 1.0)), np.clip(np.log(a), low, high)]
    lower, upper = [0, np.log(1e-2), low], [1, np.log(1e8), high]
    if recombination:
        lower, upper = [*lower, np.log(1e-2)], [*upper, np.log(1e8)]

    def excess(x):
        b = np.exp(x[3]) if recombination else 0.0
        return np.exp(x[1]) * _interval(pairs.t, np.exp(x[2]), b)

    def residuals(x):
        return pairs.residuals(x[0], excess(x))

    starts = [start]
    if recombination:
        starts = [
            [*start, start[2]],
            [start[0], start[1] + 1, max(start[2] - 2, low), start[2] + 1],
        ]
    for left in range(rounds, -1, -1):
        fits = [
            optimize.least_squares(residuals, s, bounds=(lower, upper), x_scale="jac")
            for s in starts
        ]
        best = min(fits, key=lambda f: f.cost)
        if left:
            pairs.weigh(best.x[0] * np.exp(-2 * excess(best.x)))
            starts = [best.x]
    cov = np.linalg.pinv(best.jac.T @ best.jac)
    return best.x, cov, 2 * float(best.cost), residuals


def _highest_b(fit, chi2_min):
    """95 % upper limit on b: where chi square, minimized over the rest, has grown by 2.71."""
    x, _, _, residuals = fit
    box = ([0, np.log(1e-2), x[2] - 7], [1, np.log(1e8), x[2] + 7])

    def growth(ln_b):
        res = optimize.least_squares(
            lambda y: residuals([*y, ln_b]), x[:3], bounds=box, x_scale="jac"
        )
        return 2 * res.cost - chi2_min - 2.71

    lo = min(x[3], np.log(1e5))
    hi = lo
    while growth(hi) < 0:
        hi += 1.0
        if hi > np.log(1e8):
            return np.inf
    while growth(lo) > 0:
        lo -= 1.0
        if lo < np.log(1e-2):
            return 0.0
    return float(np.exp(optimize.brentq(growth, lo, hi, xtol=0.02)))


def analyze_parity_recovery(iq, t_us, n_pre, seed=0):
    """Recovery of the parity switching rate after the pulse.

    iq: {arm: complex (shots, reads)} for the ARMS; t_us: read centers from the end of the pulse,
    the first n_pre of them before the pulse. Returns a flat dict of numbers, arrays and text; `ok`
    False with a `reason` when no number should be used.
    """
    t_us = np.asarray(t_us, float)
    t = t_us[n_pre:]
    rng = np.random.default_rng(seed)
    nan = np.nan
    out = {"ok": False, "reason": "", "detected": False, "warnings": "", "verdict": "none"}
    out.update(dict.fromkeys(("a_hz", "a_err_hz", "amplitude_hz", "amplitude_err_hz", "b_hz",
                              "b_max_hz", "delta_chi2", "fit_p", "far_z", "far_ratio"), nan))  # fmt: skip
    out.update((key, np.full(2, nan)) for key in ("a_blob_hz", "a_blob_err_hz"))
    if len(iq["zero"]) < MIN_SHOTS:
        out["reason"] = f"{len(iq['zero'])} shots, at least {MIN_SHOTS} are needed"
        return out
    try:
        labels, z, separation = assign_blobs(np.stack([iq[arm] for arm in ARMS]), iq["zero"])
    except ValueError as err:
        out["reason"] = str(err)
        return out
    labels = dict(zip(ARMS, labels))
    z = dict(zip(ARMS, z))
    centers = np.array([iq["zero"][labels["zero"] == side].mean() for side in (0, 1)])
    post = {arm: labels[arm][:, n_pre:] for arm in ARMS}
    skip, shift = disturbed_reads(
        z["on"][:, n_pre:], z["zero"][:, n_pre:], post["on"], post["zero"]
    )
    rate0, rate0_err, contrast = background(post["zero"], np.diff(t).mean())
    out.update(
        separation_sigma=separation,
        blobs_i=centers.real,
        blobs_q=centers.imag,
        n_shots=len(post["on"]),
        n_skipped=skip,
        shift_sigma=np.abs(shift),
        t_us=t,
        background_hz=rate0,
        background_err_hz=rate0_err,
        contrast=contrast,
        resolution_us=float(np.diff(t).mean()),
    )
    if len(t) - skip < 6:
        out["reason"] = f"the pulse disturbs the first {skip} of {len(t)} reads: too few are left"
        return out
    warnings = []
    # the last read before the pulse, then the reads that are used
    used = {arm: np.delete(x, np.s_[n_pre : n_pre + skip], axis=1)[:, n_pre - 1 :]
            for arm, x in labels.items()}  # fmt: skip
    on, far = (_Pairs(used[arm], used["zero"], t[skip:]) for arm in ("on", "far"))
    if not on.p0 > 5 * on.p0_err:
        out["reason"] = "one read does not tell the next: no parity that lasts from read to read"
        return out

    # excess per interval, for the plot
    width = np.diff(on.t) * 1e-6
    with np.errstate(divide="ignore", invalid="ignore"):
        out["excess_hz"] = -np.log(on.p / on.p0) / (2 * width)
        spread = on.scale * np.maximum(1 - on.p**2, 1 - on.p0**2)
        out["excess_err_hz"] = np.sqrt(spread) / np.abs(on.p) / (2 * width)
        out["far_excess_hz"] = -np.log(far.p / far.p0) / (2 * width)
    out["t_mid_us"] = 0.5 * (on.t[1:] + on.t[:-1])

    rates = np.geomspace(1e6 / (on.t[-1] - on.t[0]), 1e6 / np.diff(on.t).mean(), N_RATES)
    amplitude, err = on.amplitude(rates)
    threshold = on.threshold(rates, rng)
    best = int(np.argmax(amplitude / err))
    out.update(
        ok=True,
        search_rates_hz=rates,
        limit_hz=np.maximum(amplitude, 0) + norm.ppf(0.95) * err,  # 95 % limit on A at each rate
        z_max=float((amplitude / err)[best]),
        z_threshold=threshold,
        detected=bool((amplitude / err)[best] > threshold),
    )
    out["limit_switches"] = float(np.max(out["limit_hz"] / rates))  # extra switches per pulse
    if not out["detected"]:
        return out

    # the two forms are compared under one set of weights, that of the more general one
    both = _fit(on, amplitude[best], rates[best], recombination=True, rounds=3)
    single = _fit(on, amplitude[best], rates[best], recombination=False)
    dof = len(on.p) - 2
    out["delta_chi2"] = single[2] - both[2]
    b_max = _highest_b(both, min(single[2], both[2]))
    recombines = out["delta_chi2"] > chi2.isf(2 * P_FALSE, 1)  # b >= 0: half a chi square
    x, cov, chi2_min = (both if recombines else single)[:3]
    a, height = np.exp(x[2]), np.exp(x[1])
    out.update(
        verdict="recombination" if recombines else "single" if b_max < a else "undecided",
        a_hz=float(a),
        a_err_hz=float(a * np.sqrt(cov[2, 2])),
        amplitude_hz=float(height),
        amplitude_err_hz=float(height * np.sqrt(cov[1, 1])),
        b_hz=float(np.exp(both[0][3])) if recombines else 0.0,
        b_max_hz=float(b_max),
        fit_p=float(chi2.sf(chi2_min, dof - recombines)),
    )
    if out["fit_p"] < 1e-3:
        warnings.append(f"neither form fits (p = {out['fit_p']:.1g})")

    # the far-detuned pulse: same search at the rate just found
    far_a, far_err = (float(v[0]) for v in far.amplitude([a]))
    out["far_z"], out["far_ratio"] = far_a / far_err, far_a / height
    if out["far_z"] > norm.isf(1e-3):
        warnings.append(
            "the far-detuned pulse raises the switching too: not selective in frequency"
        )

    # A parity that has switched stays switched; a level-1 population falls back. The last read
    # before the pulse against the last quarter of the record tells the two apart.
    late = slice(n_pre + len(t) - max(len(t) // 4, 1), None)
    p_late = {}
    for arm in ("on", "zero"):
        first = np.repeat(labels[arm][:, n_pre - 1 : n_pre].astype(float), len(t_us[late]), axis=1)
        p, infl = persistence(first, labels[arm][:, late].astype(float))
        p_late[arm] = p.mean(), np.sqrt(np.sum(infl.mean(1) ** 2))
    seen = p_late["on"][0] / p_late["zero"][0]
    seen_err = abs(seen) * np.hypot(*(e / p for p, e in p_late.values()))
    b = out["b_hz"]
    lost = height * (excess_integral(on.t[-1], a, b) - excess_integral(on.t[0], a, b)) * 1e-6
    lost_err = lost * np.sqrt(max(cov[1, 1] + cov[2, 2] - 2 * cov[1, 2], 0.0))
    out["memory_seen"], out["memory_seen_err"] = float(seen), float(seen_err)
    out["memory_expected"] = float(np.exp(-2 * lost))
    if seen - out["memory_expected"] > 3.1 * np.hypot(seen_err, 2 * lost_err * np.exp(-2 * lost)):
        warnings.append(
            "the reads fall back to the blob from before the pulse: level 1, not parity"
        )

    # out of each blob alone: a hidden state next to one blob delays the switches out of this blob
    blobs = [
        _fit(
            _Pairs(used["on"], used["zero"], t[skip:], (side,)),
            *(amplitude[best], rates[best]),
            recombination=False,
            rounds=3,
        )
        for side in (0, 1)
    ]
    ln_a, ln_err = np.array([(x[2], np.sqrt(cov[2, 2])) for x, cov, *_ in blobs]).T
    out["a_blob_hz"], out["a_blob_err_hz"] = np.exp(ln_a), np.exp(ln_a) * ln_err
    if abs(ln_a[1] - ln_a[0]) > norm.isf(P_UNEQUAL / 2) * np.hypot(*ln_err):
        out["verdict"] = "unequal"
        out.update(dict.fromkeys(("a_hz", "a_err_hz", "amplitude_hz", "amplitude_err_hz", "b_hz",
                                  "b_max_hz"), nan))  # fmt: skip
        warnings.append(
            "the two blobs give different recoveries: a hidden state next to one of them; "
            "the rate out of the other blob is that of the parity"
        )

    if t_us[-1] - t_us[0] < 2e6 / a:
        warnings.append("the reads end within two recovery times: add reads")
    out["warnings"] = "; ".join(warnings)
    return out
