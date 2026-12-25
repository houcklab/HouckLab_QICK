"""Parity switching rate against the time after a quasiparticle pulse, from single reads.

The quantity taken from the data is the persistence of a pair of consecutive reads,
p = 2 P(the later read is in the blob of the earlier one) - 1 = c exp(-2 int Gamma dt), mean over the
two blobs, with Gamma the mean of the two switching rates (0 to 1 and 1 to 0) and c the loss through
misread blobs and through flips that the reads themselves cause. The pulse adds Gamma_x(t) = A u(t);
c and the steady rate drop out of the ratio to the arm without a pulse. Quasiparticles
x' = -a x - r x^2 give int u dt = ln(1 + b E) / b with E = (1 - exp(-a t)) / a and b = r x(0); b = 0
is the single exponential. What happens before the first read that can be used is seen only in the
parity memory across the pulse. Rates per second, times in us from the end of the pulse.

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
P_DISTURBED = 1e-3  # chance to call any read of an undisturbed record disturbed, per arm
P_CHECK = 1e-3  # chance that a check of the result, or switches during the pulse, come from noise
P_UNEQUAL = 1e-5  # chance to call the recoveries out of the two blobs different (Gaussian errors)
N_RATES = 25  # recovery rates tried in the search for an excess
NEAR = 2.0  # sigma above the threshold: a warning when reads were left out
_SPANS = (1, 4, 16)  # reads averaged to look for a disturbance
_MIN_READS = 10  # of a blob at one delay, for the search for a disturbance to use it there
# results that are given only when the model describes the excess
FITTED = (
    *("a_hz", "a_err_hz", "first_hz", "first_err_hz"),
    *("amplitude_hz", "amplitude_err_hz", "b_hz", "b_max_hz"),
)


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


def staying(labels, misread=0.0, sides=(0, 1)):
    """(stay, count, influence) for every read but the first and the last, blobs in `sides`:
    stay = 2 P(next read in the same blob) - 1 and the number of reads, (blobs, pairs), and the
    influence of every shot on the mean of stay over the blobs.

    Only reads that lie in the same blob as the read before them count. A single misread read of
    the other blob would look like a switch out of this one, and the share of such reads changes
    with the population of the blobs. Where the parity has just switched in many shots, above all in
    the pulse, some misread reads pass all the same; they are taken out with the share `misread`.
    """
    stay, count, influence = [], [], 0.0
    for side in sides:
        before = labels[:, :-2] == side
        w = before & (labels[:, 1:-1] == side)
        n = np.maximum(w.sum(0), 1)
        left = 1 - n / np.maximum(before.sum(0), 1)  # share of the reads now in the other blob
        left = np.clip((left - misread) / (1 - 2 * misread), 0, 0.9)  # and with the other parity
        wrong = left * misread / (left * misread + (1 - left) * (1 - misread))
        same = (2.0 * (labels[:, 2:] == side) - 1) / (1 - 2 * wrong)
        stay.append((same * w).sum(0) / n)
        count.append(n)
        influence = influence + (same - stay[-1]) * w / n / len(sides)
    return np.array(stay), np.array(count), influence


def excess_integral(t_us, a, b):
    """Integral of u from 0 to t (us), u(0) = 1; a, b in 1/s."""
    t, a = np.asarray(t_us, float) * 1e-6, max(a, 1e-3)
    e = -np.expm1(-a * t) / a
    return 1e6 * (np.log1p(b * e) / b if b > 1e-3 else e)


def _back_to_the_pulse(t_us, a, b=0.0):
    """u(0) / u(t), when b is the recombination rate at t; inf when no density at 0 is high enough."""
    grown = np.expm1(1e-6 * a * t_us)
    left = 1 - b * grown / a
    return (1 + grown) / left if left > 0 else np.inf


def _interval(t_us, a, b=0.0):
    return np.diff(excess_integral(t_us, a, b)) * 1e-6


def _blob_places(z, labels, pooled=False):
    """(count, mean, variance, spread of squares) of both blobs for every read but the first and the
    last, or for all of them together (pooled). variance: (blob, along / across the line, read);
    spread of squares: <y^4> / <y^2>^2 - 1 across the line, 2 for Gaussian noise.

    A read counts for the blob in which the reads before and after it lie: its own label would cut
    the cloud. In a share `away` of them the parity has switched and come back; that pulls the two
    blobs together and is taken out, with the flips counted in the same reads.
    """
    reads = labels[:, :-2], labels[:, 1:-1], labels[:, 2:], z[:, 1:-1]
    before, here, after, z = (x.reshape(-1, 1) for x in reads) if pooled else reads

    def flips(first, second, side):
        there = first == side
        return (there & (second != side)).sum(0) / np.maximum(there.sum(0), 1)

    count, mean, variance, squares, away = [], [], [], [], []
    for side in (0, 1):
        w = (before == side) & (after == side)
        count.append(w.sum(0))
        n = np.maximum(count[-1], 2)
        mean.append((z * w).sum(0) / n)
        d = (z - mean[-1]) * w
        variance.append(np.stack([(d.real**2).sum(0), (d.imag**2).sum(0)]) / (n - 1))
        squares.append((d.imag**4).sum(0) / n / np.maximum(variance[-1][1], 1e-12) ** 2 - 1)
        out, back = flips(before, here, side), flips(here, after, 1 - side)
        away.append(out * back / (out * back + (1 - out) * (1 - flips(here, after, side)) + 1e-12))
    mean = np.array(mean)
    distance = (mean[1] - mean[0]) / (1 - away[0] - away[1])
    mean = mean + distance * np.array([-away[0], away[1]])
    return np.array(count), mean, np.array(variance), np.array(squares)


def disturbed_reads(z, z_zero, labels, labels_zero):
    """(number of reads after the pulse to leave out, {what is disturbed: change per read}).

    The reads start with the last one before the pulse. A tail of the pulse in the resonator or in
    the amplifier, or a qubit in level 1, moves both blobs ("shift"), brings them closer
    ("distance", 1 = the steady one) or widens them ("noise", relative width); "one blob" when only the
    blobs by themselves show it, as with few reads in the other one. Less distance and more width make
    misread blobs, which would pass for switching. Compared with the steady arm; means over 1, 4 and
    16 reads, so that a small but lasting change is found as well. The end of a tail lies below what
    this test sees and is still enough to look like an excess: half as many reads again are left out,
    and what is left of it is taken out of the persistence with "misread", the additional share of
    misread reads that distance and width give, to first order, and "misread_var", its variance.

    At unequal rates the rare blob holds few reads. Their own scatter gives no error that holds at
    small probabilities, so it can only raise the one of the steady arm; and a blob with fewer than
    _MIN_READS reads says nothing at that delay.
    """
    count, place, variance, _ = _blob_places(z, labels)
    total, steady, usual, squares = _blob_places(z_zero, labels_zero, pooled=True)
    seen = count >= _MIN_READS
    gap = steady[1, 0] - steady[0, 0]
    moved = np.where(seen, place - steady, 0)
    var = np.maximum(variance, usual) / np.maximum(count, 1)[:, None] + usual / total[:, None]
    var = np.where(seen[:, None], var, 0)  # (blob, quadrature, read)
    weight = np.where(seen, count, 0) / np.maximum(np.where(seen, count, 0).sum(0), 1)
    wider = np.sum(weight * (variance[:, 1] / usual[:, 1] - 1), 0)
    wider_var = np.sum(weight**2 * squares * (1 / np.maximum(count, 1) + 1 / total), 0)
    changes = {
        "shift": (moved.mean(0), var.sum(0) / 4),
        "distance": (moved[1] - moved[0], var.sum(0)),
        "noise": (wider, wider_var),
        "one blob": (moved, var),  # the rare blob must not hide what the other one shows
    }
    n = len(wider)
    limit = P_DISTURBED / (len(changes) * len(_SPANS) * n)
    bad = {}
    for name, (value, variance) in changes.items():
        if name == "noise":
            parts = [(value, variance)]
        elif name == "one blob":
            parts = [
                (x, v) for k in (0, 1) for x, v in zip((value[k].real, value[k].imag), variance[k])
            ]
        else:
            parts = [(value.real, variance[0]), (value.imag, variance[1])]
        bad[name] = np.zeros(n + 1, bool)
        for span in (k for k in _SPANS if k <= n):
            window = np.ones(span)
            stat = sum(np.convolve(x, window, "valid") ** 2
                       / np.maximum(np.convolve(v, window, "valid"), 1e-12)
                       for x, v in parts)  # fmt: skip
            bad[name][: len(stat)] |= chi2.sf(stat, len(parts)) < limit
    any_bad = np.any(list(bad.values()), axis=0)
    skip = 0
    while any_bad[skip : skip + 2].any():  # two good starts in a row end it
        skip += 1
    names = [name for name, flags in bad.items() if flags[:skip].any()]
    names = [name for name in names if name != "one blob"] or names
    # a blob at h sigma from the middle: d(misread) = density(h) x (approach + h x relative width)
    h = gap.real / 2
    lost = -changes["distance"][0].real / 2 + h * wider / 2
    size = {
        "misread": norm.pdf(h) * lost,
        "misread_var": norm.pdf(h) ** 2 * (changes["distance"][1][0] + h**2 * wider_var) / 4,
        "shift": np.abs(changes["shift"][0]),
        "distance": (changes["distance"][0] / gap).real + 1,
        "noise": np.sqrt(np.maximum(1 + wider, 0)),
    }
    return skip + (skip + 1) // 2, names, size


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


def misread_share(labels, contrast):
    """Share of the reads found in the wrong blob, from the correlation that is missing at zero
    distance: 1 - contrast = misread (1 - misread) / (variance of the labels)."""
    missing = 4 * (1 - min(contrast, 1.0)) * labels.var()
    return 0.5 * (1 - np.sqrt(max(1 - missing, 0.0)))


def directions(labels, misread, rate, rate_err):
    """(rates, errors) of the steady switching out of blob 0 and out of blob 1, from their mean and
    from the population of the blobs, corrected for misread reads."""
    shots = (labels.mean(1) - misread) / (1 - 2 * misread)
    upper, error = np.clip(shots.mean(), 1e-6, 1 - 1e-6), shots.std() / np.sqrt(len(shots))
    share = np.array([upper, 1 - upper])
    return 2 * rate * share, 2 * np.hypot(rate_err * share, rate * error)


def memory_ratio(first, on, zero):
    """(ratio, error) of the parity memory with the pulse to that without: correlation of the reads
    `first` = (on, zero) before the pulse with the later reads `on` and `zero`, (shots, reads)."""
    p = []
    for before, later in zip(first, (on, zero)):
        before = np.repeat(before[:, None].astype(float), later.shape[1], axis=1)
        value, influence = persistence(before, later.astype(float))
        p.append((value.mean(), np.sqrt(np.sum(influence.mean(1) ** 2))))
    ratio = p[0][0] / p[1][0]
    return float(ratio), float(np.hypot(p[0][1], ratio * p[1][1]) / abs(p[1][0]))


class _Pairs:
    """Pairs of consecutive reads of one arm next to those of the arm without a pulse.

    t_us: the reads, without the one in front of the first pair; amplitudes and b refer to the first
    of them. A pair of reads flips in few shots, so a variance estimated pair by pair would give the largest weight to the pairs that
    happened to flip least: it is taken from the persistence of the model instead, blob by blob,
    because the rarer blob has fewer reads and the larger rate. A misread read enters one pair only,
    so the pairs are independent. more: additional share of misread reads and its variance at the
    later read of every pair, from the measured places of the blobs.
    """

    def __init__(self, arm, zero, t_us, misread=0.0, sides=(0, 1), more=(0.0, 0.0)):
        self.t = t_us - t_us[0]
        stay, self.count, _ = staying(arm, misread, sides)
        stay = stay + 2 * more[0]
        self.extra = 4 * more[1] * np.ones(len(self.t) - 1)
        self.p = stay.mean(0)
        # the arm without a pulse is steady: one persistence for all of its pairs. An arm in which
        # no read changes counts as one with a single flip
        steady, _, influence = staying(zero, misread, sides)
        one_flip = 2 / influence.size
        self.steady = np.minimum(steady.mean(1, keepdims=True), 1 - one_flip)  # (blobs, 1)
        self.p0 = float(self.steady.mean())
        self.p0_err = max(float(np.sqrt(np.sum(influence.mean(1) ** 2))), one_flip)
        # how the excess flips divide between the blobs
        more = np.sum((self.steady - stay) * self.count, 1, keepdims=True)
        more = np.maximum(more / self.count.sum(1, keepdims=True), 1e-9)
        self.split = more / more.mean()
        self.weigh(self.p0)

    def errors(self, p_model):
        """Standard errors of p when the persistence is p_model."""
        stay = self.steady - self.split * np.maximum(self.p0 - p_model, 0)
        variance = (1 - np.clip(stay, -1, self.steady) ** 2) / self.count
        return np.sqrt(np.sum(variance, 0) / len(self.count) ** 2 + self.extra)

    def weigh(self, p_model):
        """Set the errors for the persistence p_model."""
        self.error = self.errors(p_model)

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
        flip = (1 - self.steady) / 2
        drawn = rng.binomial(self.count, flip, (4000, *self.count.shape))
        noise = np.mean(-2 * (drawn - self.count * flip) / self.count, axis=1)
        z = (noise @ filters.T + rng.normal(size=(len(noise), 1)) * w0) / err
        if self.extra.any():
            z = z + (rng.normal(size=noise.shape) * np.sqrt(self.extra)) @ filters.T / err
        return float(np.quantile(z.max(1), 1 - P_FALSE))


def _fit(pairs, amplitude, a, recombination, rounds=0):
    """Least squares over p0, ln A, ln a (and ln b): (parameters, covariance, chi square,
    residuals). `rounds` times the weights are set from the fitted model. The variance of ln a is
    infinite when the fit ends at the edge of its range: the record does not resolve the rate."""
    span = pairs.t[-1] - pairs.t[0]
    step = np.diff(pairs.t).min()
    low, high = np.log(0.05e6 / span), np.log(5e6 / step)
    start = [pairs.p0, np.log(np.clip(amplitude, 1.0, 1e7)), np.clip(np.log(a), low, high)]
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
            [start[0], start[1] + 1, max(start[2] - 2, low), min(start[2] + 1, upper[3])],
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
    if min(best.x[2] - low, high - best.x[2]) < 0.1:
        cov[2, 2] = np.inf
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


def _across_the_pulse(labels, n_pre, skip, out):
    """Extra switches between the last read before the pulse and the first one that is used, from
    the parity memory: number (mean of the two directions), 95 % interval, and is it seen."""
    before = {arm: labels[arm][:, n_pre - 1] for arm in ARMS}
    first = {arm: labels[arm][:, n_pre + skip, None] for arm in ARMS}
    for arm, name in (("on", "pulse"), ("far", "far_pulse")):
        ratio, err = memory_ratio((before[arm], before["zero"]), first[arm], first["zero"])
        ends = np.array([ratio, ratio + 1.96 * err, ratio - 1.96 * err])
        number = -0.5 * np.log(np.clip(ends, 1e-300, None))
        number[ends <= 0] = np.inf
        out[f"{name}_switches"], out[f"{name}_lo"], out[f"{name}_hi"] = number
        out[f"{name}_seen"] = bool(1 - ratio > norm.isf(P_CHECK) * err)
        if arm == "on":
            out["memory_across"], out["memory_across_err"] = ratio, err


def analyze_parity_recovery(iq, t_us, n_pre, seed=0):
    """Recovery of the parity switching rate after the pulse.

    iq: {arm: complex (shots, reads)} for the ARMS; t_us: read centers from the end of the pulse,
    the first n_pre of them before the pulse. Returns a flat dict of numbers, arrays and text; `ok`
    False with a `reason` when no number should be used. verdict: "none" (no extra switches at all),
    "pulse" (only before the first read used), "single", "recombination", "undecided" (an excess
    after it that recovers with a_hz), "unequal" (another recovery out of each blob) or "unclear"
    (an excess, or a loss of memory, that the model does not describe: `reason`).
    """
    t_us = np.asarray(t_us, float)
    t = t_us[n_pre:]
    rng = np.random.default_rng(seed)
    nan = np.nan
    out = {"ok": False, "reason": "", "detected": False, "warnings": "", "verdict": "unclear"}
    out.update(dict.fromkeys((*FITTED, "delta_chi2", "fit_p", "far_z", "far_ratio"), nan))
    blobwise = ("a_blob_hz", "a_blob_err_hz", "first_blob_hz", "first_blob_err_hz")
    out.update((key, np.full(2, nan)) for key in blobwise)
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
    rate0, rate0_err, contrast = background(labels["zero"][:, n_pre:], np.diff(t).mean())
    misread = misread_share(labels["zero"][:, n_pre:], contrast)
    steady, steady_err = directions(labels["zero"], misread, rate0, rate0_err)
    from_last = np.s_[:, n_pre - 1 :]
    checked = {
        arm: disturbed_reads(z[arm][from_last], z["zero"][from_last],
                             labels[arm][from_last], labels["zero"][from_last])
        for arm in ("far", "on")
    }  # fmt: skip
    skip = min(max(checked[arm][0] for arm in checked), len(t))
    names = sorted({name for arm in checked for name in checked[arm][1]})
    out.update(
        separation_sigma=separation,
        blobs_i=centers.real,
        blobs_q=centers.imag,
        n_shots=len(iq["on"]),
        n_skipped=skip,
        disturbed=", ".join(names),
        shift_sigma=checked["on"][2]["shift"],
        distance_ratio=checked["on"][2]["distance"],
        noise_ratio=checked["on"][2]["noise"],
        t_us=t,
        background_hz=rate0,
        background_err_hz=rate0_err,
        background_blob_hz=steady,
        background_blob_err_hz=steady_err,
        contrast=contrast,
        misread=misread,
        resolution_us=float(np.diff(t).mean()),
    )
    if len(t) - skip < 6:
        out["reason"] = (
            f"the pulse disturbs the first {skip} of {len(t)} reads ({out['disturbed']}): too few "
            "are left"
        )
        return out
    warnings, wrong = [], []
    # the last read before the pulse, then the reads that are used
    used = {arm: np.delete(x, np.s_[n_pre : n_pre + skip], axis=1)[:, n_pre - 1 :]
            for arm, x in labels.items()}  # fmt: skip
    more = {}  # what is left of a disturbance, seen or not; the last read is not checked for one
    for arm in ("on", "far"):
        size = checked[arm][2]
        more[arm] = [np.append(size[key], 0)[skip + 1 :] for key in ("misread", "misread_var")]
    on, far = (
        _Pairs(used[arm], used["zero"], t[skip:], misread, more=more[arm]) for arm in ("on", "far")
    )
    if not on.p0 > 5 * on.p0_err:
        out["reason"] = "one read does not tell the next: no parity that lasts from read to read"
        return out
    out["first_used_us"] = float(t[skip])
    _across_the_pulse(labels, n_pre, skip, out)

    # excess per interval, for the plot
    width = np.diff(on.t) * 1e-6
    with np.errstate(divide="ignore", invalid="ignore"):
        out["excess_hz"] = -np.log(on.p / on.p0) / (2 * width)
        out["excess_err_hz"] = on.errors(on.p) / np.abs(on.p) / (2 * width)
        out["far_excess_hz"] = -np.log(far.p / far.p0) / (2 * width)
    out["t_mid_us"] = t[skip] + 0.5 * (on.t[1:] + on.t[:-1])
    out["fit_excess_hz"] = np.full(len(width), nan)

    rates = np.geomspace(1e6 / on.t[-1], 1e6 / np.diff(on.t).mean(), N_RATES)
    amplitude, err = on.amplitude(rates)
    threshold = on.threshold(rates, rng)
    best = int(np.argmax(amplitude / err))
    out.update(
        ok=True,
        search_rates_hz=rates,
        limit_hz=np.maximum(amplitude, 0) + norm.ppf(0.95) * err,  # 95 %, at the first read used
        z_max=float((amplitude / err)[best]),
        z_threshold=threshold,
        detected=bool((amplitude / err)[best] > threshold),
    )
    out["limit_switches"] = float(np.max(out["limit_hz"] / rates))  # from the first read used on
    lost = lost_err = 0.0
    if out["detected"]:
        lost, lost_err = _fit_the_excess(out, on, far, amplitude[best], rates[best], wrong)
        blobs = [
            _Pairs(used["on"], used["zero"], t[skip:], misread, (k,), more["on"]) for k in (0, 1)
        ]
        _blob_by_blob(out, blobs, amplitude[best], rates[best], rng, warnings)
        if out["a_hz"] > 0 and t_us[-1] - t_us[0] < 2e6 / out["a_hz"]:
            warnings.append("the reads end within two recovery times: more reads and relax_delay")
        if skip and out["z_max"] < threshold + NEAR:
            warnings.append(
                "reads were left out, and the excess is near the threshold: what is left of the "
                "disturbance can look like it, repeat the run"
            )
    else:
        out["verdict"] = "pulse" if out["pulse_seen"] else "none"

    # A parity that has switched stays switched; a level-1 population falls back. So the memory of the
    # last read before the pulse in the last quarter of the record has to be that in the first read
    # used, less the switches found since.
    late = slice(-max(len(t) // 4, 1), None)
    first = (labels["on"][:, n_pre - 1], labels["zero"][:, n_pre - 1])
    seen, seen_err = memory_ratio(first, labels["on"][:, late], labels["zero"][:, late])
    left = np.exp(-2 * lost)
    expected = out["memory_across"] * left
    spread = np.sqrt(
        seen_err**2 + (left * out["memory_across_err"]) ** 2 + (2 * expected * lost_err) ** 2
    )
    out.update(memory_seen=seen, memory_seen_err=seen_err, memory_expected=float(expected))
    if abs(seen - expected) > norm.isf(P_CHECK / 2) * spread:
        what = (
            "the reads fall back to the blob from before the pulse: level 1, not parity"
            if seen > expected
            else "the parity switches more often after the pulse than the excess found explains"
        )
        wrong.append(f"{what} (memory {seen:.2f} +/- {spread:.2f}, {expected:.2f} expected)")
    elif out["verdict"] == "pulse" and 1 - seen < 2 * seen_err:
        warnings.append(
            "level 1 is not excluded: whether the late reads fell back to the blob from before the pulse "
            f"cannot be told (memory {seen:.3f} +/- {seen_err:.3f}, {expected:.3f} for switches, 1 for level 1)"
        )
    if out["far_z"] > norm.isf(P_CHECK) or out["far_pulse_seen"]:
        warnings.append("the far-detuned pulse switches the parity too: not selective in frequency")
    if wrong:
        out["verdict"], out["reason"] = "unclear", "; ".join(wrong)
        out.update(dict.fromkeys(FITTED, nan))
    out["warnings"] = "; ".join(warnings)
    return out


def _fit_the_excess(out, on, far, amplitude, a, wrong):
    """The two forms of the recovery, fitted to both blobs together. Returns the extra switches
    after the first read used and their error."""
    # the two forms are compared under one set of weights, that of the more general one
    both = _fit(on, amplitude, a, recombination=True, rounds=3)
    single = _fit(on, amplitude, a, recombination=False)
    out["delta_chi2"] = single[2] - both[2]
    b_max = _highest_b(both, min(single[2], both[2]))
    recombines = out["delta_chi2"] > chi2.isf(2 * P_FALSE, 1)  # b >= 0: half a chi square
    x, cov, chi2_min = (both if recombines else single)[:3]
    a, height = np.exp(x[2]), np.exp(x[1])
    b = float(np.exp(x[3])) if recombines else 0.0
    t1 = out["first_used_us"]
    back = _back_to_the_pulse(t1, a, b)
    # d ln(amplitude at the end of the pulse) / d(p0, ln A, ln a, ln b)
    slope = np.array([0, 1.0, 0, 0])[: len(x)]
    for k in range(2, len(x)):
        moved = np.array(x)
        moved[k] += 1e-4
        there = _back_to_the_pulse(t1, np.exp(moved[2]), np.exp(moved[3]) if recombines else 0.0)
        slope[k] = np.log(there / back) / 1e-4 if np.isfinite(there / back) else np.nan
    b_max *= _back_to_the_pulse(t1, a, b_max) if np.isfinite(b_max) else 1.0
    out.update(
        verdict="recombination" if recombines else "single" if b_max < a else "undecided",
        a_hz=float(a),
        a_err_hz=float(a * np.sqrt(cov[2, 2])),
        first_hz=float(height),
        first_err_hz=float(height * np.sqrt(cov[1, 1])),
        amplitude_hz=float(height * back),
        amplitude_err_hz=float(height * back * np.sqrt(slope @ np.nan_to_num(cov) @ slope)),
        b_hz=b * back,
        b_max_hz=float(b_max),
        fit_p=float(chi2.sf(chi2_min, len(on.p) - 2 - recombines)),
        fit_excess_hz=height * _interval(on.t, a, b) / (np.diff(on.t) * 1e-6),
    )
    if out["fit_p"] < P_CHECK:
        wrong.append(f"neither form of the recovery fits (p = {out['fit_p']:.1g})")
    if not cov[2, 2] < 1:  # an error as large as the rate, or a fit at the edge of its range
        wrong.append(
            f"an excess is seen, but its recovery is not resolved: the best fit, {a:.2g} /s, has an "
            "error at least as large"
        )

    # the far-detuned pulse: same search at the rate just found
    far_a, far_err = (float(v[0]) for v in far.amplitude([a]))
    out["far_z"], out["far_ratio"] = far_a / far_err, far_a / height
    lost = height * excess_integral(on.t[-1], a, b) * 1e-6
    return lost, lost * min(np.sqrt(max(cov[1, 1] + cov[2, 2] - 2 * cov[1, 2], 0.0)), 1.0)


def _blob_by_blob(out, blobs, amplitude, a, rng, warnings):
    """The excess out of each blob alone. A hidden state next to one blob delays the switches out of
    it. A blob without an excess of its own has no recovery rate to compare."""
    ln_a, ln_err = np.full(2, np.nan), np.full(2, np.nan)
    for side, pairs in enumerate(blobs):
        here, err = pairs.amplitude([a])
        out["first_blob_hz"][side], out["first_blob_err_hz"][side] = here[0], err[0]
        if here[0] / err[0] < pairs.threshold(np.array([a]), rng):
            continue
        x, cov, *_ = _fit(pairs, amplitude, a, recombination=False, rounds=3)
        if cov[2, 2] < 1:
            ln_a[side], ln_err[side] = x[2], np.sqrt(cov[2, 2])
            out["first_blob_hz"][side] = np.exp(x[1])
            out["first_blob_err_hz"][side] = np.exp(x[1]) * np.sqrt(cov[1, 1])
    out["a_blob_hz"], out["a_blob_err_hz"] = np.exp(ln_a), np.exp(ln_a) * ln_err
    if abs(ln_a[1] - ln_a[0]) > norm.isf(P_UNEQUAL / 2) * np.hypot(*ln_err):
        out["verdict"] = "unequal"
        out.update(dict.fromkeys(FITTED, np.nan))
        warnings.append(
            "the two blobs give different recoveries: a hidden state next to one of them; "
            "the rate out of the other blob is that of the parity"
        )
