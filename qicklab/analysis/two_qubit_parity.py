"""Parity switches that two qubits make together, from undriven reads of both taken in turn.

Per record: a two-state hidden Markov model decodes each qubit, reads at which the points of the two
qubits leave their blobs together with a common glitch are cut out, and the switches of one qubit
are looked up around those of the other. What would happen by chance comes from the same record with
one qubit shifted in time by 0.1 to 3 s, so a slow drift of the rates cancels. A simulated twin of
every record, with a known number of shared switches, gives the detection efficiency.

A second estimate, without any threshold, uses the products x(t) x(t + w) of the raw reads. Episodes
(clusters of switches) are compared in the same way as single switches.

Times in us, rates per second. Formulas, assumptions and precision:
docs/experiments/two_qubit_parity.md.
"""

import numpy as np
from scipy import stats

from qicklab.analysis.hidden_parity import Record

MIN_SEPARATION = 2.5  # noise sigma between the blobs; records with less in one qubit are left out
WARN_SEPARATION = 3.0
SHIFT_STEP_US = 1e5  # the time shifts are +-1 ... +-SHIFTS steps
SHIFTS = 30
WINDOW_MAX_US = 2e4
N_WINDOWS = 14
EPISODE_WINDOW_US = 1e4  # two episodes coincide when at most this lies between them
CLUSTER_SIZES = (4, 6, 8, 12, 16, 24, 32, 48, 64)  # switches in a row tested for an episode
MIN_RECORD_S = 4 * SHIFTS * SHIFT_STEP_US * 1e-6  # three quarters of a record stay in every shift

_CORE, _MARGIN = 1000, 50  # reads per segment of the smoother, and the overlap on either side
_BLOB_READS = 50_000  # reads, spread over the record, that locate the blobs
_MODEL_READS = 200_000  # reads that refine them and give the first rates
_VETO_SPANS = (1, 4, 16, 64)  # reads averaged to look for a glitch
_VETO_P = 1e-6  # chance that one such average of good reads is cut
_VETO_PAD = 5  # reads cut on either side
_RETURN = 3  # reads: a common excursion that ends this soon is a glitch
_BLOCK = 16384  # reads over which the slow motion of the blobs is subtracted
_LAG_BINS = 25  # reads on either side in the histogram of time differences
_CORR_BLOCK_US = 5e5  # block of the flip correlation: rates may drift from block to block
_TWIN_READS = 250_000


# ------------------------------------------------------------------------- one qubit
def _smooth(u, mu, sigma, a, b):
    """Forward-backward pass of the two-state chain, segments side by side.

    a, b: chance per read of 0 -> 1 and 1 -> 0. Returns (P(state 1) per read, expected numbers of
    switches 0 -> 1 and 1 -> 0, time in state 0 and 1 in reads).
    """
    n = len(u)
    llr = (u * (mu[1] - mu[0]) - 0.5 * (mu[1] ** 2 - mu[0] ** 2)) / sigma**2
    ratio = np.exp(np.clip(llr, -60, 60))
    starts = np.arange(0, n, _CORE) - _MARGIN
    rows = starts[None, :] + np.arange(_CORE + 2 * _MARGIN)[:, None]
    r = ratio[np.clip(rows, 0, n - 1)]
    f, x = np.empty_like(r), np.empty_like(r)
    p = np.full(r.shape[1], a / (a + b))
    for k in range(len(r)):
        up = p * r[k]
        f[k] = p = up / (up + 1 - p)
        p = p * (1 - b) + (1 - p) * a
    q = np.full(r.shape[1], 0.5)
    post = np.empty_like(r)
    for k in range(len(r) - 1, -1, -1):
        up = f[k] * q
        post[k] = up / (up + (1 - f[k]) * (1 - q))
        up = q * r[k]
        x[k] = up = up / (up + 1 - q)
        one, zero = up * (1 - b) + (1 - up) * b, up * a + (1 - up) * (1 - a)
        q = one / (one + zero)
    now, after = f[_MARGIN - 1 : -_MARGIN - 1], x[_MARGIN:-_MARGIN]
    w01, w10 = (1 - now) * a * after, now * b * (1 - after)
    stay = (1 - now) * (1 - a) * (1 - after) + now * (1 - b) * after
    total = w01 + w10 + stay
    inside = rows[_MARGIN:-_MARGIN] < n
    p1 = post[_MARGIN:-_MARGIN].T.ravel()[:n]
    return p1, (w01 / total)[inside].sum(), (w10 / total)[inside].sum(), n - p1.sum(), p1.sum()


def decode(z, read_us, period_us):
    """One record of one qubit, complex reads -> dict.

    state (0 / 1 per read), u and v (position along and across the line between the blobs, in noise
    sigma, u = 0 halfway), mu, sigma, separation (sigma), rate_hz (switches per second, whatever
    their direction). Raises ValueError when the cloud has one blob.
    """
    thin = max(1, len(z) // _BLOB_READS)
    rec = Record(z.real[::thin], z.imag[::thin], read_us, period_us)
    w = (np.stack([z.real, z.imag], axis=-1) - rec.center) @ rec.to_sigma.T
    u, v = (w - rec.start_blobs.mean(0)).T
    half = 0.5 * float(np.diff(rec.start_blobs[:, 0])[0])
    mu, sigma, a, b = np.array([-half, half]), 1.0, 0.01, 0.01
    part = u[:_MODEL_READS]
    for _ in range(30):
        p1, n01, n10, t0, t1 = _smooth(part, mu, sigma, a, b)
        good = np.abs(part) < abs(half) + 4  # a glitch must not move the blobs
        weight = np.stack([1 - p1, p1]) * good
        mu = weight @ part / weight.sum(1)
        sigma = float(np.sqrt((weight * (part - mu[:, None]) ** 2).sum() / weight.sum()))
        before, a, b = a + b, (n01 + 0.5) / (t0 + 1), (n10 + 0.5) / (t1 + 1)
        if abs(a + b - before) < 0.003 * before:
            break
    p1, n01, n10, t0, t1 = _smooth(u, mu, sigma, a, b)
    a, b = n01 / t0, n10 / t1
    total = -np.log(max(1 - a - b, 1e-6)) / (period_us * 1e-6)  # the two rates together
    return {
        "state": (p1 > 0.5).astype(np.int8),
        "u": u - mu.mean(),
        "v": v,
        "mu": mu - mu.mean(),
        "sigma": sigma,
        "separation": float(abs(mu[1] - mu[0]) / sigma),
        "rate_hz": float(2 * total * a * b / (a + b) ** 2),
    }


# ------------------------------------------------------------------------- glitches
def undo_common_returns(traces):
    """Take back the excursions to the other blob, of at most 3 reads, that both qubits make together.

    A switch that both make at the same moment lasts; a glitch of a read or two that pushes both
    points toward the other blob is over at once. Returns their number.
    """
    dwells = []
    for t in traces:
        k = np.flatnonzero(np.diff(t["state"])) + 1
        short = np.diff(k) <= _RETURN
        dwells.append((k[:-1][short], k[1:][short]))
    (a0, a1), (b0, b1) = dwells
    if not len(b0):
        return 0
    j = np.minimum(np.searchsorted(b0, a0 - 1), len(b0) - 1)
    same = np.flatnonzero((np.abs(a0 - b0[j]) <= 1) & (np.abs(a1 - b1[j]) <= 1))
    number, end = 0, -1
    for i in same:
        if a0[i] <= end:  # the stay between two excursions is not one
            continue
        for t, first, last in ((traces[0], a0[i], a1[i]), (traces[1], b0[j[i]], b1[j[i]])):
            t["state"][first:last] = 1 - t["state"][first:last]
        number, end = number + 1, max(a1[i], b1[j[i]])
    return number


def glitch_mask(traces, between=True):
    """Reads at which the points of the two qubits leave their blobs: True = cut out.

    Off the line between the blobs, or beyond their outer sides, in one read; or away from the blob
    of the decoded state in the mean of 4, 16 or 64 reads. A switch in the middle of a read lies on
    the line and does not count. between=False: only what lies off the line, or beyond a blob. The
    points of a burst that switches too fast for the reads lie between the blobs, like those of a
    glitch, so episodes are looked for with this mask.
    """
    n = len(traces[0]["u"])
    edges = np.arange(0, n, _BLOCK)
    sizes = np.diff(np.append(edges, n))

    def steady(x):
        return x - np.repeat(np.add.reduceat(x, edges) / sizes, sizes)

    across = [steady(t["v"]) for t in traces]
    along = [steady(t["u"] - t["mu"][t["state"]]) / t["sigma"] for t in traces]
    beyond = [np.maximum(np.abs(t["u"]) - np.abs(t["mu"]).max(), 0) / t["sigma"] for t in traces]
    limit = stats.chi2.isf(_VETO_P, 2 * len(traces))
    bad = np.zeros(n, bool)
    for span in _VETO_SPANS:
        chi2 = 0.0
        for x in across + (beyond if span == 1 else along if between else []):
            # what a shorter mean has found does not count again in a longer one
            c = np.concatenate([[0.0], np.cumsum(np.where(bad, 0.0, x))])
            chi2 = chi2 + (c[span:] - c[:-span]) ** 2 / span
        for k in np.flatnonzero(chi2 > limit):
            bad[max(0, k - _VETO_PAD) : k + span + _VETO_PAD] = True
    return bad


def _runs(mask):
    """(first, one past the last) index of every run of True."""
    step = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return np.flatnonzero(step == 1), np.flatnonzero(step == -1)


# ------------------------------------------------------------------------- coincidences
def _nearest(t, points):
    """Signed time from each t to the nearest of the sorted points (inf without points)."""
    p = np.concatenate([[-np.inf], points, [np.inf]])
    k = np.searchsorted(p, t)
    before, after = t - p[k - 1], p[k] - t
    return np.where(after < before, after, -before)


def _room(t, blank):
    """Time from each t to the nearest cut or to the end of the record; negative inside a cut."""
    begins, ends = blank
    k = np.searchsorted(ends, t)  # the first cut that ends after t
    return np.minimum(t - ends[k - 1], begins[k] - t)


def count(t, other, blank, windows, shifts):
    """(valid, hits, sum of the time differences of the hits), each (shifts, windows).

    For every shift the switches t are moved by it. One is valid for a window when all of the window
    lies in uncut time, and a hit when the nearest switch of the other qubit lies inside.
    """
    out = np.zeros((3, len(shifts), len(windows)))
    for j, shift in enumerate(shifts):
        room, d = _room(t + shift, blank), _nearest(t + shift, other)
        for m, w in enumerate(windows):
            ok = room >= w
            hit = ok & (np.abs(d) <= w)
            out[:, j, m] = ok.sum(), hit.sum(), d[hit].sum()
    return out


def excess_share(valid, hits):
    """Share h of the switches with a true partner, from the counts (shifts, windows).

    Row 0 is the unshifted record. p = h + (1 - h) p0: a switch without a true partner still meets
    one by chance, p0, as in the shifted records. Returns a dict of arrays over the windows: h, lo, hi
    (95 % interval, exact for small counts), noise (standard error of h if nothing is shared), chance
    (p0). Neighboring switches meet the same partner, so counts scatter more than a binomial; the
    factor (spread) is taken from the scatter over the shifts.
    """
    n, k = valid[0], hits[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        p0 = hits[1:].sum(0) / valid[1:].sum(0)
        variance = np.maximum(valid[1:], 1) * p0 * (1 - p0)
        chi2 = np.sum((hits[1:] - valid[1:] * p0) ** 2 / variance, 0)
        spread = np.nan_to_num(chi2 / (len(valid) - 2) * len(valid) / (len(valid) - 1), nan=1.0)
        spread = np.maximum(spread, 1.0)
        lo = np.where(k > 0, stats.beta.ppf(0.025, k / spread, (n - k) / spread + 1), 0.0)
        hi = np.where(k < n, stats.beta.ppf(0.975, k / spread + 1, (n - k) / spread), 1.0)
        noise = np.sqrt(spread * p0 * (1 - p0) / n + 1 / n**2) / (1 - p0)
        h, lo, hi = ((p - p0) / (1 - p0) for p in (k / n, lo, hi))
    return {"h": h, "lo": np.maximum(lo, 0), "hi": np.maximum(hi, 0), "noise": noise, "chance": p0}


# ------------------------------------------------------------------------- episodes
def find_episodes(t, record_us):
    """(starts, ends) of the clusters of switches that a steady rate does not give.

    For 4 to 64 switches in a row, the time they take is compared with the rate in the 2 s around
    them. The threshold on the log-likelihood ratio allows less than one false cluster per hour. Of
    clusters that overlap the clearest one stays; what lies within EPISODE_WINDOW_US is one episode.
    """
    if len(t) < CLUSTER_SIZES[0]:
        return np.empty(0), np.empty(0)
    lo, hi = np.maximum(t - 1e6, 0), np.minimum(t + 1e6, record_us)
    rate = (np.searchsorted(t, hi) - np.searchsorted(t, lo)) / (hi - lo)
    threshold = np.log(3600e6 * rate.mean() * len(CLUSTER_SIZES))
    clusters = []
    for k in np.array(CLUSTER_SIZES) - 1:
        expected = rate[:-k] * (t[k:] - t[:-k])
        excess = np.where(expected < k, k * np.log(k / expected) - k + expected, 0.0)
        clusters += [(-excess[i], i, i + k) for i in np.flatnonzero(excess > threshold)]
    taken, kept = np.zeros(len(t), bool), []
    for _, i, j in sorted(clusters):
        if not taken[i : j + 1].any():
            taken[i : j + 1] = True
            kept.append((t[i], t[j]))
    if not kept:
        return np.empty(0), np.empty(0)
    begin, end = np.array(sorted(kept)).T
    apart = begin[1:] - end[:-1] > EPISODE_WINDOW_US
    return begin[np.append(True, apart)], end[np.append(apart, True)]


def _count_episodes(mine, other, t_other, record_us, shifts):
    """(valid, hits, switches of the other qubit nearby) per shift, for the episodes of one qubit.

    Valid: the whole of it, and EPISODE_WINDOW_US on either side, inside the record.
    """
    out = np.zeros((3, len(shifts)))
    begin, end = mine
    for j, shift in enumerate(shifts):
        lo, hi = begin + shift - EPISODE_WINDOW_US, end + shift + EPISODE_WINDOW_US
        ok = (lo >= 0) & (hi <= record_us)
        lo, hi = lo[ok], hi[ok]
        # an episode of the other qubit reaches into [lo, hi]
        hit = np.searchsorted(other[0], hi) > np.searchsorted(other[1], lo)
        near = np.searchsorted(t_other, hi) - np.searchsorted(t_other, lo)
        out[:, j] = ok.sum(), hit.sum(), near.sum()
    return out


# ------------------------------------------------------------------------- without a threshold
def _flip_products(traces, live, lags, block):
    """(blocks, lags, 4): sums of 1, F_A, F_B, F_A F_B with F = x(t) x(t + lag), blobs at x = +-1."""
    x, y = (np.where(live, t["u"] / t["mu"][1], 0.0) for t in traces)
    n_blocks = (len(x) - lags[-1]) // block
    out = np.empty((n_blocks, len(lags), 4))
    for m, lag in enumerate(lags):
        size = n_blocks * block
        fa, fb = x[:size] * x[lag : lag + size], y[:size] * y[lag : lag + size]
        ok = live[:size] & live[lag : lag + size]
        for k, term in enumerate((ok, fa, fb, fa * fb)):
            out[:, m, k] = term.reshape(n_blocks, block).sum(1)
    return out


def flip_correlation(sums, lags_us):
    """Shared rate from the raw reads: ln R(w) = c + 4 s w, R = <F_A F_B> / (<F_A> <F_B>).

    The averages of F are taken block by block, so rates that drift do not enter. c takes up gain and
    read noise common to both qubits, which do not grow with w. Returns (ln R, its error, s, error of
    s); the errors come from the scatter between groups of blocks.
    """
    groups = np.array_split(np.arange(len(sums)), min(len(sums), 60))
    n, fa, fb, fab = np.moveaxis(sums, 2, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        product = np.where(n > 0, fa * fb / n, 0.0)
    both = np.array([[(fab - product)[g].sum(0), product[g].sum(0)] for g in groups])
    total = both.sum(0)

    def ln_ratio(pair):
        return np.log(np.maximum(1 + pair[0] / pair[1], 1e-3))

    leave_out = np.array([ln_ratio(total - one) for one in both])
    g = len(groups)
    cov = (g - 1) / g * (leave_out - leave_out.mean(0)).T @ (leave_out - leave_out.mean(0))
    y, design = ln_ratio(total), np.stack([np.ones(len(lags_us)), 4e-6 * np.asarray(lags_us)], 1)
    weight = np.linalg.pinv(cov, hermitian=True)
    fit = np.linalg.inv(design.T @ weight @ design)
    slope = float((fit @ design.T @ weight @ y)[1])
    return y, np.sqrt(np.diag(cov)), slope, float(np.sqrt(fit[1, 1]))


# ------------------------------------------------------------------------- the twin
def simulate(rng, n, read_us, period_us, lag_us, rates_hz, shared_hz, separations):
    """Complex reads of two qubits whose parities switch as Poisson processes, shared_hz of the
    switches at the same moment in both; the noise is 1, the reads average over the window."""
    span = n * period_us

    def moments(rate):
        return rng.uniform(0, span, rng.poisson(rate * span * 1e-6))

    both, out = moments(shared_hz), []
    for rate, separation, begin in zip(rates_hz, separations, (0.0, lag_us)):
        flips = np.sort(np.concatenate([both, moments(rate - shared_hz)]))
        edges = np.concatenate([[0.0], flips, [span + period_us]])
        value = 0.5 * separation * (-1.0) ** np.arange(len(edges) - 1)
        area = np.concatenate([[0.0], np.cumsum(value * np.diff(edges))])
        t = begin + period_us * np.arange(n)
        z = (np.interp(t + read_us, edges, area) - np.interp(t, edges, area)) / read_us
        out.append(z + rng.normal(size=n) + 1j * rng.normal(size=n))
    return out


# ------------------------------------------------------------------------- everything together
def _switches(traces, bad, period_us, lag_us):
    """Times of the switches of both qubits outside the cuts, and how many pairs the cuts removed."""
    times, cut = [], []
    for trace, offset in zip(traces, (0.0, lag_us)):
        k = np.flatnonzero(np.diff(trace["state"]))
        removed = bad[k] | bad[k + 1]
        times.append((k[~removed] + 0.5) * period_us + offset)
        cut.append((k[removed] + 0.5) * period_us + offset)
    pairs = int(np.sum(np.abs(_nearest(cut[0], np.sort(cut[1]))) <= 2 * period_us))
    return times, pairs


def _blank(bad, period_us):
    """The cuts as (begins, ends), with the time before and after the record as the first and last."""
    first, last = _runs(bad)
    begins = np.concatenate([[-np.inf], (first - 0.5) * period_us, [(len(bad) - 0.5) * period_us]])
    ends = np.concatenate([[0.0], (last + 0.5) * period_us, [np.inf]])
    return begins, ends


def _record(z_a, z_b, read_us, period_us, lag_us, windows, shifts):
    """One record: (traces, cuts, switches, cuts as times, counts, pairs in cuts, episodes, all
    switches). The last two come from the record as it is but for points off the line."""
    traces = [decode(z, read_us, period_us) for z in (z_a, z_b)]
    every, _ = _switches(traces, glitch_mask(traces, between=False), period_us, lag_us)
    found = [find_episodes(t, len(z_a) * period_us) for t in every]
    returns = undo_common_returns(traces)
    bad = glitch_mask(traces)
    times, cut_pairs = _switches(traces, bad, period_us, lag_us)
    cut_pairs += 2 * returns
    blank = _blank(bad, period_us)
    counts = np.array([count(times[q], times[1 - q], blank, windows, shifts) for q in (0, 1)])
    return traces, bad, times, blank, counts, cut_pairs, found, every


def _lag_histogram(times, blank, period_us, lag_us, shifts):
    """Switches of B against the nearest one of A, by time difference in reads; (shifts, bins).

    Both sit on the grid of the reads, so a bin holds one exact time difference.
    """
    bins = np.arange(-_LAG_BINS - 0.5, _LAG_BINS + 1)
    out = []
    for shift in shifts:
        t = times[0] + shift
        ok = _room(t, blank) >= _LAG_BINS * period_us
        out.append(np.histogram((_nearest(t[ok], times[1]) - lag_us) / period_us, bins)[0])
    return np.array(out, float)


def analyze(records, read_us, period_us, lag_us, seed=0):
    """Everything about the shared switches from the records, an iterable of (z_a, z_b).

    z: complex reads of one record without a gap; the read of B starts lag_us after that of A. Records
    are taken one by one, nothing but sums is kept. Returns a flat dict (docs page: Outputs); ok is
    False with a reason when there is no result.
    """
    rng = np.random.default_rng(seed)
    step = max(1, round(SHIFT_STEP_US / period_us)) * period_us  # shifts keep the grid of the reads
    moves = step * np.arange(1, SHIFTS + 1)
    shifts = np.concatenate([[0.0], moves, -moves])
    windows = np.geomspace(1.01 * period_us, WINDOW_MAX_US, N_WINDOWS)
    out = {"ok": False, "reason": "", "warnings": "", "windows_us": windows}
    per_record = {k: [] for k in ("separation", "rate_hz", "cut_share")}
    counts, twin, histogram = 0.0, 0.0, 0.0
    products, lags = [], None
    episodes, episode_counts = np.zeros(2), 0.0
    cut_pairs, live_s, shared_twin = 0, 0.0, 0.0

    for z_a, z_b in records:
        n = len(z_a)
        try:
            result = _record(z_a, z_b, read_us, period_us, lag_us, windows, shifts)
        except ValueError:  # one blob
            result = None
        separation = [t["separation"] for t in result[0]] if result else [np.nan, np.nan]
        per_record["separation"].append(separation)
        if not np.min(separation) >= MIN_SEPARATION:
            per_record["rate_hz"].append([np.nan, np.nan])
            per_record["cut_share"].append(np.nan)
            continue
        traces, bad, times, blank, one, pairs, found, every = result
        rates = np.array([t["rate_hz"] for t in traces])
        per_record["rate_hz"].append(rates)
        per_record["cut_share"].append(bad.mean())
        counts, cut_pairs = counts + one, cut_pairs + pairs
        live = np.sum(~bad) * period_us * 1e-6
        live_s += live
        histogram = histogram + _lag_histogram(times, blank, period_us, lag_us, shifts)

        if lags is None:  # up to the time in which the two parities change once on average
            longest = max(4, int(1e6 / rates.sum() / period_us))
            lags = np.unique(np.geomspace(1, longest, 8).round().astype(int))
        products.append(_flip_products(traces, ~bad, lags, round(_CORR_BLOCK_US / period_us)))

        episodes += [len(f[0]) for f in found]
        episode_counts = episode_counts + np.array(
            [
                _count_episodes(found[q], found[1 - q], every[1 - q], n * period_us, shifts)
                for q in (0, 1)
            ]
        )

        shared = 0.5 * rates.min()
        z_twin = simulate(
            rng, min(n, _TWIN_READS), read_us, period_us, lag_us, rates, shared, separation
        )
        twin = twin + _record(*z_twin, read_us, period_us, lag_us, windows, shifts[::3])[4]
        shared_twin += shared * live

    for key, value in per_record.items():
        out[key] = np.array(value, float)
    out["n_records_used"] = int(np.isfinite(out["cut_share"]).sum())
    out["live_s"] = live_s
    if not out["n_records_used"]:
        out["reason"] = f"no record with two blobs {MIN_SEPARATION} sigma apart in both qubits"
        return out

    used = np.isfinite(out["cut_share"])
    rate = out["rate_hz"][used].mean(0)
    out["mean_rate_hz"] = rate
    out["cut_pairs"] = cut_pairs
    _shares(out, counts, twin, rate, shared_twin / live_s)
    _order(out, histogram, period_us, lag_us)
    lags_us = lags * period_us
    ln_r, err, s, s_err = flip_correlation(np.concatenate(products), lags_us)
    out |= {"corr_lags_us": lags_us, "corr_ln_ratio": ln_r, "corr_ln_ratio_err": err}
    out |= {"corr_shared_hz": s, "corr_shared_err_hz": s_err}
    _episode_shares(out, episodes, episode_counts)
    out["ok"] = True
    out["warnings"] = "; ".join(_warnings(out))
    return out


def _shares(out, counts, twin, rate, shared_twin_hz):
    """Shares against the window, corrected with the twin, and the numbers at the best window."""
    share = [excess_share(c[0], c[1]) for c in counts]
    efficiency = []
    for c, r in zip(twin, rate):
        s = excess_share(c[0], c[1])
        # in a wide window chance hides the shared switches of the twin too: there the efficiency is
        # that of the widest window that measures it to 2 %
        good = np.maximum.accumulate(
            np.where(s["noise"] < 0.02 * shared_twin_hz / r, np.arange(N_WINDOWS), 0)
        )
        efficiency.append(s["h"][good] * r / shared_twin_hz)
    out["efficiency"] = efficiency = np.array(efficiency)
    for key in ("h", "lo", "hi", "noise"):
        out[f"share_{key}"] = np.array([s[key] for s in share]) / efficiency
    out["chance"] = np.array([s["chance"] for s in share])
    # the window is chosen by the error that is expected without sharing, not by the result
    best = int(np.nanargmin((out["share_noise"] * rate[:, None]).sum(0)))
    out["best_window_us"] = float(out["windows_us"][best])
    for key in ("h", "lo", "hi", "noise"):
        out[f"best_share_{key}"] = out[f"share_{key}"][:, best]
        out[f"shared_{key}_hz"] = float(np.mean(out[f"share_{key}"][:, best] * rate))
    out["z"] = out["shared_h_hz"] / out["shared_noise_hz"]
    out["seen"] = bool(out["z"] > 3)


def _order(out, histogram, period_us, lag_us):
    """Mean of t_B - t_A over the shared switches: 0 when they are simultaneous.

    A moment between two reads puts B into the same or the read before that of A (bins 0 and -1). Read
    noise moves either by a read in both directions, so one bin more is taken on both sides.
    """
    k = np.arange(-_LAG_BINS, _LAG_BINS + 1)
    dt = k * period_us + lag_us
    chance = histogram[1:].mean(0)
    out["lag_us"], out["lag_counts"], out["lag_chance"] = dt, histogram[0], chance
    near = np.abs(k + 0.5) <= round(out["best_window_us"] / period_us) + 0.5
    excess = (histogram[0] - chance)[near].sum()
    out["order_us"] = out["order_err_us"] = np.nan
    if out["seen"] and excess > 0:
        moment = (histogram * dt)[:, near].sum(1)
        out["order_us"] = float((moment[0] - moment[1:].mean()) / excess)
        width2 = np.sum((histogram[0] - chance)[near] * (dt[near] - out["order_us"]) ** 2)
        out["order_err_us"] = float(np.sqrt(moment[1:].var(ddof=1) + max(width2, 0)) / excess)


def _episode_shares(out, episodes, counts):
    """Episodes of each qubit, how many the other one shares, and the pairs per hour."""
    hours = out["live_s"] / 3600
    out["episodes"] = episodes
    out["episodes_per_hour"] = episodes / hours
    share = [excess_share(c[0][:, None], c[1][:, None]) for c in counts]
    out["episode_valid"], out["episode_pairs"] = counts[:, 0, 0], counts[:, 1, 0]
    for key in ("h", "lo", "hi", "chance"):
        out[f"episode_share_{key}"] = np.array([float(s[key][0]) for s in share])
    # false pairs per hour when both qubits are required to agree: chance included
    pairs = counts[:, 1, 0].max()
    out["pairs_per_hour"] = pairs / hours
    out["pairs_per_hour_lo"] = stats.chi2.ppf(0.025, 2 * pairs) / 2 / hours if pairs else 0.0
    out["pairs_per_hour_hi"] = stats.chi2.ppf(0.975, 2 * pairs + 2) / 2 / hours
    # switches of the other qubit around an episode, beyond those around the shifted episode
    near = np.where(counts[:, 0] > 0, counts[:, 2] / np.maximum(counts[:, 0], 1), np.nan)
    out["extra_switches"] = near[:, 0] - near[:, 1:].mean(1)
    out["extra_switches_err"] = near[:, 1:].std(1, ddof=1)


def _warnings(out):
    used = np.isfinite(out["cut_share"])
    low = np.nanmin(out["separation"][used], axis=0)
    for name, value in zip("AB", low):
        if value < WARN_SEPARATION:
            yield (
                f"qubit {name} came down to {value:.1f} sigma: near its node, few of its switches "
                "are seen there"
            )
    if not used.all():
        yield f"{np.sum(~used)} of {len(used)} records left out: a qubit without two blobs"
    if np.nanmean(out["cut_share"]) > 0.05:
        yield f"{100 * np.nanmean(out['cut_share']):.0f} % of the time cut out for glitches"
    gap = out["shared_h_hz"] - out["corr_shared_hz"]
    if abs(gap) > 3 * np.hypot(out["shared_noise_hz"], out["corr_shared_err_hz"]):
        yield (
            "coincidences and flip correlation disagree: bursts of switches, or a glitch that "
            "looks like a switch and returns"
        )
