"""Parity switches that two qubits make together, from undriven reads of both taken in turn.

Per record: losses of the signal are taken out, a two-state hidden Markov model decodes each qubit,
reads at which the points of the two qubits leave their blobs together with a common glitch are cut
out, and the switches of one qubit are looked up around those of the other. What would happen by
chance comes from the same record with one qubit shifted in time by 0.1 to 3 s, so a slow drift of
the rates cancels. Simulated twins of every record, with a known number of shared switches or of
common bursts, give the detection efficiencies.

A second estimate, without any threshold, uses the products x(t) x(t + w) of the raw reads. Episodes
(clusters of switches) are compared in the same way as single switches.

Times in us, rates per second. Formulas, assumptions and precision:
docs/experiments/two_qubit_parity.md.
"""

import numpy as np
from scipy import stats
from scipy.linalg import expm

from qicklab.analysis.hidden_parity import Record

MIN_SEPARATION = 2.5  # noise sigma between the blobs; records with less in one qubit are left out
WARN_SEPARATION = 3.0
SHIFT_STEP_US = 1e5  # the time shifts are +-1 ... +-SHIFTS steps
SHIFTS = 30
WINDOW_MAX_US = 2e4
N_WINDOWS = 14
EPISODE_WINDOW_US = 1e4  # two episodes coincide when at most this lies between them
CLUSTER_SIZES = (4, 6, 8, 12, 16, 24, 32, 48, 64)  # switches in a row tested for an episode
BURSTS_US = (55.0, 142.0, 700.0, 4000.0)  # burst lengths (1/e) of the detector study
BURST_SWITCHES = 10  # mean number of switches of each qubit in a burst of the twin
MAX_CUT = 0.25  # a record that loses more of its time to glitches is left out
MAX_RATIO = 4  # between the two rates of a qubit, for the flip correlation to say something
MIN_RECORD_S = 4 * SHIFTS * SHIFT_STEP_US * 1e-6  # three quarters of a record stay in every shift

_CORE, _MARGIN = 1000, 50  # reads per segment of the smoother, and the overlap on either side
_BLOB_READS = 50_000  # reads, spread over the record, that locate the blobs
_MODEL_READS = 200_000  # reads that refine them and give the first rates
_VETO_SPANS = (1, 4, 16, 64)  # reads averaged to look for a glitch
_VETO_P = 1e-6  # chance that one such average of good reads is cut
_VETO_PAD = 5  # reads cut on either side
_RETURN = 3  # reads: a common excursion that ends this soon is a glitch
_RETURN_P = 1e-2  # chance that a longer good one is taken for a glitch
_RETURN_JITTER = 5  # reads by which the two ends of a weak glitch differ between the qubits
_DOUBT_SHARE = 0.25  # of the shared switches: a smaller disagreement does not make them doubtful
_LATER_US = 1000.0  # common switches that lie up to this far apart are looked for
_LATER_SIGMA = 3.5  # how much more a wider window has to hold; about ten windows are tried
_BLOCK = 16384  # reads over which the slow motion of the blobs is subtracted
_DRIFT_MIN = 0.2  # noise sigma: a slower motion of the blobs does not change the switches found
_DRIFT_ROUNDS = 5  # decode and follow the blobs, at most so many times
_DRIFT_WARN = 0.7  # of the distance between the blobs: the motion is followed up to about there
_LAG_BINS = 25  # reads on either side in the histogram of time differences
_CORR_BLOCK_US = 5e5  # block of the flip correlation: rates may drift from block to block
_TWIN_READS = 250_000
_TWIN_MIN_HZ = 20.0  # a slower rate is raised to this in the twin, or there is nothing to count,
_TWIN_MIN_SHARE = 0.05  # and to this part of the faster rate: its stays then last 20 times longer
_TWIN_FAST_HZ = 500.0  # above it the twin shares about as much as the record, below it half
_BURST_GAP_US = 6e4  # between the bursts of a twin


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


def _trace(u, v, mu, sigma, a, b, period_us):
    """The result of decode() for reads in noise sigma and a known model."""
    p1, n01, n10, t0, t1 = _smooth(u, mu, sigma, a, b)
    a, b = n01 / t0, n10 / t1
    total = -np.log(max(1 - a - b, 1e-6)) / (period_us * 1e-6)  # the two rates together
    gains = total * np.array([a, b]) / (a + b)
    return {
        "state": (p1 > 0.5).astype(np.int8),
        "u": u - mu.mean(),
        "v": v,
        "mu": mu - mu.mean(),
        "sigma": sigma,
        "separation": float(abs(mu[1] - mu[0]) / sigma),
        "gains_hz": gains,
        "rate_hz": float(2 * gains.prod() / gains.sum()),
    }


def decode(z, read_us, period_us, lost=None):
    """One record of one qubit, complex reads -> dict. lost: reads without a signal (lost_reads).

    state (0 / 1 per read), u and v (position along and across the line between the blobs, in noise
    sigma, u = 0 halfway), mu, sigma, separation (sigma), gains_hz (rate 0 -> 1 and 1 -> 0, each while
    in the state it leaves), rate_hz (switches per second of record, both directions together,
    2 g01 g10 / (g01 + g10)), drift (range of the slow motion of both blobs along the line, in sigma,
    taken out of u; 0 below _DRIFT_MIN). Raises ValueError when the cloud has one blob.
    """
    lost = np.zeros(len(z), bool) if lost is None else lost
    kept = z[~lost] if lost.any() else z
    thin = max(1, len(kept) // _BLOB_READS)
    rec = Record(kept.real[::thin], kept.imag[::thin], read_us, period_us)
    w = (np.stack([z.real, z.imag], axis=-1) - rec.center) @ rec.to_sigma.T
    u, v = np.where(lost, 0.0, (w - rec.start_blobs.mean(0)).T)  # halfway: says nothing
    half = 0.5 * float(np.diff(rec.start_blobs[:, 0])[0])
    mu, sigma, a, b = np.array([-half, half]), 1.0, 0.01, 0.01
    part = u[:_MODEL_READS]
    for _ in range(30):
        p1, n01, n10, t0, t1 = _smooth(part, mu, sigma, a, b)
        good = (np.abs(part) < abs(half) + 4) & ~lost[:_MODEL_READS]  # no glitch moves the blobs
        weight = np.stack([1 - p1, p1]) * good
        mu = weight @ part / weight.sum(1)
        sigma = float(np.sqrt((weight * (part - mu[:, None]) ** 2).sum() / weight.sum()))
        before, a, b = a + b, (n01 + 0.5) / (t0 + 1), (n10 + 0.5) / (t1 + 1)
        if abs(a + b - before) < 0.003 * before:
            break
    path = np.zeros(len(u))
    for _ in range(_DRIFT_ROUNDS):
        trace = _trace(u, v, mu, sigma, a, b, period_us)
        step = _slow_motion(u - mu[trace["state"]], lost)
        if step is None:
            break
        u, path = np.where(lost, 0.0, u - step), path + step
    return trace | {"drift": float(np.ptp(path) / sigma)}


def _slow_motion(offset, lost):
    """How far the reads have moved along the line since the first ones, on which the model rests: the
    median distance from the blob of the decoded state per _BLOCK reads, joined by lines. None when
    that is less than _DRIFT_MIN everywhere. A median, because glitches do not move the blobs."""
    edges = np.arange(0, len(offset), _BLOCK)
    good = [offset[k : k + _BLOCK][~lost[k : k + _BLOCK]] for k in edges]
    keep = np.array([len(x) > _BLOCK // 4 for x in good])
    if keep.sum() < 2:
        return None
    at = np.array([np.median(x) for x, ok in zip(good, keep) if ok])
    at = at - np.median(at[: max(1, _MODEL_READS // _BLOCK)])
    if np.abs(at).max() < _DRIFT_MIN:
        return None
    return np.interp(np.arange(len(offset)), edges[keep] + 0.5 * _BLOCK, at)


# ------------------------------------------------------------------------- glitches
def lost_reads(records):
    """Reads at which both signals are far from their usual place at the same time: a dropout.

    It has to go before the blobs are looked for, or it is taken for the second blob. Far: more than
    8 to 45 noise sigma from the median. For each qubit the distance is chosen at which the far
    reads of the two are the same ones; those in the second blob of a qubit are not, because the
    parities change at different times. Two parities that always change together would look the same:
    what takes more than 5 % of the record counts only if both signals fall below half.
    """
    limits, order = np.array([8.0, 11.0, 16.0, 23.0, 32.0, 45.0]), []
    for z in records:
        noise = np.sqrt(np.median(np.abs(np.diff(z)) ** 2) / (4 * np.log(2)))
        far = np.abs(z - np.median(z.real) - 1j * np.median(z.imag)) / noise
        order.append(np.searchsorted(limits, far))  # how many of the limits the read exceeds
    table = np.histogram2d(*order, bins=np.arange(len(limits) + 2) - 0.5)[0]
    above = table[::-1, ::-1].cumsum(0).cumsum(1)[::-1, ::-1]  # reads beyond limit i and limit j
    both, alone = above[1:, 1:], np.maximum(above[1:, :1], above[:1, 1:])
    both = np.where(both > 0.8 * alone, both, 0)
    lost = np.zeros(len(order[0]), bool)
    for best in np.argsort(both, axis=None)[::-1][: np.count_nonzero(both)]:
        i, j = np.unravel_index(best, both.shape)
        far = (order[0] > i) & (order[1] > j)
        left = [np.median(np.abs(z[far])) / np.median(np.abs(z[~far])) for z in records]
        if far.mean() < 0.05 or max(left) < 0.5:
            for first, last in zip(*_runs(far)):
                lost[max(0, first - _VETO_PAD) : last + _VETO_PAD] = True
            break
    return lost


def _offsets(traces):
    """Distance of every read from the blob of its decoded state, across and along the line, for both
    qubits, in noise sigma and without the slow motion of the blobs."""
    n = len(traces[0]["u"])
    edges = np.arange(0, n, _BLOCK)
    sizes = np.diff(np.append(edges, n))

    def steady(x):
        return x - np.repeat(np.add.reduceat(x, edges) / sizes, sizes)

    across = [steady(t["v"]) for t in traces]
    return across, [steady(t["u"] - t["mu"][t["state"]]) / t["sigma"] for t in traces]


def undo_common_returns(traces):
    """Take back excursions to the other blob that both qubits begin and end together: glitches.

    A switch that both make at the same moment lasts. An excursion of at most 3 reads is always taken
    back; one of up to 64, with ends up to 2 reads apart, when its points do not sit on the other
    blobs (chance 1e-2 for good ones). Returns their number.
    """
    dwells = []
    for t in traces:
        k = np.flatnonzero(np.diff(t["state"])) + 1
        short = np.diff(k) <= _VETO_SPANS[-1]
        dwells.append((k[:-1][short], k[1:][short]))
    (a0, a1), (b0, b1) = dwells
    if not len(b0):
        return 0
    j = np.minimum(np.searchsorted(b0, a0 - 2), len(b0) - 1)
    apart = np.maximum(np.abs(a0 - b0[j]), np.abs(a1 - b1[j]))
    same = np.flatnonzero(apart <= 2)
    offsets = sum(_offsets(traces), []) if len(same) else []
    limit = stats.chi2.isf(_RETURN_P, 2 * len(traces))
    number, end = 0, -1
    for i in same:
        if a0[i] <= end:  # the stay between two excursions is not one
            continue
        spans = ((a0[i], a1[i]), (b0[j[i]], b1[j[i]]))
        if max(last - first for first, last in spans) > _RETURN or apart[i] > 1:
            # the first and the last read may hold a part of the other state
            first, last = max(a0[i], b0[j[i]]) + 1, min(a1[i], b1[j[i]]) - 1
            if sum(x[first:last].sum() ** 2 for x in offsets) <= limit * max(last - first, 0):
                continue
        for t, (first, last) in zip(traces, spans):
            t["state"][first:last] = 1 - t["state"][first:last]
        number, end = number + 1, max(a1[i], b1[j[i]])
    return number


def glitch_mask(traces, between=True, lost=None):
    """Reads at which the points of the two qubits leave their blobs: True = cut out.

    Off the line between the blobs, or beyond their outer sides, in one read; or away from the blob
    of the decoded state in the mean of 4, 16 or 64 reads. A switch in the middle of a read lies on
    the line and does not count. between=False: only what lies off the line, or beyond a blob. The
    points of a burst that switches too fast for the reads lie between the blobs, like those of a
    glitch, so episodes are looked for with this mask. lost: reads that are cut already.
    """
    n = len(traces[0]["u"])
    across, along = _offsets(traces)
    beyond = [np.maximum(np.abs(t["u"]) - np.abs(t["mu"]).max(), 0) / t["sigma"] for t in traces]
    limit = stats.chi2.isf(_VETO_P, 2 * len(traces))
    bad = np.zeros(n, bool) if lost is None else lost.copy()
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
    """(valid, hits, hits that return), each (shifts, windows). windows[0] is one read.

    For every shift the switches t are moved by it. One is valid for a window when all of the window
    lies in uncut time, and a hit when the nearest switch of the other qubit lies inside. A hit
    returns when the switch before or after it, within _VETO_SPANS[-1] reads, has a partner too, at
    most _RETURN_JITTER reads away: both qubits leave and come back.
    """
    out = np.zeros((3, len(shifts), len(windows)))
    quick = np.diff(t) <= _VETO_SPANS[-1] * windows[0]
    for j, shift in enumerate(shifts):
        room, d = _room(t + shift, blank), np.abs(_nearest(t + shift, other))
        close, back = d <= _RETURN_JITTER * windows[0], np.zeros(len(t), bool)
        back[:-1] |= quick & close[1:]
        back[1:] |= quick & close[:-1]
        for m, w in enumerate(windows):
            ok = room >= w
            hit = ok & (d <= w)
            out[:, j, m] = ok.sum(), hit.sum(), (hit & back).sum()
    return out


def excess_share(valid, hits):
    """Share h of the switches with a true partner, from the counts (shifts, windows).

    Row 0 is the unshifted record. p = h + (1 - h) p0: a switch without a true partner still meets
    one by chance, p0, as in the shifted records. Returns a dict of arrays over the windows: h, lo, hi
    (95 % interval, exact for small counts), noise (standard error of h if nothing is shared), chance
    (p0). Neighboring switches meet the same partner, so counts scatter more than a binomial; the
    factor (spread) is taken from the scatter over the shifts. hi is at least 1.96 x noise: counts
    that happen to fall below the chance level exclude no more than the record can.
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
    hi = np.maximum(hi, 1.96 * noise)
    return {"h": h, "lo": np.maximum(lo, 0), "hi": hi, "noise": noise, "chance": p0}


# ------------------------------------------------------------------------- episodes
def find_episodes(t, record_us, up=None, gains_hz=None):
    """(starts, ends) of the clusters of switches that steady rates do not give.

    up: which switches go 0 -> 1 (None: every other one). gains_hz: the steady rates 0 -> 1 and
    1 -> 0 (None: those in the 2 s around each switch, or in the time of 200 switches when that is
    longer: fewer do not give a rate). With unequal rates switches come in pairs,
    also when nothing happens. So time is counted in expected switches, g01 x (time in 0) + g10 x
    (time in 1): on that clock the switches of any steady telegraph are a Poisson process of rate 1.
    4 to 64 switches in a row are compared with it. The threshold on the log-likelihood ratio allows
    less than one false cluster per hour. Of clusters that overlap the clearest one stays; what lies
    within EPISODE_WINDOW_US is one episode.
    """
    if len(t) < CLUSTER_SIZES[0]:
        return np.empty(0), np.empty(0)
    up = np.arange(len(t)) % 2 == 0 if up is None else up
    around = max(1e6, 100 * record_us / len(t))
    lo, hi = np.maximum(t - around, 0), np.minimum(t + around, record_us)
    before = np.diff(t, prepend=0.0)  # spent in the state that the switch leaves
    spent, rate = np.empty((2, len(t))), np.empty((2, len(t)))
    for q, kind in enumerate((up, ~up)):
        spent[q] = np.cumsum(np.where(kind, before, 0.0))
        if gains_hz is None:
            number = np.searchsorted(t[kind], hi) - np.searchsorted(t[kind], lo)
            in_state = np.interp(hi, t, spent[q]) - np.interp(lo, t, spent[q])
            rate[q] = number / np.maximum(in_state, 1.0)
        else:
            rate[q] = gains_hz[q] * 1e-6
    threshold = np.log(3600e6 * len(t) / record_us * len(CLUSTER_SIZES))
    clusters = []
    for k in np.array(CLUSTER_SIZES) - 1:
        expected = np.maximum((rate[:, :-k] * (spent[:, k:] - spent[:, :-k])).sum(0), 1e-9)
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
    """(blocks, lags, 4): sums of 1, F_A, F_B, F_A F_B with F = x(t) x(t + lag), blobs at x = +-1.

    The mean of x at the fitted rates is taken off: with unequal ones it is not 0.
    """
    n_blocks = (len(live) - lags[-1]) // block
    signals = []
    for t in traces:
        up, down = t["gains_hz"]
        mean = (up - down) / (up + down)
        signals.append(np.where(live, t["u"] / t["mu"][1] - mean, 0.0))
    x, y = signals
    out = np.empty((n_blocks, len(lags), 4))
    for m, lag in enumerate(lags):
        size = n_blocks * block
        fa, fb = x[:size] * x[lag : lag + size], y[:size] * y[lag : lag + size]
        ok = live[:size] & live[lag : lag + size]
        for k, term in enumerate((ok, fa, fb, fa * fb)):
            out[:, m, k] = term.reshape(n_blocks, block).sum(1)
    return out


def flip_template(gains_hz, shared_hz, lags_us):
    """ln R(w) of two telegraphs with the rates (0 -> 1, 1 -> 0) of A and of B, shared_hz of them
    shared. 4 s w for equal rates."""
    flip, one = np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(2)
    own = [np.diag(g - shared_hz) @ flip - np.diag(g - shared_hz) for g in gains_hz]
    q = np.kron(own[0], one) + np.kron(one, own[1]) + shared_hz * (np.kron(flip, flip) - np.eye(4))
    p = np.linalg.lstsq(np.vstack([q.T, np.ones(4)]), [0, 0, 0, 0, 1.0], rcond=None)[0]
    means = [(g[0] - g[1]) / g.sum() for g in gains_hz]
    f = np.kron(*(np.array([-1.0, 1.0]) - m for m in means))
    alone = np.prod([1 - m * m for m in means]) * np.exp(-np.sum(gains_hz) * 1e-6 * lags_us)
    return np.log([(p * f) @ expm(q * w * 1e-6) @ f for w in lags_us] / alone)


def flip_correlation(sums, lags_us, gains_hz, shared_hz):
    """Shared rate from the raw reads: ln R(w) = c + (s / s0) T(w), R = <F_A F_B> / (<F_A> <F_B>), with
    T the flip_template at a shared rate s0 = shared_hz; T = 4 s0 w when the rates are equal.

    The averages of F are taken block by block, so rates that drift do not enter. c takes up gain and
    read noise common to both qubits, which do not grow with w. Returns (ln R, its error, s, error of
    s, the fitted curve); the errors come from the scatter between groups of blocks. No s, NaN, when
    the rates of a qubit differ by more than MAX_RATIO: there it has no use.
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
    y, err = ln_ratio(total), np.sqrt(np.diag(cov))
    if (gains_hz.max(1) > MAX_RATIO * gains_hz.min(1)).any():
        return y, err, np.nan, np.nan, np.full(len(lags_us), np.nan)
    template = flip_template(gains_hz, shared_hz, lags_us) / shared_hz
    design = np.stack([np.ones(len(lags_us)), template], 1)
    weight = np.linalg.pinv(cov, hermitian=True)
    fit = np.linalg.inv(design.T @ weight @ design)
    c, s = fit @ design.T @ weight @ y
    return y, err, float(s), float(np.sqrt(fit[1, 1])), c + s * template


# ------------------------------------------------------------------------- the twin
def simulate(rng, n, read_us, period_us, lag_us, gains_hz, shared_hz, separations, extra=((), ())):
    """Complex reads of two qubits whose parities switch as Poisson processes; the noise is 1, the
    reads average over the window.

    gains_hz: for each qubit its rates 0 -> 1 and 1 -> 0 (or one number for both), shared_hz of each
    at the same moment in both; extra: times (us) of more switches of A and of B.
    """
    span = n * period_us

    def moments(rate):
        return rng.uniform(0, span, rng.poisson(rate * span * 1e-6))

    both, out = moments(shared_hz), []
    for gains, separation, begin, more in zip(gains_hz, separations, (0.0, lag_us), extra):
        g01, g10 = np.broadcast_to(gains, 2) - shared_hz
        # own switching: moments at rate g01 + g10 that set the state anew, to 1 with g01/(g01 + g10)
        times = np.concatenate([[0.0], moments(g01 + g10)])
        n_set = len(times)
        times = np.concatenate([times, both, more])
        order = np.argsort(times)
        sets = order < n_set
        value = rng.random(len(times))[order] < g01 / max(g01 + g10, 1e-9)
        last = np.maximum.accumulate(np.where(sets, np.arange(len(times)), 0))
        flips = np.cumsum(~sets)
        state = value[last] ^ ((flips - flips[last]) % 2 == 1)
        edges = np.append(times[order], max(span, times.max()) + 2 * period_us)
        area = np.concatenate([[0.0], np.cumsum(separation * (state - 0.5) * np.diff(edges))])
        t = begin + period_us * np.arange(n)
        z = (np.interp(t + read_us, edges, area) - np.interp(t, edges, area)) / read_us
        out.append(z + rng.normal(size=n) + 1j * rng.normal(size=n))
    return out


def _twin(rng, n, timing, gains_hz, shared_hz, separations, extra=((), ())):
    """simulate(), decoded with the model it was made with."""
    out = []
    z_pair = simulate(rng, n, *timing, gains_hz, shared_hz, separations, extra)
    for z, gains, separation in zip(z_pair, gains_hz, separations):
        a, b = gains / gains.sum() * -np.expm1(-gains.sum() * timing[1] * 1e-6)
        mu = 0.5 * separation * np.array([-1.0, 1.0])
        out.append(_trace(z.real, z.imag, mu, 1.0, a, b, timing[1]))
    return out


def _burst_twin(rng, n, timing, gains_hz, separations, length_us, windows, chance):
    """Bursts of BURST_SWITCHES switches in each qubit (Poisson, exponential in time), common to both,
    on top of the steady switching. Returns (bursts, [seen as an episode in A, in B, in both],
    coincident switches that they add (2, windows)).

    Real bursts are rare, those of the twin are not: each one is looked at by itself, against the
    chance (2, windows) of the record.
    """
    begin = np.arange(0.5 * _BURST_GAP_US, n * timing[1] - _BURST_GAP_US, _BURST_GAP_US)
    begin = begin + rng.uniform(0, 0.3 * _BURST_GAP_US, len(begin))
    extra = []
    for _ in range(2):
        times = np.repeat(begin, rng.poisson(BURST_SWITCHES, len(begin)))
        extra.append(times + rng.exponential(length_us, len(times)))
    traces = _twin(rng, n, timing, gains_hz, 0.0, separations, extra)
    one = _compare(traces, None, timing, windows, np.zeros(1), gains_hz)
    end, excess = begin + 6 * length_us, np.empty((2, len(windows)))

    def added(t, q):
        """Those of the times t in the bursts that meet a switch of the other qubit beyond chance."""
        t = t[np.searchsorted(begin - 1e3, t) > np.searchsorted(end + 1e3, t)]
        valid, hits, _ = count(t, one["times"][1 - q], one["blank"], windows, np.zeros(1))[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            return (hits - chance[q] * valid) / (1 - chance[q])

    seen = np.zeros((2, len(begin)), bool)
    for q in (0, 1):
        t, up, rate = one["every"][q], one["up"][q], 2 * gains_hz[q].prod() / gains_hz[q].sum()
        first = np.searchsorted(t, begin - EPISODE_WINDOW_US)
        last = np.searchsorted(t, end + EPISODE_WINDOW_US)
        for i, (j, k) in enumerate(zip(first, last)):
            steady = (k - j) / rate * 1e6  # a record in which so many switches are usual
            seen[q, i] = len(find_episodes(t[j:k], steady, up[j:k], gains_hz[q])[0]) > 0
        # a steady switch of this qubit within a burst of the other one counts as chance in a record
        reads = (np.arange(n - 1) + 0.5) * timing[1] + q * timing[2]
        in_burst = added(reads, q) * rate * timing[1] * 1e-6
        excess[q] = added(one["times"][q], q) - in_burst
    return len(begin), np.array([*seen.sum(1), seen.all(0).sum()]), excess


def burst_visibility(z_pair, read_us, period_us, lag_us, seed=0):
    """Part of the common bursts of each length in BURSTS_US that is found as an episode in A, in B and
    in both, (lengths, 3), at the rates and separations of these reads. None when a qubit does not
    show two blobs MIN_SEPARATION apart."""
    z_pair = [z[:_TWIN_READS] for z in z_pair]
    lost = lost_reads(z_pair)
    try:
        traces = [decode(z, read_us, period_us, lost) for z in z_pair]
    except ValueError:  # one blob
        return None
    separations = [t["separation"] for t in traces]
    if min(separations) < MIN_SEPARATION:
        return None
    gains = np.array([t["gains_hz"] for t in traces])
    rng, windows = np.random.default_rng(seed), np.array([1.01 * period_us])
    timing, out = (read_us, period_us, lag_us), []
    for length in BURSTS_US:
        number, seen, _ = _burst_twin(
            rng, _TWIN_READS, timing, gains, separations, length, windows, np.zeros((2, 1))
        )
        out.append(seen / number)
    return np.array(out)


# ------------------------------------------------------------------------- everything together
def _switches(traces, bad, period_us, lag_us):
    """Of both qubits outside the cuts: times of the switches and which go 0 -> 1; and how many pairs
    the cuts removed."""
    times, up, cut = [], [], []
    for trace, offset in zip(traces, (0.0, lag_us)):
        k = np.flatnonzero(np.diff(trace["state"]))
        removed = bad[k] | bad[k + 1]
        times.append((k[~removed] + 0.5) * period_us + offset)
        up.append(trace["state"][k[~removed]] == 0)
        cut.append((k[removed] + 0.5) * period_us + offset)
    pairs = int(np.sum(np.abs(_nearest(cut[0], np.sort(cut[1]))) <= 2 * period_us))
    return times, up, pairs


def _blank(bad, period_us):
    """The cuts as (begins, ends), with the time before and after the record as the first and last."""
    first, last = _runs(bad)
    begins = np.concatenate([[-np.inf], (first - 0.5) * period_us, [(len(bad) - 0.5) * period_us]])
    ends = np.concatenate([[0.0], (last + 0.5) * period_us, [np.inf]])
    return begins, ends


def _compare(traces, lost, timing, windows, shifts, gains_hz=(None, None)):
    """The switches of a decoded record, looked up around those of the other qubit.

    Returns a dict: bad (cuts), blank (the same as times), times, counts, cut_pairs, and from the
    record as it is but for lost reads and points off the line every (switches), up (which of them go
    0 -> 1) and found (episodes).
    """
    _, period_us, lag_us = timing
    out, n = {}, len(traces[0]["u"])
    out["every"], up, _ = _switches(traces, glitch_mask(traces, False, lost), period_us, lag_us)
    out["up"] = up
    out["found"] = [
        find_episodes(t, n * period_us, kind, gains)
        for t, kind, gains in zip(out["every"], up, gains_hz)
    ]
    returns = undo_common_returns(traces)
    out["bad"] = bad = glitch_mask(traces, True, lost)
    out["times"], _, cut_pairs = _switches(traces, bad, period_us, lag_us)
    out["cut_pairs"] = cut_pairs + 2 * returns
    out["blank"] = _blank(bad, period_us)
    a, b = out["times"]
    out["counts"] = np.array(
        [count(*pair, out["blank"], windows, shifts) for pair in ((a, b), (b, a))]
    )
    return out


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
    rng, timing = np.random.default_rng(seed), (read_us, period_us, lag_us)
    step = max(1, round(SHIFT_STEP_US / period_us)) * period_us  # shifts keep the grid of the reads
    moves = step * np.arange(1, SHIFTS + 1)
    shifts = np.concatenate([[0.0], moves, -moves])
    windows = np.geomspace(1.01 * period_us, WINDOW_MAX_US, N_WINDOWS)
    out = {"ok": False, "reason": "", "warnings": "", "doubt": "", "windows_us": windows}
    rows = {"separation": [], "gains_hz": [], "drift_sigma": [], "cut_share": [], "used": []}
    counts, twin, twin_rate, twin_shared, histogram = 0.0, 0.0, 0.0, 0.0, 0.0
    products, lags = [], None
    episodes, episode_counts = np.zeros(2), 0.0
    cut_pairs, live_s = 0, 0.0
    bursts = [[0, 0.0, 0.0] for _ in BURSTS_US]  # number, seen, coincident switches

    def burst(k, *model):
        for i, x in enumerate(_burst_twin(rng, *model, BURSTS_US[k], windows, chance)):
            bursts[k][i] = bursts[k][i] + x

    model = chance = None
    for z_a, z_b in records:
        lost = lost_reads((z_a, z_b))
        try:
            traces = [decode(z, read_us, period_us, lost) for z in (z_a, z_b)]
        except ValueError:  # one blob
            traces = None
        rows["separation"].append([t["separation"] for t in traces] if traces else [np.nan] * 2)
        rows["gains_hz"].append([t["gains_hz"] for t in traces] if traces else [[np.nan] * 2] * 2)
        rows["drift_sigma"].append([t["drift"] for t in traces] if traces else [np.nan] * 2)
        rows["cut_share"].append(np.nan)
        rows["used"].append(False)
        if not np.min(rows["separation"][-1]) >= MIN_SEPARATION:
            continue
        one = _compare(traces, lost, timing, windows, shifts)
        bad, times, n = one["bad"], one["times"], len(z_a)
        rows["cut_share"][-1] = bad.mean()
        if bad.mean() > MAX_CUT:
            continue
        rows["used"][-1] = True
        counts, cut_pairs = counts + one["counts"], cut_pairs + one["cut_pairs"]
        live_s += np.sum(~bad) * period_us * 1e-6
        histogram = histogram + _lag_histogram(times, one["blank"], period_us, lag_us, shifts)

        gains = np.array(rows["gains_hz"][-1])
        if lags is None:  # up to the time in which the two parities change once on average
            rates = 2 * gains.prod(1) / gains.sum(1)
            longest = max(4, int(1e6 / rates.sum() / period_us))
            lags = np.unique(np.geomspace(1, longest, 8).round().astype(int))
        products.append(_flip_products(traces, ~bad, lags, round(_CORR_BLOCK_US / period_us)))

        found, every, span = one["found"], one["every"], n * period_us
        episodes += [len(f[0]) for f in found]
        near = [_count_episodes(*found[:: 1 - 2 * q], every[1 - q], span, shifts) for q in (0, 1)]
        episode_counts = episode_counts + np.array(near)

        model = (min(n, _TWIN_READS), timing, gains, rows["separation"][-1])
        valid, hits = one["counts"][:, :2, 1:].sum(2).swapaxes(0, 1)
        chance = hits / np.maximum(valid, 1)
        burst(sum(rows["used"]) % len(BURSTS_US), *model)
        # only the slow direction is raised: the length of the short stays sets what is detected
        slowest = np.maximum(_TWIN_MIN_HZ, _TWIN_MIN_SHARE * gains.max(1))
        gains = np.maximum(gains, slowest[:, None])
        shared = 0.5 * gains.min()
        if gains.min() > _TWIN_FAST_HZ:  # few reads per stay: detected better the more is shared
            raw = excess_share(one["counts"][0, 0], one["counts"][0, 1])["h"][0]
            shared = np.clip(raw / 0.6, 0.1, 0.5) * gains.min()  # about 0.6 are detected
        decoded = _twin(rng, *model[:2], gains, shared, model[3])
        twin = twin + _compare(decoded, None, timing, windows, shifts[::3], gains)["counts"]
        twin_rate = twin_rate + 2 * gains.prod(1) / gains.sum(1)
        twin_shared += shared

    for key, value in rows.items():
        out[key] = np.array(value, bool if key == "used" else float)
    out["rate_hz"] = 2 * out["gains_hz"].prod(-1) / out["gains_hz"].sum(-1)
    out["n_records_used"] = int(out["used"].sum())
    out["live_s"] = live_s
    if not out["n_records_used"]:
        out["reason"] = "; ".join(_left_out(out)) or "no records"
        return out
    if not counts[:, 0, 0, 0].all():
        out["reason"] = "a qubit without a switch outside the cuts"
        return out

    for k, (number, _, _) in enumerate(bursts):
        if not number:
            burst(k, *model)
    gains = out["gains_hz"][out["used"]].mean(0)
    out["mean_rate_hz"] = rate = out["rate_hz"][out["used"]].mean(0)
    out["mean_gains_hz"] = gains
    out["cut_pairs"] = cut_pairs
    _shares(out, counts, twin, rate, twin_shared / twin_rate)
    _order(out, histogram, period_us, lag_us)
    lags_us = lags * period_us
    s0 = np.clip(out["shared_h_hz"], 0.01 * gains.min(), 0.9 * gains.min())
    ln_r, err, s, s_err, fit = flip_correlation(np.concatenate(products), lags_us, gains, s0)
    out |= {"corr_lags_us": lags_us, "corr_ln_ratio": ln_r, "corr_ln_ratio_err": err}
    out |= {"corr_shared_hz": s, "corr_shared_err_hz": s_err, "corr_fit": fit}
    _episode_shares(out, episodes, episode_counts)
    _burst_limits(out, bursts, counts[:, 0, 0, 0] / live_s)
    out["ok"] = True
    out["doubt"] = _doubt(out)
    out["warnings"] = "; ".join(_warnings(out))
    return out


def _shares(out, counts, twin, rate, twin_share):
    """Shares against the window, corrected with the twin, and the numbers at the best window."""
    share = [excess_share(c[0], c[1]) for c in counts]
    efficiency = []
    for c, true in zip(twin, twin_share):
        s = excess_share(c[0], c[1])
        # in a wide window chance hides the shared switches of the twin too: there the efficiency is
        # that of the widest window that measures it to 2 %
        good = np.maximum.accumulate(np.where(s["noise"] < 0.02 * true, np.arange(N_WINDOWS), 0))
        efficiency.append(s["h"][good] / true)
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
    _delayed(
        out, best, *(np.mean(out[f"share_{key}"] * rate[:, None], 0) for key in ("h", "noise"))
    )
    usual = usual_returns(out["mean_gains_hz"], max(out["shared_h_hz"], 0), out["windows_us"][0])
    share, sure = _returning(counts[..., best], usual)
    out["returning"], out["returning_expected"] = share if out["seen"] else np.nan, usual
    out["returns"] = bool(out["seen"] and sure and share - usual > _DOUBT_SHARE)


def _delayed(out, best, rate_hz, noise_hz):
    """Common switches that do not come at the same moment: a wider window holds more of them beyond chance.

    later_hz, later_err_hz, later_window_us: their rate, from the window after the narrowest one that holds as many
    as any other within the error, up to _LATER_US; NaN when no wider window has significantly more than the
    quoted one."""
    out["later_hz"] = out["later_err_hz"] = out["later_window_us"] = np.nan
    wide = np.flatnonzero(out["windows_us"] <= _LATER_US)
    wide = wide[wide > best]
    if not wide.size:
        return
    more = (rate_hz[wide] - rate_hz[best]) / np.hypot(noise_hz[wide], noise_hz[best])
    if np.nanmax(more) > _LATER_SIGMA:
        k = wide[int(np.nanargmax(more))]
        k = next(j for j in wide if rate_hz[j] > rate_hz[k] - noise_hz[k])
        k = min(k + 1, wide[-1])
        out.update(later_hz=float(rate_hz[k]), later_err_hz=float(noise_hz[k]))
        out["later_window_us"] = float(out["windows_us"][k])


def usual_returns(gains_hz, shared_hz, read_us):
    """Share of really shared switches with a common switch just before or after them, as count() finds
    it: one qubit leaves its state within _VETO_SPANS[-1] reads, and the other one happens to switch at
    most _RETURN_JITTER reads apart (or did so in the shared switch itself), or the next shared switch
    comes. Mean over the two qubits."""
    read = read_us * 1e-6
    at, near = (np.arange(_VETO_SPANS[-1]) + 0.5) * read, (2 * _RETURN_JITTER + 1) * read
    gains = np.maximum(gains_hz, 1e-9)  # out of state 0, out of state 1
    total, usual = gains.sum(1), 2 * gains.prod(1) / gains.sum(1)
    chance = 0.0
    for q in (0, 1):
        for i, j in np.ndindex(2, 2):  # the states of this qubit and of the other one
            # in which they are before the shared switch, or after it (the opposite ones before)
            share = gains[q, 1 - i] * gains[1 - q, 1 - j] + gains[q, i] * gains[1 - q, j]
            leaves = gains[q, i] * np.exp(-gains[q, i] * at) * read
            rate = usual[1 - q] + (gains[1 - q, j] - usual[1 - q]) * np.exp(-total[1 - q] * at)
            partner = np.where(at < near / 2, 1.0, -np.expm1(-near * rate))
            chance += 0.5 * share / total.prod() * np.sum(leaves * partner)
    return float(min(chance - np.expm1(-2 * shared_hz * _VETO_SPANS[-1] * read), 1.0))


def _returning(counts, usual):
    """(share of the shared switches that both qubits take back within _VETO_SPANS[-1] reads, is it
    larger than the usual one beyond 3 sigma)."""
    c = counts.sum(0)  # both qubits; (valid, hits, hits that return) x shifts
    c = c[1:] * c[0, 0] / c[0]
    hits, back = c[:, 0] - c[:, 1:].mean(1)
    # every event counts in both qubits, a return with both of its ends: 4 counts that go together
    variance = np.var(c[1, 1:] - usual * c[0, 1:]) + 4 * (max(hits, 0) * usual * (1 - usual) + 1)
    return float(back / max(hits, 1.0)), bool(back - usual * hits > 3 * np.sqrt(variance))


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


def _burst_limits(out, bursts, detected_hz):
    """What the two searches can say about common bursts of each length in BURSTS_US.

    burst_seen (lengths, 3): part of them that is an episode in A, in B, in both. burst_switches:
    coincident switches that one leaves. burst_per_hour_h, _lo, _hi: their rate if all shared
    switches came from bursts of this length. burst_limit_per_hour: 95 % limit on the common ones,
    from the search that is expected to give the lower one. burst_share_hi: limit on the share of the episodes of A and
    of B, corrected for the common ones that the other qubit misses.
    """
    out["burst_us"] = np.array(BURSTS_US)
    out["burst_seen"] = np.array([seen / number for number, seen, _ in bursts])
    leaves = np.array([excess / number for number, _, excess in bursts])  # lengths, qubits, windows
    rate = detected_hz[:, None] * out["efficiency"] * 3600  # share -> coincidences per hour
    noise = (out["share_noise"] * rate).mean(0)
    leaves = np.where(leaves.mean(1) > 0.05, leaves.mean(1), np.nan)
    best = [int(np.nanargmin(noise / x)) if np.isfinite(x).any() else 0 for x in leaves]
    out["burst_switches"] = np.array([x[w] for x, w in zip(leaves, best)])
    for key in ("h", "lo", "hi"):
        found = (out[f"share_{key}"] * rate).mean(0)
        out[f"burst_per_hour_{key}"] = found[best] / out["burst_switches"]
    typical = 1.96 * noise[best] / out["burst_switches"]  # the limit when nothing is shared
    single = out["burst_per_hour_hi"]
    with np.errstate(divide="ignore", invalid="ignore"):
        in_both = out["pairs_per_hour_hi"] / out["burst_seen"][:, 2]
        no_pair = stats.chi2.ppf(0.975, 2) / 2 / (out["live_s"] / 3600) / out["burst_seen"][:, 2]
        out["burst_share_hi"] = out["episode_share_hi"] / out["burst_seen"][:, 1::-1]
    out["burst_limit_per_hour"] = np.where(
        no_pair < np.nan_to_num(typical, nan=np.inf), in_both, single
    )


def _left_out(out):
    n, n_cut = len(out["used"]), np.sum(out["cut_share"] > MAX_CUT)
    if n_cut:
        yield f"{n_cut} of {n} records left out: more than {100 * MAX_CUT:.0f} % of the time cut out"
    if np.sum(~out["used"]) > n_cut:
        yield (
            f"{np.sum(~out['used']) - n_cut} of {n} records left out: a qubit without two blobs "
            f"{MIN_SEPARATION} sigma apart"
        )


def _warnings(out):
    used = out["used"]
    low = out["separation"][used].min(0)
    for name, value in zip("AB", low):
        if value < WARN_SEPARATION:
            yield (
                f"qubit {name} came down to {value:.1f} sigma: near its node, few of its switches "
                "are seen there"
            )
    far = (out["drift_sigma"][used] / out["separation"][used]).max(0)
    for name, value in zip("AB", far):
        if value > _DRIFT_WARN:
            yield (
                f"the blobs of qubit {name} moved by {100 * value:.0f} % of their distance within a "
                "record: its rates may be wrong"
            )
    yield from _left_out(out)
    cut = out["cut_share"][used].mean()
    if cut > 0.05:
        yield f"{100 * cut:.0f} % of the time cut out for glitches"
    if out["doubt"]:
        yield out["doubt"]


def _doubt(out):
    """Why simultaneous switches may not be shared parity switches, empty if nothing speaks for it."""
    why = []
    shared, noise = out["shared_h_hz"], out["shared_noise_hz"]
    if np.isfinite(out["later_hz"]):  # the flip correlation does not mind a delay
        shared, noise = out["later_hz"], out["later_err_hz"]
    gap = shared - out["corr_shared_hz"]
    error = np.hypot(noise, out["corr_shared_err_hz"])
    if abs(gap) > max(3 * error, _DOUBT_SHARE * abs(shared)):
        why.append("coincidences and flip correlation disagree")
    if out["returns"]:
        back, usual = (100 * out[key] for key in ("returning", "returning_expected"))
        why.append(
            f"both qubits take back {back:.0f} % of them within {_VETO_SPANS[-1]} reads, "
            f"{usual:.0f} % expected"
        )
    if not why:
        return ""
    return " and ".join(why) + (
        ": bursts of switches, or weak glitches that look like a switch and return (they also raise "
        "the rates of quiet qubits)"
    )
