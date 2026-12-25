"""Share of parity switches hidden in a short undriven read: a three-state chain fitted to raw I/Q.

States: A (parity A, seen as blob A), B (parity B, seen as blob B) and H (parity B, but the point
lies next to blob A). fH = the share of the switches out of parity A that land in H. A thresholded
record cannot see H, so every read enters with its I/Q point. The likelihood is that of a chain in
continuous time with one approximation: a read during which the state changes is spread evenly over
the line between the two blobs (one change per read). fH is given only when the chain passes its
checks and H loses its parity at the rate of B.

For speed the I/Q plane is cut into cells of CELL noise sigma. The cell average of a Gaussian is a
Gaussian with CELL**2 / 12 added to its variance (Sheppard), so the cells do not bias the widths.
Rates are per second, times in us.

Formulas, assumptions and simulated precision: docs/experiments/hidden_share.md.
"""

import numpy as np
from scipy import optimize
from scipy.linalg import expm
from scipy.special import expit, logit, ndtr
from scipy.stats import chi2

from qicklab.analysis.mixture import fit_two_gaussians

CELL = 0.3  # cell size in units of the noise sigma
MARGIN = 6.0  # the cells reach this many sigma beyond the blobs; reads outside carry no information
SEGMENT = 250  # reads per segment; segments are filtered side by side, each from the steady state
_CHUNK = 4000  # segments filtered at once (memory: about 100 bytes per read)
SEARCH_READS = 300_000  # reads used to find the starting point and the curvature

# Parameters of the chain. Positions are in noise sigma along (u) and across (v) the line from blob
# A to blob B; H is given relative to A; g_ha is given as a ratio to g_ba. su, sv: widths of A and H;
# B is wider by exp(ln_wide).
PARAMETERS = (
    *("ln_g_ab", "logit_fh", "ln_g_ba", "ln_k_bh", "ln_k_hb", "ln_exit_ratio"),
    *("a_u", "a_v", "b_u", "b_v", "h_u", "h_v", "ln_su", "ln_sv", "corr", "ln_wide"),
)
N_PAR = len(PARAMETERS)
_FH, _KBH, _KHB, _EXIT, _HU, _HV, _WIDE = 1, 3, 4, 5, 10, 11, 15
_COMMON = (0, 2, 6, 7, 8, 9, 12, 13, 14, _WIDE)
TWO_STATE = _COMMON  # no H
THREE_STATE = tuple(sorted((*_COMMON, _FH, _KBH, _KHB, _HU, _HV)))  # H loses its parity as B does
FREE_EXIT = tuple(range(N_PAR))  # H goes to A at a rate of its own
_NO_FH, _NO_LEAK = -30.0, -14.0  # values of logit fH and ln k_bh that switch H off

# Twice the gain in ln L that a hidden state must bring. Under "no hidden state" its parameters mean
# nothing, so the textbook chi square does not hold: the threshold comes from simulated records
# without one (docs/experiments/hidden_share.md#false-alarms).
LR_HIDDEN = 25.0
LR_EXIT = 10.8  # one more rate, H to A: the 0.1 % point of chi square with one degree of freedom
P_MODEL = 1e-3  # a check of check_model below this probability: the model is not used
CHECKS = {
    "shape": ("the I/Q cloud has a shape the blobs do not give", "of the reads misplaced"),
    "memory": ("the reads remember more than the chain allows", "correlation between reads"),
    "drift": ("the blobs move from block to block", "sigma rms"),
}
LIMIT_SHIFTS = (0.25, 0.5, 1.0)  # noise sigma between H and its blob, for the limits on fH
LIMIT_DWELL = 10.0  # periods: dwell time in H assumed for those limits
BURSTS_US = (55.0, 142.0, 700.0, 4000.0)  # burst lengths of the detector study
BURST_EVIDENCE = 0.5  # nats that one sensor adds to a search over many sensors


class Record:
    """The reads of one setting as cell numbers, cut into segments of equal length.

    i, q: (blocks, reads), each block without a gap. read_us: length of the ADC window; period_us:
    time from one read to the next.
    """

    def __init__(self, i, q, read_us, period_us):
        xy = np.stack([_spread(np.atleast_2d(np.asarray(v, float))) for v in (i, q)], axis=-1)
        self.read_us, self.period_us = float(read_us), float(period_us)
        length = min(SEGMENT, xy.shape[1])
        per_block = xy.shape[1] // length
        xy = xy[:, : per_block * length]
        self.block = np.repeat(np.arange(len(xy)), per_block)
        flat = xy.reshape(-1, 2)
        self.n_reads = len(flat)
        self.time_s = self.n_reads * self.period_us * 1e-6

        self.center, self.to_sigma, labels = _whitening(flat)
        z = (flat - self.center) @ self.to_sigma.T
        self.start_blobs = np.array([np.median(z[~labels], axis=0), np.median(z[labels], axis=0)])
        lo = self.start_blobs.min(0) - MARGIN
        shape = np.ceil((self.start_blobs.max(0) + MARGIN - lo) / CELL).astype(int)
        index = np.floor((z - lo) / CELL).astype(int)
        inside = np.all((index >= 0) & (index < shape), axis=1)
        self.n_outside = int(np.sum(~inside))
        number = index[:, 0] * shape[1] + index[:, 1]
        used = np.unique(number[inside])  # only cells that hold a read enter the tables
        self.n_cells = len(used)
        cells = np.where(inside, np.searchsorted(used, number), self.n_cells)
        self.cells = cells.reshape(-1, length).T.astype(np.int32)  # (reads, segments)
        self.xy = lo + CELL * (np.stack([used // shape[1], used % shape[1]], axis=-1) + 0.5)

    def subset(self, n_reads):
        """The same record with at most n_reads reads, segments picked evenly."""
        length, n_seg = self.cells.shape
        keep = max(1, int(n_reads // length))
        if keep >= n_seg:
            return self
        pick = np.linspace(0, n_seg - 1, keep).round().astype(int)
        new = object.__new__(Record)
        new.__dict__.update(self.__dict__)
        new.cells, new.block = self.cells[:, pick], self.block[pick]
        new.n_reads = new.cells.size
        new.time_s = new.n_reads * new.period_us * 1e-6
        return new

    def to_iq(self, z):
        """Positions in noise sigma -> I/Q in the units of the data."""
        return self.center + np.asarray(z) @ np.linalg.inv(self.to_sigma).T


def _spread(v):
    """The accumulated samples are whole numbers. Each is spread evenly over its last digit, or the
    count in a cell would depend on how many of these numbers the cell holds."""
    steps = np.diff(np.unique(v.ravel()[:: max(1, v.size // 20_000)]))
    if not len(steps):
        return v
    return v + np.random.default_rng(0).uniform(-0.5, 0.5, v.shape) * steps.min()


def _whitening(xy):
    """(center, matrix, labels): matrix @ (x - center) has unit noise and the two blobs along u."""
    sample = xy[:: max(1, len(xy) // SEARCH_READS)]
    center = np.median(sample, axis=0)
    axis = np.linalg.eigh(np.cov(sample.T))[1][:, 1]
    # the widest direction of the cloud is the line between the blobs only if they are well apart:
    # repeat with the noise found from the first assignment
    to_sigma = np.eye(2)
    for _ in range(3):
        proj = (sample - center) @ to_sigma.T @ axis
        fit = fit_two_gaussians(proj)
        if fit is None:
            raise ValueError("the reads have no spread")
        cut = fit["means"].mean()
        up = proj > cut
        if min(up.sum(), (~up).sum()) < 20:
            raise ValueError("the cloud has one blob: no parity contrast to analyze")
        near = np.abs(proj - np.where(up, *fit["means"][::-1])) < 0.5 * np.diff(fit["means"])[0]
        noise = np.zeros((2, 2))
        for side in (up & near, ~up & near):
            d = sample[side] - np.median(sample[side], axis=0)
            noise += d.T @ d / len(sample[near])
        root = np.linalg.inv(np.linalg.cholesky(noise))
        d = root @ (np.median(sample[up], axis=0) - np.median(sample[~up], axis=0))
        d /= np.linalg.norm(d)
        to_sigma, axis = np.array([d, [-d[1], d[0]]]) @ root, np.array([1.0, 0.0])
    # blobs that overlap cut each other short in `near`: the width along u comes from the last fit
    fit = fit_two_gaussians((sample - center) @ to_sigma[0])
    if fit is None or not fit["two_blobs"]:
        raise ValueError("the cloud has one blob: no parity contrast to analyze")
    sigma = fit["sigmas"].mean()
    to_sigma[0] /= sigma
    labels = (xy - center) @ to_sigma[0] > fit["means"].mean() / sigma
    return center, to_sigma, labels


def rate_matrix(theta):
    """Generator of the chain (1/s), states in the order A, B, H."""
    g_ab, g_ba, k_bh, k_hb = np.exp(np.asarray(theta)[[0, 2, 3, 4]])
    fh, g_ha = expit(theta[_FH]), g_ba * np.exp(theta[_EXIT])
    q = np.array([[0, g_ab * (1 - fh), g_ab * fh], [g_ba, 0, k_bh], [g_ha, k_hb, 0]], float)
    return q - np.diag(q.sum(1))


def steady_state(q):
    p = np.linalg.solve(np.vstack([q.T[:2], np.ones(3)]), [0, 0, 1.0])
    return np.clip(p, 1e-300, None)


def _blobs(theta):
    a, b, h = np.reshape(theta[6:12], (3, 2))
    return np.array([a, b, a + h])


def read_table(theta, rec):
    """M[c, i, j] = P(the read falls in cell c and ends in state j | it starts in state i)."""
    q = rate_matrix(theta) * 1e-6
    tau = rec.read_us
    su, sv, r = np.exp(theta[12]), np.exp(theta[13]), np.tanh(theta[14])
    wide = np.array([1.0, np.exp(theta[_WIDE]), 1.0])
    cov = np.array([[su**2, r * su * sv], [r * su * sv, sv**2]]) + np.eye(2) * CELL**2 / 12
    root = np.linalg.inv(np.linalg.cholesky(cov))
    norm = CELL**2 * np.linalg.det(root) / np.sqrt(2 * np.pi)
    y = rec.xy @ root.T
    blobs = _blobs(theta) @ root.T

    p, stay = expm(q * tau), np.exp(np.diag(q) * tau)
    table = np.empty((len(y), 3, 3))
    line = {}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        w = np.sqrt(wide[i] * wide[j])
        d = (blobs[j] - blobs[i]) / w
        gap = np.hypot(*d)
        if gap < 1e-3:
            d2 = np.sum((y / w - 0.5 * (blobs[i] + blobs[j]) / w) ** 2, axis=1)
            line[i, j] = norm / w**2 / np.sqrt(2 * np.pi) * np.exp(-0.5 * d2)
        else:
            along = (y - blobs[i]) @ d / gap / w
            across2 = np.clip(np.sum((y - blobs[i]) ** 2, axis=1) / w**2 - along**2, 0, None)
            # the difference of two normal integrals, taken in the tail where it loses no digits
            far = along > 0.5 * gap
            hi, lo = np.where(far, gap - along, along), np.where(far, -along, along - gap)
            line[i, j] = norm / w**2 * np.exp(-0.5 * across2) * (ndtr(hi) - ndtr(lo)) / gap
        line[j, i] = line[i, j]
        table[:, i, j], table[:, j, i] = p[i, j] * line[i, j], p[j, i] * line[i, j]
    for i in range(3):
        d2 = np.sum((y - blobs[i]) ** 2, axis=1) / wide[i] ** 2
        table[:, i, i] = stay[i] * norm / wide[i] ** 2 / np.sqrt(2 * np.pi) * np.exp(-0.5 * d2)
        there_and_back = {j: q[i, j] * q[j, i] for j in range(3) if j != i}
        total = sum(there_and_back.values())
        for j, w in there_and_back.items():
            table[:, i, i] += (p[i, i] - stay[i]) * w / total * line[i, j]
    return table


def _step_table(theta, rec):
    """(F, start): F[c] = read_table[c] times the gap up to the next read; the last row is a read
    outside of all cells, which tells nothing about the state."""
    q = rate_matrix(theta)
    gap = expm(q * 1e-6 * (rec.period_us - rec.read_us))
    m = np.concatenate([read_table(theta, rec), expm(q * 1e-6 * rec.read_us)[None]])
    return np.maximum(m @ gap, 1e-300), steady_state(q)


def _filter(cells, f9, start, keep):
    """Forward pass over (reads, segments): (ln L, state before each read, scale of each read)."""
    length, n_seg = cells.shape
    a = np.repeat(start[:, None], n_seg, axis=1)
    before = np.empty((length, 3, n_seg)) if keep else None
    scale = np.empty((length, n_seg))
    for t in range(length):
        f = f9.take(cells[t], axis=0)
        if keep:
            before[t] = a
        a = np.stack([a[0] * f[:, k] + a[1] * f[:, 3 + k] + a[2] * f[:, 6 + k] for k in range(3)])
        scale[t] = a.sum(0)
        a /= scale[t]
    return float(np.log(scale).sum()), before, scale


def _pair_weights(rec, table, start):
    """(ln L, dlnL/dF, dlnL/dstart): one forward-backward pass over the record."""
    n = rec.n_cells + 1
    f9 = table.reshape(n, 9)
    weights, w_start, total = np.zeros((9, n)), np.zeros(3), 0.0
    for s in range(0, rec.cells.shape[1], _CHUNK):
        cells = rec.cells[:, s : s + _CHUNK]
        lnl, before, scale = _filter(cells, f9, start, keep=True)
        total += lnl
        after = np.empty_like(before)
        b = np.ones(before.shape[1:])
        for t in range(len(cells) - 1, -1, -1):
            b = b / scale[t]
            after[t] = b
            f = f9.take(cells[t], axis=0)
            b = np.stack(
                [
                    f[:, 3 * k] * b[0] + f[:, 3 * k + 1] * b[1] + f[:, 3 * k + 2] * b[2]
                    for k in range(3)
                ]
            )
        w_start += b.sum(1)
        flat = cells.ravel()
        for i in range(3):
            for j in range(3):
                pair = (before[:, i] * after[:, j]).ravel()
                weights[3 * i + j] += np.bincount(flat, weights=pair, minlength=n)
    return total, weights.T.reshape(n, 3, 3), w_start


def log_likelihood(theta, rec, free):
    """ln L and its gradient with respect to theta[free]."""
    table, start = _step_table(theta, rec)
    lnl, w, w_start = _pair_weights(rec, table, start)
    grad = np.empty(len(free))
    for k, p in enumerate(free):
        step = np.zeros(N_PAR)
        step[p] = 1e-6
        moved = _step_table(theta + step, rec)
        grad[k] = (np.sum(w * (moved[0] - table)) + w_start @ (moved[1] - start)) / 1e-6
    return lnl, grad


def _bounds(rec):
    """Range of every parameter. A rate above one per read or below 0.01 per record cannot be told
    from the limit."""
    rate = (np.log(0.01 / rec.time_s), np.log(1e6 / rec.read_us))
    share = (logit(1e-4), logit(1 - 1e-4))
    exit_ratio = (np.log(1e-3), np.log(1e4))
    place = list(zip(rec.xy.min(0), rec.xy.max(0)))
    shift = [(-MARGIN, MARGIN)] * 2
    width = (np.log(0.5), np.log(2.0))
    chain = [rate, share, rate, rate, rate, exit_ratio]
    return [*chain, *place, *place, *shift, width, width, (-1, 1), width]


def _scales(theta, rec):
    """Rough standard errors, for the conditioning of the search: one over the square root of the
    number of times that the chain took the path, or of the number of reads."""
    q, p = rate_matrix(theta), steady_state(rate_matrix(theta))
    share = expit(theta[_FH])
    out = p[0] * -q[0, 0]
    paths = [out, out * share * (1 - share), p[1] * q[1, 0], p[1] * q[1, 2], p[2] * q[2, 1]]
    counts = [*np.array([*paths, p[2] * q[2, 0]]) * rec.time_s, *np.repeat(p, 2) * rec.n_reads]
    return 1 / np.sqrt(np.maximum([*counts, *[rec.n_reads] * 4], 1.0))


def maximize(theta, rec, free, max_iter=200):
    """(theta, ln L) at the maximum over theta[free], the other parameters held."""
    theta = np.array(theta, float)
    free = list(free)
    scale = _scales(theta, rec)[free]
    bounds = np.array(_bounds(rec))[free]
    x0 = np.clip(theta[free], bounds[:, 0], bounds[:, 1])

    def cost(u):
        theta[free] = x0 + scale * u
        lnl, grad = log_likelihood(theta, rec, free)
        return -lnl, -grad * scale

    res = optimize.minimize(
        cost,
        np.zeros(len(free)),
        jac=True,
        method="L-BFGS-B",
        bounds=(bounds - x0[:, None]) / scale[:, None],
        options={"maxiter": max_iter, "maxcor": 20, "ftol": 0.0, "gtol": 0.1},
    )
    theta[free] = x0 + scale * res.x
    return theta, -float(res.fun)


def _start(rec):
    b = rec.start_blobs
    rate = np.log(0.03e6 / rec.period_us)
    return np.array([rate, _NO_FH, rate, _NO_LEAK, rate, 0, *b[0], *b[1], *[0] * 6], float)


def _swap_blobs(theta):
    out = np.array(theta)
    out[[0, 2]], out[6:10] = theta[[2, 0]], theta[[8, 9, 6, 7]]
    out[12:14] += theta[_WIDE]
    out[_WIDE] = -theta[_WIDE]
    return out


def _slow_axis(rec, side):
    """Direction in which consecutive reads of one blob move together: the line from A to H."""
    xy = np.vstack([rec.xy, [np.nan, np.nan]])  # the last row: a read outside of all cells
    far, near = rec.start_blobs[1 - side], rec.start_blobs[side]
    in_blob = np.hypot(*(xy - near).T) < 0.5 * np.hypot(*(far - near))
    pair = in_blob[rec.cells[:-1]] & in_blob[rec.cells[1:]]
    first, second = xy[rec.cells[:-1][pair]], xy[rec.cells[1:][pair]]
    both = (first - first.mean(0)).T @ (second - second.mean(0))
    return np.linalg.eigh(both + both.T)[1][:, 1]


def fit_three_states(rec, two):
    """(theta, ln L) of the best chain with a hidden state, from the best chain without one.

    Either blob can have the hidden state next to it, on either side: four short searches on a part
    of the record, the best two carried on, the better one refined on all of it.
    """
    part = rec.subset(SEARCH_READS // 3)
    trials = []
    for side in (0, 1):
        axis = _slow_axis(part, side)
        for sign in (1.0, -1.0):
            theta = _swap_blobs(two) if side else np.array(two)
            theta[[_FH, _KBH, _KHB]] = 0.0, theta[0], theta[2]
            theta[[_HU, _HV]] = sign * axis
            trials.append(maximize(theta, part, THREE_STATE, max_iter=10))
    trials.sort(key=lambda trial: -trial[1])
    trials = [maximize(theta, part, THREE_STATE) for theta, _ in trials[:2]]
    return maximize(max(trials, key=lambda trial: trial[1])[0], rec, THREE_STATE)


def covariance(theta, rec, free):
    """Covariance (N_PAR, N_PAR) of theta from the curvature of ln L over theta[free], on a part of
    a long record; None when ln L has no maximum there: the record does not fix the parameters."""
    part = rec.subset(SEARCH_READS)
    free = list(free)
    step = 0.3 * _scales(theta, part)[free]
    hess = np.empty((len(free), len(free)))
    for k, p in enumerate(free):
        up, down = np.array(theta), np.array(theta)
        up[p] += step[k]
        down[p] -= step[k]
        ahead, back = (log_likelihood(x, part, free)[1] for x in (up, down))
        hess[k] = (ahead - back) / (2 * step[k])
        if p <= _EXIT:  # the scale bends (ln, logit): without the slope, zero for the whole record
            bend = 1 - 2 * expit(theta[_FH]) if p == _FH else 1.0
            hess[k, k] -= 0.5 * bend * (ahead + back)[k]
    hess = -0.5 * (hess + hess.T) * rec.n_reads / part.n_reads
    size = np.sqrt(np.clip(np.diag(hess), 0, None))
    if not size.all() or np.linalg.eigvalsh(hess / np.outer(size, size))[0] <= 1e-9:
        return None
    cov = np.zeros((N_PAR, N_PAR))
    cov[np.ix_(free, free)] = np.linalg.inv(hess)
    return cov


def _share_at_fall(theta, lnl, rec, free, step, fall):
    """fH on one side of its best value (sign of step) at which ln L, maximized over the other free
    parameters, has dropped by `fall`; 0 or 1 when it does not drop that far."""
    rest = [p for p in free if p != _FH]
    best = float(expit(theta[_FH]))
    trial = np.array(theta)
    for _ in range(8):
        share = float(np.clip(best + step, 1e-4, 1 - 1e-4))
        trial[_FH] = logit(share)
        trial, lnl_trial = maximize(trial, rec, rest)
        drop = max(lnl - lnl_trial, 1e-3)
        if share != best + step and drop < fall:
            return round(share)
        if abs(drop - fall) < 0.1 * fall:
            break
        # the root of the drop is nearly linear in fH
        step = (share - best) * float(np.clip(np.sqrt(fall / drop), 0.2, 5.0))
    return float(np.clip(best + step, 0, 1))


def share_limit(rec, two, shift, dwell_us):
    """95 % upper limit on fH for a hidden state `shift` noise sigma from its blob toward the other
    one, with the dwell time dwell_us and no exchange with visible B; the weaker of the limits for
    the two blobs. two: the best chain without a hidden state."""
    limits = []
    free = tuple(sorted((*_COMMON, _FH)))
    for side in (0, 1):
        theta = _swap_blobs(two) if side else np.array(two)
        leave = max(1e6 / dwell_us - np.exp(theta[2]), 1.0)
        theta[[_FH, _KHB]] = logit(0.01), np.log(leave)
        theta[_HU] = shift * np.sign(theta[8] - theta[6])
        theta, lnl = maximize(theta, rec, free)
        limits.append(_share_at_fall(theta, lnl, rec, free, 0.03, 0.5 * chi2.ppf(0.90, 1)))
    return max(limits)


def check_model(theta, rec, n_free):
    """Tests of a fitted chain on the one-step predictions it makes for its own record.

    Every read is compared with what the reads before it predict, so under the right model the
    deviations have mean zero and no memory. Returns {name: (p value, size of the misfit)}:
    shape: chi square of the counts per cell (a further blob, wrong noise); size: share of reads in
    the wrong cell beyond the statistical part.
    memory: correlation of the deviation with the ones 1 to 128 reads before (a further time scale);
    size: the largest correlation.
    drift: mean deviation per block, of both blobs together and of their distance; size: rms motion
    of a blob in noise sigma beyond the statistical part.
    """
    table, start = _step_table(theta, rec)
    f9 = table.reshape(-1, 9)
    read = read_table(theta, rec).sum(2)  # P(cell | state before the read)
    kept = read.sum(0)
    mean = (rec.xy.T @ read) / kept  # (2, 3): mean position for each state
    seen, expected = np.zeros(rec.n_cells), np.zeros(rec.n_cells)
    lags = 2 ** np.arange(8)
    lags = lags[lags < len(rec.cells) // 2]
    products, squares = np.zeros((2, len(lags))), np.zeros((2, len(lags)))
    blocks = np.unique(rec.block, return_inverse=True)[1]
    n_blocks = blocks.max() + 1
    sums, powers, leverage = np.zeros((4, n_blocks)), np.zeros((4, n_blocks)), np.zeros(n_blocks)
    xy = np.vstack([rec.xy, [0, 0]])
    for s in range(0, rec.cells.shape[1], _CHUNK):
        cells = rec.cells[:, s : s + _CHUNK]
        before = _filter(cells, f9, start, keep=True)[1]
        inside = cells < rec.n_cells
        seen += np.bincount(cells[inside], minlength=rec.n_cells)
        expected += read @ (before * inside[:, None]).sum((0, 2))
        r = np.stack([np.where(inside, xy[cells, k] - mean[k] @ before, 0.0) for k in (0, 1)])
        for n, lag in enumerate(lags):
            pair = r[:, lag:] * r[:, :-lag]
            products[:, n] += pair.sum((1, 2))
            squares[:, n] += (pair**2).sum((1, 2))
        # blobs that move apart: the sign of the deviation follows the blob of the reads before
        side = (before[:, 1] - before[:, 0] - before[:, 2]) * inside
        block = blocks[s : s + _CHUNK]
        leverage += np.bincount(block, (side**2).sum(0), minlength=n_blocks)
        for k, series in enumerate((*r, *(r * side))):
            sums[k] += np.bincount(block, series.sum(0), minlength=n_blocks)
            powers[k] += np.bincount(block, (series**2).sum(0), minlength=n_blocks)

    big = expected >= 10
    seen = np.append(seen[big], seen[~big].sum())
    n_inside = seen.sum()
    expected = np.append(expected[big], n_inside - expected[big].sum())
    use = expected > 5
    chi_shape = np.sum((seen - expected)[use] ** 2 / expected[use])
    dof = max(use.sum() - 1 - n_free, 1)
    z2_memory = np.sum(products**2 / squares)
    z2_drift = np.sum(sums**2 / powers)
    weight = np.stack([np.full(n_blocks, rec.n_reads / n_blocks)] * 2 + [leverage] * 2)
    excess = np.sum(np.mean((sums**2 - powers) / weight**2, axis=1))
    return {
        "shape": (chi2.sf(chi_shape, dof), np.sqrt(max(chi_shape - dof, 0) / n_inside)),
        "memory": (
            chi2.sf(z2_memory, products.size),
            np.abs(products / rec.n_reads).max(),
        ),
        "drift": (
            chi2.sf(z2_drift, 4 * n_blocks - 4) if n_blocks > 1 else 1.0,
            np.sqrt(max(excess, 0.0)),
        ),
    }


def burst_cost(theta, rec, burst_us, evidence=BURST_EVIDENCE, n_sim=2000, seed=0):
    """How many times more switches a burst of parity switching needs in this read than for a
    reader that sees every switch.

    The burst adds n switches on average, spread evenly over burst_us at a known time, on top of
    the steady switching. Counted is the n at which the mean log-likelihood ratio (burst against
    steady switching) reaches `evidence` nats per sensor; inf when 128 times more is not enough. The
    reads are simulated from the fitted chain, on 16 time steps per period.
    """
    rng = np.random.default_rng(seed)
    period, sub, phases = rec.period_us, 16, 4
    before, after = 20, 60  # reads before and after the burst
    length = before + int(np.ceil(burst_us / period)) + 1 + after
    dt = period / sub
    begin = (before + np.arange(phases) / phases) * period
    edges = np.arange(length * sub + 1) * dt
    inside = np.diff(np.clip(edges, begin[:, None], begin[:, None] + burst_us), axis=1) / burst_us
    per_read = inside.reshape(phases, length, sub).sum(2)  # share of the burst in each period
    group = np.repeat(np.arange(phases), n_sim // phases)
    blobs, start = _blobs(theta), steady_state(rate_matrix(theta))
    noise = np.exp(theta[12:14])  # the small tilt of the noise ellipse is left out
    wide = np.exp(theta[_WIDE] * np.array([0, 1, 0]))
    n_read_steps = rec.read_us / dt
    weight = np.clip(n_read_steps - np.arange(sub), 0, 1) / n_read_steps
    lo, shape = rec.xy.min(0), np.round(np.ptp(rec.xy, axis=0) / CELL).astype(int) + 1
    grid = object.__new__(Record)
    grid.__dict__.update(rec.__dict__)
    grid.xy = lo + CELL * np.stack(np.divmod(np.arange(shape.prod()), shape[1]), axis=-1)
    grid.n_cells = len(grid.xy)

    def boosted(extra):  # theta with `extra` more parity switches per second from every state
        out = np.array(theta)
        out[[0, 2]] = np.log(np.exp(theta[[0, 2]]) + extra)
        out[_EXIT] = np.log((np.exp(theta[2] + theta[_EXIT]) + extra) / np.exp(out[2]))
        return out

    def information(n):
        steps = {}
        for x in np.unique(inside):
            p = expm(rate_matrix(boosted(n * x / dt * 1e6)) * dt * 1e-6)
            steps[x] = p.cumsum(1)
        state = np.searchsorted(start.cumsum(), rng.random(len(group))).clip(max=2)
        xy = np.empty((length, len(group), 2))
        for t in range(length):
            total, width = np.zeros((len(group), 2)), wide[state, None]
            for s in range(sub):
                total += weight[s] * blobs[state]
                cum = np.stack([steps[x] for x in inside[:, t * sub + s]])[group, state]
                state = (rng.random(len(group))[:, None] > cum[:, :2]).sum(1)
            xy[t] = total + rng.normal(size=total.shape) * noise * width
        index = np.floor((xy - lo) / CELL + 0.5).astype(int)
        ok = np.all((index >= 0) & (index < shape), axis=2)
        cells = np.where(ok, index[..., 0] * shape[1] + index[..., 1], grid.n_cells)
        tables = {
            x: _step_table(boosted(n * x / period * 1e6), grid)[0].reshape(-1, 9)
            for x in np.unique(per_read)
        }
        lnl = []
        for burst in (True, False):
            a, total = np.repeat(start[:, None], len(group), axis=1), 0.0
            for t in range(length):
                f = np.empty((len(group), 9))
                for g in range(phases):
                    x = per_read[g, t] if burst else 0.0
                    f[group == g] = tables[x][cells[t, group == g]]
                a = np.stack([sum(a[i] * f[:, 3 * i + k] for i in range(3)) for k in range(3)])
                scale = a.sum(0)
                a /= scale
                total += np.log(scale).mean()
            lnl.append(total)
        return lnl[0] - lnl[1]

    q = rate_matrix(theta)
    steady = start @ (q[:, 0] * [0, 1, 1] + [q[0, 1] + q[0, 2], 0, 0]) * burst_us * 1e-6
    ns = np.geomspace(1e-3, 1e3, 400)
    ideal = (steady + ns) * np.log1p(ns / steady) - ns  # Poisson, every switch seen
    n_ideal = np.exp(np.interp(np.log(evidence), np.log(ideal), np.log(ns)))
    lower = None
    for ratio in 2.0 ** np.arange(8):
        info = max(information(n_ideal * ratio), 1e-9)
        if info >= evidence:
            if lower is None:
                return 1.0
            return float(ratio / 2 * 2 ** (np.log(evidence / lower) / np.log(info / lower)))
        lower = info
    return np.inf


def _without_zeros(theta, rec, free):
    """`free` without the paths that the chain took less than once in the record: their rate is
    zero within its error, and ln L is flat in its logarithm."""
    time_in = steady_state(rate_matrix(theta)) * rec.time_s
    g_ab, k_bh, k_hb = np.exp(np.asarray(theta)[[0, _KBH, _KHB]])
    share = expit(theta[_FH])
    events = {
        _KBH: time_in[1] * k_bh,
        _KHB: time_in[2] * k_hb,
        _FH: time_in[0] * g_ab * min(share, 1 - share),
    }
    return tuple(p for p in free if events.get(p, 1.0) >= 1.0)


def _choose(rec, two, lnl_two, out):
    """(verdict, theta, ln L, free, covariance) of the chain that the likelihood asks for: "none",
    "hidden", "level", or "unclear" with the two-state chain when the third state is not fixed."""
    theta, lnl = fit_three_states(rec, two)
    out["lr"] = 2 * (lnl - lnl_two)
    plain = (two, lnl_two, TWO_STATE, covariance(two, rec, TWO_STATE))
    if out["lr"] < LR_HIDDEN:
        return "none", *plain
    loose, lnl_loose = maximize(theta, rec, FREE_EXIT)
    out["exit_lr"], out["exit_ratio"] = 2 * (lnl_loose - lnl), float(np.exp(loose[_EXIT]))
    verdict, free = "hidden", THREE_STATE
    if out["exit_lr"] > LR_EXIT:
        verdict, theta, lnl, free = "level", loose, lnl_loose, FREE_EXIT
    free = _without_zeros(theta, rec, free)
    cov = covariance(theta, rec, free)
    dwell_us = -1e6 / rate_matrix(theta)[2, 2]
    if cov is None:
        out["reason"] = "a third state fits better, but the record does not fix its place and rates"
    if dwell_us < rec.read_us:
        out["reason"] = (
            f"a third state fits better, but it lives {dwell_us:.2g} us, less than a read: single "
            "odd reads, as noise with tails gives them"
        )
    if out["reason"]:
        return "unclear", *plain
    return verdict, theta, lnl, free, cov


def analyze_hidden_share(i, q, read_us, period_us):
    """fH, exchange rate and dwell time of the hidden state from the reads of one setting.

    i, q: (blocks, reads). Returns a flat dict. verdict: "hidden" (fH with its 95 % interval),
    "none" (fh_limit, one 95 % limit for each of LIMIT_SHIFTS), "level" (a third state that leaves to
    A at another rate than the parity switches: no hidden parity), "unclear" (a check of the model
    fails, or the record does not fix the third state: `reason`; the numbers are those of the chain
    without a third state) or "failed" (no fit at all: `reason`).
    """
    nan = np.nan
    names = ("fh", "fh_lo", "fh_hi", "exchange_hz", "exchange_err_hz", "dwell_us", "dwell_err_us",
             "rate_ab_hz", "rate_ab_err_hz", "rate_ba_hz", "rate_ba_err_hz", "separation_sigma",
             "width_ratio", "hidden_shift_sigma", "exit_ratio", "exit_lr", "lr")  # fmt: skip
    out = {"verdict": "failed", "reason": "", **dict.fromkeys(names, nan)}
    for name in CHECKS:
        out[f"check_{name}_p"] = out[f"check_{name}_size"] = nan
    out["fh_limit"] = np.full(len(LIMIT_SHIFTS), nan)
    out["burst_cost"] = np.full(len(BURSTS_US), nan)
    out["blobs_i"], out["blobs_q"] = np.full(3, nan), np.full(3, nan)
    try:
        rec = Record(i, q, read_us, period_us)
    except (ValueError, np.linalg.LinAlgError) as err:
        out["reason"] = str(err)
        return out
    two, lnl_two = maximize(_start(rec), rec, TWO_STATE)
    verdict, theta, lnl, free, cov = _choose(rec, two, lnl_two, out)

    failed = []
    for name, (p, size) in check_model(theta, rec, len(free)).items():
        out[f"check_{name}_p"], out[f"check_{name}_size"] = float(p), float(size)
        if p < P_MODEL:
            says, unit = CHECKS[name]
            failed.append(f"{says} (p = {p:.1g}, {size:.2g} {unit})")
    if failed:
        out["reason"] = "; ".join([out["reason"]] * bool(out["reason"]) + failed)
        if verdict in ("hidden", "level"):
            theta, lnl, free, cov = two, lnl_two, TWO_STATE, covariance(two, rec, TWO_STATE)
        verdict = "unclear"
    if cov is None:
        out["reason"] = "; ".join(["the switching rates are not fixed by this record", *failed])
        return out
    out["verdict"] = verdict

    # the search stops a fraction of a standard error short along flat directions: one Newton step
    step = np.zeros(N_PAR)
    step[list(free)] = cov[np.ix_(free, free)] @ log_likelihood(theta, rec, free)[1]
    lnl_step = log_likelihood(theta + step, rec, ())[0]
    if lnl_step > lnl:
        theta, lnl = theta + step, lnl_step
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    rate = np.exp(theta[:5])
    slope = np.eye(N_PAR)[0]
    if verdict == "level":  # what goes to the third state keeps its parity
        rate[0] *= 1 - expit(theta[_FH])
        slope[_FH] = -expit(theta[_FH])
    out.update(rate_ab_hz=rate[0], rate_ab_err_hz=rate[0] * float(np.sqrt(slope @ cov @ slope)))
    out.update(rate_ba_hz=rate[2], rate_ba_err_hz=rate[2] * se[2])
    sigma, wide = np.exp(theta[12:14]), np.exp(theta[_WIDE])
    out["width_ratio"] = float(wide)
    out["separation_sigma"] = float(
        np.hypot(*((theta[8:10] - theta[6:8]) / sigma)) / np.sqrt((1 + wide**2) / 2)
    )
    blobs = rec.to_iq(_blobs(theta))
    if free is TWO_STATE:
        blobs[2] = nan
    else:
        out["hidden_shift_sigma"] = float(np.hypot(*(theta[10:12] / sigma)))
        once = 1 / (steady_state(rate_matrix(theta))[1] * rec.time_s)  # one exchange in the record
        out.update(exchange_hz=rate[3], exchange_err_hz=max(rate[3] * se[3], once))
        to_a = rate[2] * np.exp(theta[_EXIT])
        leave = rate[4] + to_a
        slope = np.zeros(N_PAR)
        slope[[2, _KHB, _EXIT]] = to_a / leave, rate[4] / leave, to_a / leave
        out["dwell_us"] = 1e6 / leave
        out["dwell_err_us"] = 1e6 / leave * float(np.sqrt(slope @ cov @ slope))
    out["blobs_i"], out["blobs_q"] = blobs[:, 0], blobs[:, 1]
    if verdict == "none":
        out["fh_limit"] = np.array(
            [share_limit(rec, theta, shift, LIMIT_DWELL * period_us) for shift in LIMIT_SHIFTS]
        )
    if verdict == "hidden":
        out["fh"] = share = float(expit(theta[_FH]))
        step = 1.96 * share * (1 - share) * se[_FH] or 0.01
        fall = 0.5 * chi2.ppf(0.95, 1)
        out["fh_lo"] = _share_at_fall(theta, lnl, rec, free, -step, fall)
        out["fh_hi"] = _share_at_fall(theta, lnl, rec, free, step, fall)
    if verdict in ("none", "hidden"):
        out["burst_cost"] = np.array([burst_cost(theta, rec, t) for t in BURSTS_US])
    return out
