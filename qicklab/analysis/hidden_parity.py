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

import copy
from itertools import permutations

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
_PLACES = (6, 7, 8, 9)  # positions of A and B
THREE_STATE = tuple(sorted((*_COMMON, _FH, _KBH, _KHB, _HU, _HV)))  # H loses its parity as B does
FREE_EXIT = tuple(range(N_PAR))  # H goes to A at a rate of its own
_NO_FH, _NO_LEAK = -30.0, -14.0  # values of logit fH and ln k_bh that switch H off

# Twice the gain in ln L that a hidden state must bring. Under "no hidden state" its parameters mean
# nothing, so the textbook chi square does not hold: the threshold comes from simulated records
# without one (docs/experiments/hidden_share.md#false-alarms).
LR_HIDDEN = 25.0
LR_EXIT = 10.8  # one more rate, H to A: the 0.1 % point of chi square with one degree of freedom
# Starts of the search for H: rate out of A over the rate out of its blob, fH, share of the exchange
# in the rate out of B. All of them keep the rates out of the blobs that the chain without H finds.
STARTS = ((1.5, 0.5, 0.1), (1.5, 0.5, 0.6), (4.0, 0.5, 0.1))
START_SHIFT = 0.6  # noise sigma from A to H at the start
RESTART_GAIN = 5.0  # 2 ln L that a restart may gain on the maximum found before
EXIT_NEAR = (
    3.0  # H to A within this factor of B to A: a level and a hidden parity are not told apart
)
RATES_LR = 10 * LR_HIDDEN  # beyond this the switching rates of a chain without H are not given
# A check of check_model fails when its probability is below P_MODEL and the misfit could matter. For
# a chain with a third state: when chi square of the misfit is more than MISFIT times the 2 ln L that
# the third state gains, for then the same cause may have made that state. For a chain without one:
# when the misfit is larger than the size given here.
P_MODEL = 1e-3
MISFIT = 0.1
CHECKS = {
    "shape": ("the I/Q cloud has a shape the blobs do not give", "of the reads misplaced", 0.0),
    "memory": ("the reads remember more than the chain allows", "correlation between reads", 0.0),
    "drift": ("the blobs move within a block", "sigma rms", 0.03),
}
PIECES = 5  # parts of a block between which a drift within the block is looked for
STRETCH_MAX = 0.03  # rms change of the blob distance between blocks: the offset charge has moved
STRETCH_READS = 1000  # reads that both blobs of a block need before their distance is used
LIMIT_SHIFTS = (0.25, 0.5, 1.0)  # noise sigma between H and its blob, for the limits on fH
LIMIT_DWELLS = (5.0, 50.0)  # periods: dwell times in H for those limits; the weaker limit is given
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
        self.free_blocks = 1  # blocks whose blob positions were fitted: 1 for one common position
        self._sort_into_cells(z.reshape(-1, length, 2))

    def _sort_into_cells(self, z):
        """z: (segments, reads, 2) in noise sigma."""
        self.z = z
        length, z = z.shape[1], z.reshape(-1, 2)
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
        return self.segments(np.linspace(0, n_seg - 1, keep).round().astype(int))

    def segments(self, pick):
        """The same record with the picked segments only."""
        new = copy.copy(self)
        new.z, new.cells, new.block = self.z[pick], self.cells[:, pick], self.block[pick]
        new.n_reads = new.cells.size
        new.time_s = new.n_reads * new.period_us * 1e-6
        return new

    def moved(self, z, free_blocks):
        """The same record with other positions of the reads."""
        new = copy.copy(self)
        new.free_blocks = free_blocks
        new._sort_into_cells(z)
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


def maximize(theta, rec, free, max_iter=200, tol=0.0):
    """(theta, ln L) at the maximum over theta[free], the other parameters held. tol: gain in ln L
    per step at which the search may stop."""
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
        # ftol is relative, and a read has a ln L of about -6
        options={"maxiter": max_iter, "maxcor": 20, "ftol": tol / (6 * rec.n_reads), "gtol": 0.1},
    )
    theta[free] = x0 + scale * res.x
    return theta, -float(res.fun)


def _climb(theta, rec, free, cov, enough=-np.inf, max_iter=15):
    """maximize() from a start near the maximum with a known covariance: Newton steps, with the
    curvature corrected on the way (BFGS). Stops when less than 0.02 is left to gain in ln L, or when
    ln L will not reach `enough`. When the steps get stuck, maximize() takes over."""
    theta, free = np.array(theta, float), list(free)
    low, high = np.array(_bounds(rec))[free].T
    inverse = cov[np.ix_(free, free)]
    x = theta[free] = np.clip(theta[free], low, high)
    lnl, grad = log_likelihood(theta, rec, free)
    for _ in range(max_iter):
        step = inverse @ grad
        gain = 0.5 * grad @ step
        if gain < 0.02 or lnl + 3 * gain < enough:
            return theta, lnl
        for part in (1.0, 0.25, 0.05):
            trial = np.array(theta)
            trial[free] = np.clip(x + part * step, low, high)
            lnl_trial, grad_trial = log_likelihood(trial, rec, free)
            if lnl_trial > lnl:
                break
        else:
            break
        s, y = trial[free] - x, grad - grad_trial
        if s @ y > 0:
            left = np.eye(len(free)) - np.outer(s, y) / (s @ y)
            inverse = left @ inverse @ left.T + np.outer(s, s) / (s @ y)
        theta, x, lnl, grad = trial, trial[free], lnl_trial, grad_trial
    return maximize(theta, rec, free, tol=0.03)


def _start(rec):
    b = rec.start_blobs
    rate = np.log(0.03e6 / rec.period_us)
    return np.array([rate, _NO_FH, rate, _NO_LEAK, rate, 0, *b[0], *b[1], *[0] * 6], float)


def _swap_blobs(theta):
    """A chain without H with the names of A and B exchanged."""
    out = np.array(theta)
    out[[0, 2]], out[6:10] = theta[[2, 0]], theta[[8, 9, 6, 7]]
    out[12:14] += theta[_WIDE]
    out[_WIDE] = -theta[_WIDE]
    return out


def _renamed(theta, order):
    """The same chain with other names: the states order (0 A, 1 B, 2 H) are now called A, B, H. It
    needs a free exit from H."""
    order = list(order)
    q = np.log(np.maximum(rate_matrix(theta)[np.ix_(order, order)], 1e-9))
    a, b, h = _blobs(theta)[order]
    ln_width = np.array([0, theta[_WIDE], 0])[order]
    out = np.array(theta)
    out[[0, 2, _KBH, _KHB]] = np.logaddexp(q[0, 1], q[0, 2]), q[1, 0], q[1, 2], q[2, 1]
    out[_FH], out[_EXIT] = q[0, 2] - q[0, 1], q[2, 0] - q[1, 0]
    out[6:12] = *a, *b, *(h - a)
    out[12:14] += ln_width[0]
    out[_WIDE] = ln_width[1] - ln_width[0]
    return out


def _as_level(theta):
    """The chain with the names of a level: the two states that lie closest together are A and H, A
    the one with more reads. All six rates are free, so ln L does not know the names."""
    blobs, reads = _blobs(theta), steady_state(rate_matrix(theta))
    i, j = min(((0, 1), (0, 2), (1, 2)), key=lambda k: np.hypot(*(blobs[k[0]] - blobs[k[1]])))
    if reads[i] < reads[j]:
        i, j = j, i
    return _renamed(theta, (i, 3 - i - j, j))


def _as_in(other, theta):
    """The chain with the names under which its blobs lie closest to those of `other`."""
    names = [_renamed(theta, order) for order in permutations(range(3))]
    return min(names, key=lambda x: np.sum((_blobs(x) - _blobs(other)) ** 2))


def _h_near_a(theta):
    a, b, h = _blobs(theta)
    return np.hypot(*(h - a)) < np.hypot(*(h - b))


def align(rec, theta):
    """(record, motion, stretch): every block shifted, turned and scaled so that its blobs lie on
    those of theta.

    A drift of phase, gain or offset moves the blobs from block to block. The positions of A and B are
    fitted to every block, the other parameters held; H moves with A. This costs fH no precision to
    first order: a common shift of all blocks is left free in the later fit. motion: rms
    displacement of a blob in noise sigma. stretch: rms relative change of the distance A to B, which
    a drift of the offset charge gives. Both without the statistical part.
    """
    numbers = np.unique(rec.block)
    if len(numbers) < 2:
        return rec, 0.0, 0.0
    plane = np.array([1, 1j])
    z = rec.z @ plane
    a, b = theta[6:8] @ plane, theta[8:10] @ plane
    out, shifts, weights, ratios, errors = np.empty_like(z), [], [], [], []
    for number in numbers:
        pick = rec.block == number
        fit = maximize(theta, rec.segments(pick), _PLACES, tol=0.01)[0]
        shift = np.array([fit[6:8] @ plane - a, fit[8:10] @ plane - b])
        n_b = np.sum(np.abs(z[pick] - b) < np.abs(z[pick] - a))
        n = np.array([z[pick].size - n_b, n_b])
        if n.min() >= STRETCH_READS:
            ratio = 1 + (shift[1] - shift[0]) / (b - a)
            out[pick] = a + (z[pick] - a - shift[0]) / ratio
            ratios.append(abs(ratio))
            errors.append(np.sum(1 / n) / abs(b - a) ** 2)
        else:  # one blob was hardly visited: its distance to the other one is not known
            out[pick] = z[pick] - n @ shift / n.sum()
        shifts.extend(shift[n > 0])
        weights.extend(n[n > 0])
    motion2 = (np.array(weights) @ np.abs(shifts) ** 2 - 2 * len(weights)) / np.sum(weights)
    stretch2 = np.mean((np.array(ratios) - 1) ** 2 - errors) if ratios else 0.0
    new = rec.moved(np.stack([out.real, out.imag], axis=-1), len(numbers))
    return new, float(np.sqrt(max(motion2, 0))), float(np.sqrt(max(stretch2, 0)))


def _slow_axis(rec, side):
    """Direction in which consecutive reads of one blob move together: the line from A to H."""
    xy = np.vstack([rec.xy, [np.nan, np.nan]])  # the last row: a read outside of all cells
    far, near = rec.start_blobs[1 - side], rec.start_blobs[side]
    in_blob = np.hypot(*(xy - near).T) < 0.5 * np.hypot(*(far - near))
    pair = in_blob[rec.cells[:-1]] & in_blob[rec.cells[1:]]
    first, second = xy[rec.cells[:-1][pair]], xy[rec.cells[1:][pair]]
    both = (first - first.mean(0)).T @ (second - second.mean(0))
    return np.linalg.eigh(both + both.T)[1][:, 1]


def _hidden_start(two, side, shift, start):
    """The chain `two` with a hidden state next to its blob A (side 0) or B (1), one of STARTS.

    With h the share of H in the reads of blob A, a and b the rates out of the two blobs, x the ratio
    g_ab / a and y = k_bh / b, these rates are kept by g_ba = b (1 - y),
    h = a (x - 1 + y) / (x a + b (1 - y)) and h k_hb = a - (1 - h) x a (1 - fH). The mean position of
    the blob is kept as well.
    """
    x, fh, y = start
    theta = _swap_blobs(two) if side else np.array(two)
    a, b = np.exp(theta[[0, 2]])
    h = a * (x - 1 + y) / (x * a + b * (1 - y))
    fh = max(fh, 1 - 0.8 / ((1 - h) * x))  # or k_hb would be negative
    k_hb = a * (1 - (1 - h) * x * (1 - fh)) / h
    theta[[0, 2, _KBH, _KHB]] = np.log([x * a, b * (1 - y), b * y, k_hb])
    theta[_FH] = logit(fh)
    theta[6:8] -= h * shift
    theta[[_HU, _HV]] = shift
    return theta


def fit_three_states(part, two):
    """(near, far, settled): the best chains (theta, ln L) with a hidden state, from the chain
    without one; near: H lies nearer to A than to B, far: nearer to B. Either can be None.

    Either blob can have the hidden state next to it, on either side: short searches from all STARTS
    for the four cases, the better two cases carried on from their best start. Then the rates of the
    best chain are replaced by those of the other starts and the search is repeated. settled: False
    when even a second round of restarts found a better maximum.
    """
    cases = []
    for side in (0, 1):
        shift = START_SHIFT * _slow_axis(part, side)
        for sign in (1.0, -1.0):
            tries = [
                (
                    *maximize(_hidden_start(two, side, sign * shift, x), part, THREE_STATE, 5),
                    side,
                    k,
                )
                for k, x in enumerate(STARTS)
            ]
            cases.append(max(tries, key=lambda t: t[1]))
    cases.sort(key=lambda t: -t[1])
    cases = [(*maximize(t[0], part, THREE_STATE, tol=0.03), *t[2:]) for t in cases[:2]]
    for _ in range(2):
        theta, lnl, side, kind = max(cases, key=lambda t: t[1])
        again = []
        for k, x in enumerate(STARTS):
            if k != kind:
                start = _hidden_start(two, side, theta[[_HU, _HV]], x)
                again.append((*maximize(start, part, THREE_STATE, tol=0.03), side, k))
        cases += again
        settled = 2 * (max(t[1] for t in again) - lnl) < RESTART_GAIN
        if settled:
            break
    best = [None, None]
    for theta, lnl, *_ in cases:
        far = int(not _h_near_a(theta))
        if best[far] is None or lnl > best[far][1]:
            best[far] = theta, lnl
    return *best, settled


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


def _held(cov, p):
    """The covariance when parameter p is held."""
    return cov - np.outer(cov[p], cov[p]) / cov[p, p] if cov[p, p] else cov


def _share_at_fall(theta, lnl, rec, free, cov, step, fall):
    """fH on one side of its best value (sign of step) at which ln L, maximized over the other free
    parameters, has dropped by `fall`; 0 or 1 when it does not drop that far. step: first guess."""
    rest, held = [p for p in free if p != _FH], _held(cov, _FH)
    slope = cov[_FH] / cov[_FH, _FH] if cov[_FH, _FH] else np.eye(N_PAR)[_FH]
    best, edge = float(expit(theta[_FH])), 1 - 1e-4 if step > 0 else 1e-4
    share = best + (np.sign(step) * min(abs(step), 0.5 * abs(edge - best)))
    inside, near, outside = (best, 0.0), theta, None  # (fH, root of the drop: 1 at the limit)
    for _ in range(12):
        trial = near + slope * (logit(share) - near[_FH])
        trial, lnl_trial = _climb(trial, rec, rest, held)
        root = np.sqrt(max(lnl - lnl_trial, 0) / fall)
        if abs(root - 1) < 0.05:
            break
        if root > 1:
            outside = share, root
        elif share == edge:
            return round(share)
        else:
            inside, near = (share, root), trial
        # the root of the drop is nearly linear in fH
        if outside:
            weight = (1 - inside[1]) / (outside[1] - inside[1])
            share = inside[0] + (outside[0] - inside[0]) * weight
        else:
            share = best + (share - best) * min(1.05 / max(root, 0.1), 3.0)
            share = min(share, edge) if step > 0 else max(share, edge)
    return float(share)


def _limit_start(two, share, k_hb, shift):
    """The chain `two` with a share of its switches out of A into an H without exchange from B,
    with the rates out of the blobs and the position of blob A kept as far as possible."""
    theta = np.array(two)
    a, b = np.exp(theta[[0, 2]])
    # a visit to blob A lasts 1 / g_ab, then with fH one dwell in H, which leads back to A or to B
    in_a = (1 - share * b / (k_hb + b)) / a - share / (k_hb + b)
    g_ab = 1 / max(in_a, 0.1 / a)
    h = g_ab * share / (k_hb + b + g_ab * share)
    theta[[0, _FH, _KHB]] = np.log(g_ab), logit(share), np.log(k_hb)
    theta[6] -= h * shift
    theta[_HU] = shift
    return theta


def share_limit(rec, two, lnl_two, cov, shift):
    """95 % upper limit on fH for a hidden state `shift` noise sigma from its blob toward the other
    one and no exchange with visible B: the weakest one for H next to either blob and for the dwell
    times LIMIT_DWELLS (at most the dwell time in B, which H cannot exceed).

    two, lnl_two, cov: the chain without a hidden state. ln L is maximized over the other parameters
    at values of fH from the top down, so that a second maximum at a large fH is not missed; the limit
    is the largest fH at which it lies less than 1.35 below its highest value.
    """
    fall = 0.5 * chi2.ppf(0.90, 1)
    swap = np.array([_swap_blobs(row) for row in np.eye(N_PAR)]).T
    limits = []
    for side in (0, 1):
        base = _swap_blobs(two) if side else two
        spread = swap @ cov @ swap.T if side else cov
        toward = shift * np.sign(base[8] - base[6])
        leave = {max(1e6 / (d * rec.period_us) - np.exp(base[2]), 1.0) for d in LIMIT_DWELLS}
        for k_hb in leave:
            points = {0.0: lnl_two}

            def ln_l(share):
                start = _limit_start(base, share, k_hb, toward)
                enough = max(points.values()) - 10 * fall
                points[share] = _climb(start, rec, _COMMON, spread, enough)[1]
                return points[share]

            for share in (0.98, 0.7, 0.4, 0.2):
                ln_l(share)
            # between the largest fH that is allowed and the next one that is not
            for _ in range(8):
                top = max(points.values())
                drop = {x: np.sqrt(top - y) for x, y in points.items()}
                root = np.sqrt(fall)
                low = max(x for x in points if drop[x] <= root)
                above = [x for x in points if x > low]
                if not above:
                    break
                high = min(above)
                share = low + (high - low) * (root - drop[low]) / (drop[high] - drop[low])
                if high - low < 0.15 * high or abs(drop[high] - root) < 0.1 * root:
                    break
                ln_l(float(np.clip(share, low + 0.1 * (high - low), high - 0.1 * (high - low))))
            limits.append(share if above else 1.0)
    return max(limits)


def check_model(theta, rec, n_free):
    """Tests of a fitted chain on the one-step predictions it makes for its own record.

    Every read is compared with what the reads before it predict, so under the right model the
    deviations have mean zero and no memory. Returns {name: (p value, size of the misfit)} and under
    "excess" {name: chi square beyond its expectation}:
    shape: chi square of the counts per cell (a further blob, wrong noise); size: share of reads in
    the wrong cell beyond the statistical part.
    memory: correlation of the deviation with the ones 1 to 128 reads before (a further time scale);
    size: the largest correlation.
    drift: mean deviation in each of PIECES parts of every block, of both blobs together and of their
    distance; size: rms motion of a blob in noise sigma beyond the statistical part.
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
    _, block, size = np.unique(rec.block, return_inverse=True, return_counts=True)
    place = np.arange(len(block)) - np.searchsorted(block, block)
    names, pieces = np.unique(block * PIECES + place * PIECES // size[block], return_inverse=True)
    n_pieces = len(names)
    # the blob positions were fitted to every block (align) or to the whole record
    owner = names // PIECES if rec.free_blocks > 1 else np.zeros(n_pieces, int)
    sums, powers, leverage = np.zeros((4, n_pieces)), np.zeros((4, n_pieces)), np.zeros(n_pieces)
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
        piece = pieces[s : s + _CHUNK]
        leverage += np.bincount(piece, (side**2).sum(0), minlength=n_pieces)
        for k, series in enumerate((*r, *(r * side))):
            sums[k] += np.bincount(piece, series.sum(0), minlength=n_pieces)
            powers[k] += np.bincount(piece, (series**2).sum(0), minlength=n_pieces)

    big = expected >= 10
    seen = np.append(seen[big], seen[~big].sum())
    n_inside = seen.sum()
    expected = np.append(expected[big], n_inside - expected[big].sum())
    use = expected > 5
    chi_shape = np.sum((seen - expected)[use] ** 2 / expected[use])
    dof = max(use.sum() - 1 - n_free, 1)
    z2_memory = np.sum(products**2 / squares)
    fitted = np.array([np.bincount(owner, x) for x in sums]) / [
        np.bincount(owner, x) for x in powers
    ]
    sums = sums - powers * fitted[:, owner]
    share = powers / np.array([np.bincount(owner, x) for x in powers])[:, owner]
    dof_drift = 4 * (n_pieces - rec.free_blocks)
    z2_drift = np.sum(sums**2 / powers)
    weight = np.stack([np.bincount(pieces) * len(rec.cells)] * 2 + [leverage] * 2)
    excess = np.sum(np.mean((sums**2 - powers * (1 - share)) / weight**2, axis=1))
    return {
        "shape": (chi2.sf(chi_shape, dof), np.sqrt(max(chi_shape - dof, 0) / n_inside)),
        "memory": (
            chi2.sf(z2_memory, products.size),
            np.abs(products / rec.n_reads).max(),
        ),
        "drift": (
            chi2.sf(z2_drift, dof_drift) if dof_drift > 0 else 1.0,
            np.sqrt(max(excess, 0.0)),
        ),
        "excess": {
            "shape": chi_shape - dof,
            "memory": z2_memory - products.size,
            "drift": z2_drift - dof_drift,
        },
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


def _refine(theta, rec, free, enough=-np.inf):
    """(theta, ln L, free, covariance) at the maximum on the whole record, from one on a part of it.
    free loses the paths that were never taken; the covariance is None when the record does not fix
    the rest. The search may stop early when ln L will not reach `enough`."""
    free = _without_zeros(theta, rec, free)
    cov = covariance(theta, rec, free)
    if cov is not None:
        return *_climb(theta, rec, free, cov, enough), free, cov
    theta, lnl = maximize(theta, rec, free, tol=0.01)
    free = _without_zeros(theta, rec, free)
    return theta, lnl, free, covariance(theta, rec, free)


def _both_names(loose, rec, lnl_loose):
    """The chain in which H loses its parity as B does, for both names of the two states that lie
    closest together, the better one first: a list of two results of _refine, or of one when both
    searches end at the same names. loose: the chain with a free exit from H, named by _as_level.

    With A and H exchanged the rule for the exit from H reads g_ab fH = k_bh of the first chain. Both
    names fit, with two different fH, when as many switches per second enter H from A as from B, or
    when the record is too short to tell. The second search may stop early (_refine).
    """
    fits = []
    for order, enough in (((0, 1, 2), -np.inf), ((2, 1, 0), lnl_loose - LR_EXIT)):
        start = _renamed(loose, order)
        start[_EXIT] = 0.0
        fits.append(_refine(start, rec, THREE_STATE, enough))
    (a, _, h), a_second = _blobs(fits[0][0]), _blobs(fits[1][0])[0]
    if np.hypot(*(a_second - a)) < 0.5 * np.hypot(*(h - a)):
        return [max(fits, key=lambda t: t[1])]
    return sorted(fits, key=lambda t: -t[1])


def _choose(rec, two, lnl_two, out):
    """(verdict, theta, ln L, free, covariance) of the chain that the likelihood asks for: "none",
    "hidden", "level", "third" or "unclear", when the third state is not fixed (theta None for the last)."""
    part = rec.subset(SEARCH_READS // 3)
    near, far, settled = fit_three_states(part, two)
    best = max((t for t in (near, far) if t), key=lambda t: t[1])
    out["lr"] = 2 * (best[1] - log_likelihood(two, part, ())[0]) * rec.n_reads / part.n_reads
    if out["lr"] < 20 * LR_HIDDEN:  # the gain on a part is too rough to decide
        out["lr"] = 2 * (maximize(best[0], rec, THREE_STATE, tol=0.03)[1] - lnl_two)
    if out["lr"] < LR_HIDDEN:
        return "none", two, lnl_two, TWO_STATE, covariance(two, rec, TWO_STATE)
    if not settled:
        out["reason"] = "a third state fits better, but restarts of the search disagree on it"
        return "unclear", None, lnl_two, (), None

    # the same with an exit from H to A at a rate of its own
    starts = [near[0]] if near else []
    if far:
        starts.append(_renamed(far[0], (1, 0, 2)))
    loose = max((maximize(x, part, FREE_EXIT, tol=0.03) for x in starts), key=lambda t: t[1])[0]
    loose, lnl_loose, free, cov = _refine(_as_level(loose), rec, FREE_EXIT)
    tied = _both_names(loose, rec, lnl_loose)
    lnl_tied = tied[0][1]
    out["lr"] = 2 * (max(lnl_loose, lnl_tied) - lnl_two)
    out["exit_lr"] = 2 * (lnl_loose - lnl_tied)
    if len(tied) == 2:
        out["swap_lr"] = 2 * (lnl_loose - tied[1][1])
    if out["exit_lr"] <= LR_EXIT and _h_near_a(tied[0][0]):
        verdict, (theta, lnl, free, cov) = "hidden", tied[0]
        out["exit_ratio"] = float(np.exp(_as_in(theta, loose)[_EXIT]))
        if out["swap_lr"] <= LR_EXIT:
            shares = sorted(float(expit(t[0][_FH])) for t in tied)
            out["reason"] = (
                "two shares fit alike, fH {:.2f} and {:.2f}: the record does not tell which of the two "
                "states that lie close together is H"
            ).format(*shares)
    else:
        theta, lnl = loose, lnl_loose
        out["exit_ratio"] = float(np.exp(loose[_EXIT]))
        verdict = "third" if 1 / EXIT_NEAR < out["exit_ratio"] < EXIT_NEAR else "level"
    dwell_us = -1e6 / rate_matrix(theta)[2, 2]
    if cov is None:
        out["reason"] = "a third state fits better, but the record does not fix its place and rates"
    if dwell_us < rec.read_us:
        out["reason"] = (
            f"a third state fits better, but it lives {dwell_us:.2g} us, less than a read: single "
            "odd reads, as noise with tails gives them"
        )
    if out["reason"]:
        return "unclear", None, lnl_two, (), None
    return verdict, theta, lnl, free, cov


def analyze_hidden_share(i, q, read_us, period_us):
    """fH, exchange rate and dwell time of the hidden state from the reads of one setting.

    i, q: (blocks, reads). Returns a flat dict. verdict: "hidden" (fH with its 95 % interval),
    "none" (fh_limit, one 95 % limit for each of LIMIT_SHIFTS), "level" (a third state that leaves to
    A, the blob it lies nearer to, more than EXIT_NEAR times faster or more slowly than the parity
    switches: no hidden parity), "third" (the two rates differ, but by less than that: a level, or a hidden
    parity with a rate of its own; free_fh and range_ab_hz give both readings),
    "unclear" (a check of the model fails, or the record does not fix the third state: `reason`; the
    numbers are those of the chain without a third state, and no switching rates are given when a
    third state fits far better) or "failed" (no fit at all: `reason`). exit_lr, swap_lr: what 2 ln L
    loses when H must leave to A as B does, with the names of the verdict and with A and H exchanged;
    when both fit (LR_EXIT) the share is not unique and the verdict is "unclear". two_state_hz: the rates out
    of both blobs in the chain without a third state, wrong when there is one. block_motion_sigma,
    block_stretch: the motion of the blobs between blocks that was taken out first (align). warnings: a check
    that fails by too little to explain the third state; the errors do not contain it.
    """
    nan = np.nan
    names = ("fh", "fh_lo", "fh_hi", "exchange_hz", "exchange_err_hz", "dwell_us", "dwell_err_us",
             "rate_ab_hz", "rate_ab_err_hz", "rate_ba_hz", "rate_ba_err_hz", "separation_sigma",
             "width_ratio", "hidden_shift_sigma", "exit_ratio", "exit_lr", "swap_lr", "lr",
             "free_fh", "free_fh_err", "block_motion_sigma", "block_stretch")  # fmt: skip
    out = {"verdict": "failed", "reason": "", "warnings": "", **dict.fromkeys(names, nan)}
    out["range_ab_hz"] = np.full(2, nan)
    for name in CHECKS:
        out[f"check_{name}_p"] = out[f"check_{name}_size"] = nan
    out["fh_limit"] = np.full(len(LIMIT_SHIFTS), nan)
    out["burst_cost"], out["two_state_hz"] = np.full(len(BURSTS_US), nan), np.full(2, nan)
    out["blobs_i"], out["blobs_q"] = np.full(3, nan), np.full(3, nan)
    try:
        raw = Record(i, q, read_us, period_us)
    except (ValueError, np.linalg.LinAlgError) as err:
        out["reason"] = str(err)
        return out
    two, _ = maximize(_start(raw), raw, TWO_STATE)
    plain, motion, stretch = align(raw, two)
    two, lnl_two = maximize(two, plain, TWO_STATE)
    out["two_state_hz"] = np.exp(two[[0, 2]])
    verdict, theta, lnl, free, cov = _choose(plain, two, lnl_two, out)
    rec, third = plain, verdict in ("hidden", "level", "third")
    if third:  # the share of H in a block shifts its blob: once more with H
        rec, motion, stretch = align(raw, theta)
        theta, lnl = _climb(theta, rec, free, cov)
    out.update(block_motion_sigma=motion, block_stretch=stretch)

    failed, small = [], []
    if stretch > STRETCH_MAX:
        failed.append(
            f"the blob distance changes by {100 * stretch:.2g} % rms from block to block: the offset "
            "charge has moved"
        )
    n_free = len(TWO_STATE if theta is None else free)
    checks = check_model(two if theta is None else theta, rec, n_free)
    for name, (says, unit, least) in CHECKS.items():
        p, size = checks[name]
        out[f"check_{name}_p"], out[f"check_{name}_size"] = float(p), float(size)
        matters = checks["excess"][name] > MISFIT * out["lr"] if third else size > least
        if p < P_MODEL and not out["reason"]:  # else the chain without H, known as wrong
            if matters:
                failed.append(f"{says} (p = {p:.1g}, {size:.2g} {unit})")
            elif third:
                small.append(f"{says} (p = {p:.1g}, {size:.2g} {unit})")
    if failed:
        out["reason"] = "; ".join([out["reason"]] * bool(out["reason"]) + failed)
        theta, verdict = None if third else theta, "unclear"
    elif small:
        out["warnings"] = (
            "the model leaves something out: "
            + "; ".join(small)
            + ". It is too little to make the third "
            "state, but the quoted errors do not contain it"
        )
    if theta is None:
        rec, theta, lnl, free = plain, two, lnl_two, TWO_STATE
        cov = covariance(theta, rec, free)
    if cov is None:
        out["reason"] = "; ".join(["the switching rates are not fixed by this record", *failed])
        return out
    out["verdict"] = verdict

    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    rate = np.exp(theta[:5])
    slope = np.eye(N_PAR)[0]
    if verdict == "level":  # what goes to the third state keeps its parity
        rate[0] *= 1 - expit(theta[_FH])
        slope[_FH] = -expit(theta[_FH])
    if verdict == "third":
        share = float(expit(theta[_FH]))
        out.update(free_fh=share, free_fh_err=share * (1 - share) * float(se[_FH]))
        out["range_ab_hz"] = rate[0] * np.array([1 - share, 1.0])
        out.update(rate_ba_hz=rate[2], rate_ba_err_hz=rate[2] * se[2])
    elif verdict != "unclear" or out["lr"] < RATES_LR:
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
            [share_limit(rec, theta, lnl, cov, shift) for shift in LIMIT_SHIFTS]
        )
    if verdict == "hidden":
        out["fh"] = share = float(expit(theta[_FH]))
        step = 1.96 * share * (1 - share) * se[_FH] or 0.01
        fall = 0.5 * chi2.ppf(0.95, 1)
        out["fh_lo"] = _share_at_fall(theta, lnl, rec, free, cov, -step, fall)
        out["fh_hi"] = _share_at_fall(theta, lnl, rec, free, cov, step, fall)
    if verdict in ("none", "hidden"):
        out["burst_cost"] = np.array([burst_cost(theta, rec, t) for t in BURSTS_US])
    return out
