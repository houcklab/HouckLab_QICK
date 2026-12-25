"""Populations of levels 0, 1 and 2 in equilibrium, and the rates between them, from single shots.
docs/experiments/level_populations.md

Every sequence starts from (almost) the same equilibrium and moves the populations with pi pulses on
0-1 ("a") and 1-2 ("b") and with waits. The IQ clouds of the levels are the same in all sequences;
only their weights differ. One likelihood holds all shots, and its parameters are the populations,
the errors of the two pulses, the rates and the clouds. No sequence is taken as a pure state.

What the model contains:
  pulses   exchange two populations with probability 1 - error; no phases between levels. A burst
           has its own two errors, for the first pulse after it; a free share of the change is left
           at the later pulses
  rates    a ladder 0-1-2-3-4 plus a direct 2-0 channel. The rates 0-1 and 0-2 follow from the
           populations, which the rates must keep constant; the 1-2 rate is free: it is measured
  above 2  p3 = x3 p2 and p4 = x3 p3 with x3 free, one cloud for both, not moved by the pulses;
           they decay at 1.5 and 2 times the 2-1 rate, as in an oscillator
  readout  Gaussian clouds of one common covariance; a small free share of the shots has 3 times
           the width, or the wings of a cloud would count as a population of 1e-3; jumps during
           the window smear a shot between the clouds, at the rates above times a common factor
  order    what a sequence leaves after the relax delay is the start of the next one

Whether the shots follow this is decided by a coarse test (LevelModel.misfit): thousands of histogram
bins would hide a wrong share of 1 %.
"""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_law

from qicklab.analysis.noise_spectrum import T1_BLOCKS, T1_MOVED, fit_relaxation, mean_and_error

MK_PER_GHZ = 47.992430  # h / k_B
LEVELS = 5
SEEN_SIGMA = 3.0  # a population or rate below this many errors is given as a limit
MIN_SEPARATION = 1.0  # of the clouds of 0 and 1, in cloud widths
MAX_CHI2 = 3.0  # per degree of freedom; above it the clouds are not what the model says
SHAPE_CHI2 = 1.5  # the same, for a warning
# Probability of the coarse test below which the numbers are not a result. The chi^2 law is too thin
# in the far tail: right data fell below 1e-3 in 6 and below 2e-4 in 2 of 1400 simulated records.
MISFIT_P = 2e-4
PULSE_LEFT = 0.004  # share a pi pulse leaves behind from which the interference can show
APART = 2.0  # cloud widths from which a cloud is counted on its own in the coarse test
READING_MK = (1.0, 1000.0)  # range of a thermometer reading: catches kelvin typed for millikelvin
READING_ERR = 0.02  # relative calibration error allowed for the thermometer
FLOOR_P = 1e-3  # probability of chi^2 below which a series gives no floor
_BIN = 0.45  # histogram bin in units of the cloud width
_MAX_BINS = 128
_FLOOR = 1e-4  # share of a flat background: a stray shot costs little
_WIDE = 3.0  # width of the wide share in cloud widths
_STEPS = 24  # time slices of the readout window
# parameters common to all sequences: rates, clouds, their covariance, window factor
_NAMES = ("g10", "g21", "g12", "g20", *(f"c{i}" for i in range(8)),
          "l0", "l1", "l2", "ln_window", "x3", "wide")  # fmt: skip
_RATES = {"gamma_10": "g10", "gamma_21": "g21", "gamma_12": "g12", "gamma_20": "g20"}
_VALUES = (*_RATES, "gamma_01", "ratio_01", "ratio_12", "rate_ratio_12", "temp_01_mk", "temp_12_mk",
           "temp_12_rates_mk", "ratio_gap_12", "t1_us")  # fmt: skip
_PER_START = ("p1", "p2", "pi_error", "ef_error", "p1_change", "p2_change")


@dataclass(frozen=True)
class Sequences:
    """What was played, in the order it was played, and its timing in us."""

    prep: np.ndarray  # pulses before the wait: "", "a", "b", "ab", ...
    wait_us: np.ndarray
    after: np.ndarray  # pulses between the wait and the readout
    burst: np.ndarray  # number of the burst before the sequence, 0: none
    pi_us: float  # length of the 0-1 pulse
    ef_us: float  # length of the 1-2 pulse
    offset_us: float  # end of the last pulse to the start of the readout window
    window_us: float
    rest_us: float  # start of the window to the start of the next sequence
    burst_us: float = 0.0

    @cached_property
    def timing(self):
        """Per sequence ([(time to the center of a pulse, pulse), ...], time to the window), the
        rest after each sequence, and all different times among them."""
        half = {"a": self.pi_us / 2, "b": self.ef_us / 2}
        plans = []
        for prep, wait, after in zip(self.prep, self.wait_us, self.after, strict=True):
            t, ops = 0.0, []
            for k, pulse in enumerate([*prep, *after]):
                t += half[pulse] + (wait if k == len(prep) else 0.0)
                ops.append((round(t, 6), pulse))
                t = half[pulse]
            plans.append((ops, round(t + self.offset_us + (0.0 if after else wait), 6)))
        # a burst delays the next sequence
        rests = [round(self.rest_us + self.burst_us * (b > 0), 6) for b in np.roll(self.burst, -1)]
        times = {t for ops, end in plans for t in [end, *(t for t, _ in ops)]} | {*rests}
        return plans, rests, sorted(times)


# --- the model -------------------------------------------------------------------------------


def ladder(p1, p2, x3):
    """All populations, with p3 = x3 p2 and p4 = x3 p3."""
    return np.array([1 - p1 - p2 * (1 + x3 + x3**2), p1, p2, x3 * p2, x3**2 * p2])


def rate_matrix(p, g10, g21, g12, g20, x3):
    """Rates [k, j] from level j to k that keep p constant. 0-2 comes out as zero for a ladder, and
    is cut there: p2 below what the 1-2 rate alone makes would need a negative rate."""
    R = np.zeros((LEVELS, LEVELS))
    R[0, 1], R[1, 2], R[2, 1], R[0, 2] = g10, g21, g12, g20
    R[1, 0] = max((g10 + g12) * p[1] - g21 * p[2], 0.0) / p[0]
    R[2, 0] = max((g21 + g20) * p[2] - g12 * p[1], 0.0) / p[0]
    R[2, 3], R[3, 4] = 1.5 * g21, 2 * g21
    R[3, 2], R[4, 3] = R[2, 3] * x3, R[3, 4] * x3
    return R - np.diag(R.sum(0))


def _swap(lower, error):
    X = np.eye(LEVELS)
    X[lower : lower + 2, lower : lower + 2] = [[error, 1 - error], [1 - error, error]]
    return X


def level_weights(seq, starts, R, errors, later):
    """Populations at the start of the readout window, shape (sequences, levels). errors: of "a" and
    "b" per start (equilibrium, bursts), later: share of a burst's change left after one pulse."""
    after = np.maximum(errors[0] + np.reshape(later, (-1, 1)) * (errors - errors[0]), 0)
    plans, rests, times = seq.timing
    U = dict(zip(times, expm(R * np.array(times)[:, None, None]), strict=True))
    maps = []
    for (ops, end), burst in zip(plans, seq.burst, strict=True):
        M = np.eye(LEVELS)
        for k, (t, pulse) in enumerate(ops):
            low = "ab".index(pulse)
            M = _swap(low, (after if k else errors)[burst, low]) @ U[t] @ M
        maps.append(U[end] @ M)
    out, left = np.empty((len(maps), LEVELS)), np.zeros(LEVELS)
    for _ in range(3):  # what one repetition leaves for the next
        for k, M in enumerate(maps):
            out[k] = M @ (starts[seq.burst[k]] + left)
            left = U[rests[k]] @ (out[k] - starts[0])
    return out


class Grid:
    """A square histogram of the IQ plane and the exact probabilities of its bins."""

    def __init__(self, iq, width):
        flat = np.ravel(iq)
        ends = np.array([np.quantile(x, [1e-4, 1 - 1e-4]) for x in (flat.real, flat.imag)])
        span = np.ptp(ends, axis=1).max() + 6 * width  # an empty border: the transform is periodic
        self.n = int(np.clip(2 * np.ceil(span / width / _BIN / 2), 32, _MAX_BINS))
        self.h, self.lo = span / self.n, ends.mean(axis=1) - span / 2
        kx, ky = np.meshgrid(2 * np.pi * np.fft.fftfreq(self.n, self.h),
                             2 * np.pi * np.fft.rfftfreq(self.n, self.h), indexing="ij")  # fmt: skip
        self.used = np.hypot(kx, ky) * width < 6.5  # beyond, a cloud has no Fourier component
        self.k = np.stack([kx[self.used], ky[self.used]])
        box = np.sinc(self.k * self.h / (2 * np.pi)).prod(axis=0)  # the average over a bin
        self.shift = box * np.exp(1j * ((self.lo + self.h / 2) @ self.k))

    def count(self, iq):
        """Counts (sequence, bin); shots outside the grid are left out."""
        i, j = (np.floor((x - lo) / self.h).astype(int)
                for x, lo in zip((np.real(iq), np.imag(iq)), self.lo, strict=True))  # fmt: skip
        inside = (i >= 0) & (i < self.n) & (j >= 0) & (j < self.n)
        rows = np.where(inside, i * self.n + j, self.n**2)
        return np.array([np.bincount(r, minlength=self.n**2 + 1)[:-1] for r in rows], float)

    def shapes(self, clouds, chol, R, window_us, wide=0.0):
        """Bin probabilities (level at the start of the window, bin). A shot is the average of the
        cloud centers over the levels it passes in the window, plus Gaussian noise."""
        half = np.exp(-0.5j / _STEPS * (clouds @ self.k))
        hop = expm(R.T * window_us / _STEPS)
        u = half
        for step in range(_STEPS):
            u = hop @ u
            u = u * (half if step == _STEPS - 1 else half**2)
        noise = np.exp(-0.5 * np.sum((chol.T @ self.k) ** 2, axis=0))
        u = u * ((1 - wide) * noise + wide * noise**_WIDE**2) * self.shift
        full = np.zeros((LEVELS, self.n, self.n // 2 + 1), complex)
        full[:, self.used] = u
        out = np.fft.irfft2(full, s=(self.n, self.n)).reshape(LEVELS, -1)
        return (1 - _FLOOR) * np.maximum(out, 0) + _FLOOR / self.n**2


class LevelModel:
    """Likelihood of the histograms. The parameter vector is (p1, p2) for the equilibrium and for
    each burst, the errors (ea, eb) in the same order, `later` per burst, then _NAMES. width: of a
    cloud; t1_us: a first guess."""

    def __init__(self, seq, iq, width, t1_us):
        self.seq, self.grid, self.t1_us, self.width = seq, Grid(iq, width), t1_us, width
        self.counts = counts = self.grid.count(iq)
        self.shots = counts.sum(axis=1)
        n = self.n_start = int(np.max(seq.burst)) + 1
        self.n_pop, self.n_own = 2 * n, 5 * n - 1
        self.names = [
            f"{x}_{k}" for pair in (("p1", "p2"), ("ea", "eb")) for k in range(n) for x in pair
        ]
        self.names += [f"later_{k}" for k in range(1, n)] + [*_NAMES]
        self.at = {name: k for k, name in enumerate(self.names)}
        at = [self.at[k] for k in ("g10", "g21", "g12", "g20", "l0", "l2", "x3", "wide")]
        self.lower = np.full(len(self.names), -np.inf)
        self.lower[[*range(self.n_own), *at]] = 0.0
        self.means = np.mean(iq, axis=1)
        reach = np.ptp(np.abs(self.means - self.means[0])) + width
        self.prior = [  # weak, for what some data do not contain: (weights, value, width)
            ({"c6": 1, "c4": -1}, 0.0, reach),
            ({"c7": 1, "c5": -1}, 0.0, reach),
            ({"ln_window": 1}, 0.0, 0.7),
            ({"x3": 1}, 0.0, 0.5),
            ({"g20": 1}, 0.0, 1 / t1_us),
            ({"wide": 1}, 0.0, 0.01),
            *(({f"later_{k}": 1}, 0.5, 0.5) for k in range(1, n)),
        ]
        self.step = np.array(
            [1e-4] * (4 * n)
            + [1e-2] * (n - 1)
            + [1e-3 / t1_us] * 4
            + [3e-3 * width] * 11
            + [1e-2] * 2
            + [1e-4]
        )

    def __call__(self, x):
        """Probability of every bin of every sequence."""
        q, errors = x[: 2 * self.n_pop].reshape(2, self.n_start, 2)
        later = np.append(1.0, x[2 * self.n_pop : self.n_own])
        c = x[self.n_own + 4 :]
        starts = [ladder(*p, c[12]) for p in q]
        R = rate_matrix(starts[0], *x[self.n_own :][:4], c[12])
        chol = np.array([[c[8], 0], [c[9], c[10]]])
        shapes = self.grid.shapes(
            self.clouds(x), chol, R * np.exp(c[11]), self.seq.window_us, c[13]
        )
        return np.maximum(level_weights(self.seq, starts, R, errors, later) @ shapes, 1e-15)

    def clouds(self, x):
        c = x[self.n_own + 4 :][:8].reshape(4, 2)
        return c[[0, 1, 2, 3, 3]]

    def start(self, p1):
        """First guess: clouds from the means of the sequences without a wait or a burst."""
        p = ladder(p1, p1**2, 0.2)
        rates = [1 / self.t1_us, 2 / self.t1_us, 2 * p1 / self.t1_us, 0.05 / self.t1_us]
        starts, errors, later = (
            [p] * self.n_start,
            np.full((self.n_start, 2), 0.05),
            [0.5] * self.n_start,
        )
        weights = level_weights(self.seq, starts, rate_matrix(p, *rates, 0.2), errors, later)
        rows = (self.seq.wait_us == 0) & (self.seq.burst == 0)
        w = np.c_[weights[rows, :2], weights[rows, 2:].sum(axis=1)]
        c = np.linalg.lstsq(w, self.means[rows], rcond=None)[0][[0, 1, 2, 2]]
        cloud = np.stack([c.real, c.imag], axis=1).ravel()
        spread = [self.width, 0, self.width]
        return np.array(
            [p1, p1**2] * len(starts)
            + [*errors.ravel(), *later[1:], *rates, *cloud, *spread, 0, 0.2, 1e-3]
        )

    def penalty(self, x):
        """-2 ln of the priors, half its gradient, and half its second derivative."""
        total, grad, second = 0.0, np.zeros(len(x)), np.zeros((len(x),) * 2)
        for terms, value, width in self.prior:
            a = np.zeros(len(x))
            a[[self.at[k] for k in terms]] = list(terms.values())
            total += ((a @ x - value) / width) ** 2
            grad += a * (a @ x - value) / width**2
            second += np.outer(a, a) / width**2
        return total, grad, second

    def deviance(self, x):
        """-2 ln(likelihood) up to a constant."""
        return -2 * np.sum(self.counts * np.log(self(x))) + self.penalty(x)[0]

    def slopes(self, x):
        """The probabilities and their derivatives, (parameter, sequence and bin)."""
        P = self(x)
        J = np.empty((len(x), P.size))
        for i, h in enumerate(self.step):
            y = x.copy()
            y[i] += h
            J[i] = (self(y) - P).ravel() / h
        return P, J

    def curvature(self, x):
        """Gradient of ln(likelihood) and the Fisher matrix at x."""
        P, J = self.slopes(x)
        _, grad, second = self.penalty(x)
        weighted = J * (np.broadcast_to(self.shots[:, None], P.shape) / P).ravel()
        return J @ (self.counts / P).ravel() - grad, weighted @ J.T + second

    def fit(self, x, max_iter=60):
        """Fisher scoring with damping. Returns (x, gradient, Fisher matrix, deviance, converged)."""
        dev, damp = self.deviance(x), 1e-2
        for _ in range(max_iter):
            grad, F = self.curvature(x)
            free = ~((x <= self.lower) & (grad < 0))  # a parameter pressed on its bound stays
            while True:
                A = F[np.ix_(free, free)] + damp * np.diag(np.diag(F)[free])
                new = x.copy()
                new[free] += np.linalg.solve(A, grad[free])
                new = np.maximum(new, self.lower)
                near = np.abs(new - x)[self.at["c0"] : self.at["l0"]].max() < 2 * self.width
                if (
                    near
                    and new[: self.n_pop].max() < 0.6
                    and min(new[self.at["l0"]], new[self.at["l2"]]) > 0
                ):
                    new_dev = self.deviance(new)
                    if new_dev <= dev:
                        break
                damp *= 10
                if damp > 1e8:
                    return x, grad, F, dev, True  # no step improves the likelihood
            x, gain, dev, damp = new, dev - new_dev, new_dev, max(damp / 10, 1e-9)
            if gain < 1e-3:
                return x, *self.curvature(x), dev, True
        return x, grad, F, dev, False

    def misfit(self, x, F):
        """The coarse test: the shots of each sequence sorted by the nearest cloud, against the fit.

        Returns excess and error, both as a share of the shots (sequence, cloud), chi^2, its mean for a
        right model and its probability. 2 is counted with its neighbor if closer than APART. The
        fitted numbers follow the shots, so chi^2 is a sum of squares with unequal weights; the chi^2
        law with the same mean and variance gives the probability."""
        P, J = self.slopes(x)
        clouds = self.clouds(x)[:3]
        apart = np.linalg.norm(clouds[2] - clouds[:2], axis=1).min() > APART * self.width
        at = self.grid.lo[:, None] + self.grid.h * (np.arange(self.grid.n) + 0.5)
        bins = np.stack(np.meshgrid(*at, indexing="ij"), -1).reshape(-1, 1, 2)
        near = np.argmin(np.sum((bins - clouds[: 2 + apart]) ** 2, axis=2), axis=1)
        onto, n = np.eye(2 + apart)[near], self.shots[:, None]
        share = P @ onto
        excess = self.counts @ onto / n - share
        w = np.sqrt(n / np.maximum(share, 10 / n))  # a cell with few shots expected counts less
        G = ((J.reshape(len(x), *P.shape) @ onto) * w).reshape(len(x), -1)
        V = -G.T @ np.linalg.solve(F, G)
        for k, (p, u) in enumerate(zip(share, w, strict=True)):
            here = slice(k * len(p), (k + 1) * len(p))
            V[here, here] += np.outer(u, u) * (np.diag(p) - np.outer(p, p)) / self.shots[k]
        chi2, mean, half_var = np.sum((excess * w) ** 2), np.trace(V), np.sum(V**2)
        dof = mean**2 / half_var
        err = np.sqrt(np.maximum(np.diag(V), 0)).reshape(share.shape) / w
        return excess, err, chi2, mean, chi2_law.sf(chi2 * mean / half_var, dof)

    def follow(self, x, grad, F, i, value):
        """The best parameters with parameter i at value, to second order and within the bounds."""
        room, step, free = self.lower - x, np.zeros(len(x)), np.arange(len(x)) != i
        step[i] = value - x[i]
        while True:
            pull = grad[free] - F[np.ix_(free, ~free)] @ step[~free]
            step[free] = np.linalg.solve(F[np.ix_(free, free)], pull)
            below = free & (step < room)
            if not below.any():
                return x + step
            step[below] = room[below]
            free &= ~below

    def interval(self, x, grad, F, dev, i, scale):
        """Profile likelihood of parameter i, normalized on the allowed side of its bound:
        (standard deviation, lower and upper end of the shortest interval that holds 95 %). The
        interval starts at the bound when the parameter is not seen; its end is then the 95 % limit.
        `scale` divides the deviance."""

        def drop(v):
            return (self.deviance(self.follow(x, grad, F, i, v)) - dev) / scale

        ends, width = [], np.linalg.inv(F)[i, i] ** 0.5
        for sign in (-1, 1):
            reach = 2 * width
            while (end := max(x[i] + sign * reach, self.lower[i])) > self.lower[i] and drop(
                end
            ) < 16:
                reach *= 1.6
            ends.append(end)
        grid = np.linspace(*ends, 25)
        fine = np.linspace(*ends, 1601)
        density = np.exp(-0.5 * CubicSpline(grid, [drop(v) for v in grid])(fine))
        mean = np.average(fine, weights=density)
        order = np.argsort(-density, kind="stable")  # the most likely values first
        held = fine[order[: 1 + np.searchsorted(np.cumsum(density[order]), 0.95 * density.sum())]]
        return np.sqrt(np.average((fine - mean) ** 2, weights=density)), held.min(), held.max()


# --- one record ------------------------------------------------------------------------------


def blocks_t1(iq, seq):
    """T1 in consecutive blocks of the record, from the decay of state 1 alone: (T1 per block [us],
    chi^2 per degree of freedom of their scatter)."""
    idle = np.flatnonzero((seq.prep == "") & (seq.burst == 0))
    rows = np.flatnonzero((seq.prep == "a") & (seq.after == "") & (seq.burst == 0))
    zero = np.mean(iq[idle])
    step = np.mean(iq[rows[seq.wait_us[rows] == 0]]) - zero
    y = np.real((iq[[*idle[:1], *rows]] - zero) / step)
    rates = []
    for block in np.array_split(y, max(min(T1_BLOCKS, y.shape[1] // 200), 1), axis=1):
        m, err = mean_and_error(block)
        fit = fit_relaxation(seq.wait_us[rows], m[1:], err[1:], (m[0], err[0]))
        rates.append((fit["rate"], fit["rate_err"]))
    rate, err = np.array(rates).T
    if not np.all(np.isfinite(err)):
        return np.full(len(rate), np.nan), np.nan
    moved = np.sum(((rate - np.average(rate, weights=err**-2.0)) / err) ** 2)
    return 1 / np.where(rate > 0, rate, np.nan), float(moved / max(len(rate) - 1, 1))


def _name(seq, k):
    """How sequence k is written in a message."""
    burst = f"burst {seq.burst[k]} " if seq.burst[k] else ""
    wait = f" {seq.wait_us[k]:.0f} us" if seq.wait_us[k] else ""
    after = f" [{seq.after[k]}]" if seq.after[k] else ""
    return f"{burst}[{seq.prep[k] or 'no pulse'}]{wait}{after}"


def _causes(seq, excess, err, moved, t1, chi2, pulses):
    """(what may have made the shots miss the model, the sequences that miss it most)."""
    off = np.abs(excess) / np.maximum(err, 1e-5)
    worst = np.argsort(-off.max(axis=1))[:4]
    lines = []
    for k in worst:
        j = int(np.argmax(off[k]))
        lines.append(
            f"{_name(seq, k)}: {100 * excess[k, j]:+.2f} % of the shots at cloud {j} ({off[k, j]:.0f} errors)"
        )
    causes = (
        [f"T1 moved ({np.nanmin(t1):.0f} to {np.nanmax(t1):.0f} us in blocks)"] if moved else []
    )
    if np.any(seq.burst[worst[:2]] > 0):
        causes.append("pulses that the burst changed in another way than their error")
    if chi2 > SHAPE_CHI2:
        causes.append("the clouds are not Gaussian or not of one width")
    both = [seq.prep[k] == "ab" and seq.after[k] == "ba" for k in worst[:2]]
    if any(both) and max(pulses) > PULSE_LEFT:
        causes.append(
            f"imperfect pi pulses (they leave {100 * pulses[0]:.1f} and {100 * pulses[1]:.1f} % behind; what "
            "stays in superposition interferes after the wait): calibrate both amplitudes to 1 or 2 %"
        )
    if not causes:
        causes = ["a readout that excites the qubit, T1 that moves within seconds, or a 1-2 pulse that "
                  "fits one charge parity only"]  # fmt: skip
    return " and ".join(causes), "; ".join(lines)


def cloud_width(iq):
    """Robust width of the main cloud of the shots iq, the smaller one of two axes."""
    parts = np.array([iq.real, iq.imag])
    off = np.abs(parts - np.median(parts, axis=1, keepdims=True))
    return 1.4826 * np.median(off, axis=1).min()


def temperature_mk(f_ghz, ratio):
    """Temperature at which upper / lower population = ratio for a transition at f_ghz."""
    with np.errstate(divide="ignore", invalid="ignore"):
        out = MK_PER_GHZ * f_ghz / -np.log(np.asarray(ratio, float))
    return np.where((np.asarray(ratio) > 0) & (np.asarray(ratio) < 1), out, np.nan)


def analyze_levels(iq, seq, t1_us, f01_mhz, f12_mhz, tone_p1=0.0):
    """Populations, rates and temperatures from the shots iq (sequence, shot) of `seq`.

    t1_us is a first guess; tone_p1 what the tone of each burst itself may excite. Returns a flat
    dict. Populations and pulse errors are arrays: the equilibrium, then one value per burst; `_lo`
    and `_hi` hold 95 % (lo = 0 and hi the limit when nothing is seen). Rates in 1/s. `ok` is False
    with a `reason` when the numbers are no result: NaN if there was no fit, kept if the shots do not
    follow the model (`misfit_*`)."""
    iq = np.asarray(iq)
    n_start = int(np.max(seq.burst)) + 1
    out = {"ok": False, "reason": "", "warnings": "", "heated": np.zeros(n_start, bool)}
    for key in _PER_START:
        for part in ("", "_err", *(("_lo", "_hi") if len(key) == 2 else ())):
            out[key + part] = np.full(n_start, np.nan)
    for key in _VALUES:
        out[key] = out[f"{key}_err"] = np.nan
    for key in ("gamma_12", "temp_01_mk", "temp_12_mk", "temp_12_rates_mk", "ratio_gap_12"):
        out[f"{key}_lo"] = out[f"{key}_hi"] = np.nan

    def first(prep):
        rows = (seq.prep == prep) & (seq.wait_us == 0) & (seq.burst == 0)
        return int(np.flatnonzero(rows)[0])

    width = cloud_width(iq[first("")])
    if not width > 0:
        return out | {"reason": "the shots do not scatter: no signal"}
    if not abs(np.mean(iq[first("a")]) - np.mean(iq[first("")])) > 0.3 * MIN_SEPARATION * width:
        return out | {"reason": "the 0-1 pulse does not move the shots: no pulse or no readout"}
    model = LevelModel(seq, iq, width, t1_us)
    starts = [model.start(p1) for p1 in (0.01, 0.05, 0.2)]
    x, grad, F, dev, converged = model.fit(min(starts, key=model.deviance))
    at, grid = model.at, model.grid
    if converged and (x[at["x3"]] < 1e-6 or model.misfit(x, F)[-1] < MISFIT_P):
        # level 3 started on the cloud of 2. If it reads like 0 or 1 the fit does not find the way there
        for place in (0, 1):
            y = x.copy()
            y[[at["c6"], at["c7"], at["x3"]]] = *model.clouds(x)[place], 0.2
            trial = model.fit(y)
            if trial[-1] and trial[-2] < dev:
                x, grad, F, dev, converged = trial
    clouds = model.clouds(x)
    chol = np.array([[x[at["l0"]], 0], [x[at["l1"]], x[at["l2"]]]])
    apart = np.linalg.solve(chol, (clouds[:, None] - clouds).reshape(-1, 2).T).T
    apart = np.linalg.norm(apart, axis=1).reshape(LEVELS, LEVELS)
    P = model(x)
    expected = P * model.shots[:, None]
    used = expected > 5
    pearson = np.where(used, (model.counts - expected) ** 2 / expected, 0)
    dof = used.sum() - len(x)
    chi2 = pearson.sum() / dof
    out.update(cloud_i=clouds[:, 0], cloud_q=clouds[:, 1], cloud_cov=chol @ chol.T, chi2=chi2)
    out.update(separation_01=apart[0, 1], separation_12=apart[1, 2], separation_02=apart[0, 2])
    out.update(chi2_sequence=pearson.sum(axis=1) / np.maximum(used.sum(axis=1), 1))
    out.update(left_out=1 - model.shots.sum() / iq.size, p3_over_p2=x[at["x3"]])
    out.update(window_factor=np.exp(x[at["ln_window"]]))
    # the shots along the line from cloud 0 to cloud 1, for the plot
    along = np.array([first(""), first("a"), first("ba")])
    axis = (clouds[1] - clouds[0]) / np.linalg.norm(clouds[1] - clouds[0])
    centers = grid.lo[:, None] + grid.h * (np.arange(grid.n) + 0.5)
    u = np.add.outer(axis[0] * centers[0], axis[1] * centers[1]).ravel() - axis @ clouds[0]
    edges = np.arange(u.min(), u.max() + 2 * grid.h, 2 * grid.h)
    out["axis_u"] = (edges[1:] + edges[:-1]) / 2
    for key, table in (("axis_counts", model.counts), ("axis_model", expected)):
        out[key] = np.array([np.histogram(u, edges, weights=table[k])[0] for k in along])

    p1, p2, x3, g10, g21, g12 = (x[at[k]] for k in ("p1_0", "p2_0", "x3", "g10", "g21", "g12"))
    p0, *_ = ladder(p1, p2, x3)
    r01 = p1 / p0
    total = g10 * (1 + r01)
    for wrong, reason in (
        (dof < 100, "too few shots"),
        (not converged, "the fit did not converge"),
        (apart[0, 1] < MIN_SEPARATION,
         f"the clouds of 0 and 1 are {apart[0, 1]:.1f} widths apart: longer readout"),
        (x[at["ea_0"]] > 0.4, "the 0-1 pulse does not exchange the populations: calibrate it"),
        (x[at["eb_0"]] > 0.4, "the 1-2 pulse does not exchange the populations: calibrate it"),
        (chi2 > MAX_CHI2, f"the clouds are not Gaussian (chi^2 per degree of freedom {chi2:.1f})"),
        (p1 > p0, "the fit finds more population in 1 than in 0"),
        (not 0.1 < 1 / total / t1_us < 10, f"the fit finds T1 = {1 / total:.3g} us: correct t1_us"),
        (g21 * t1_us < 0.1, "the fit finds no decay of level 2"),
    ):  # fmt: skip
        if wrong:
            return out | {"reason": reason}

    scale = max(1.0, chi2)
    cov = np.linalg.inv(F) * scale

    def linear(value, **slopes):
        """(value, error) of a function with these slopes."""
        a = np.zeros(len(x))
        a[[at[k] for k in slopes]] = list(slopes.values())
        return value, np.sqrt(a @ cov @ a)

    for k in range(n_start):
        for key, name in (("p1", "p1"), ("p2", "p2"), ("pi_error", "ea"), ("ef_error", "eb")):
            i = at[f"{name}_{k}"]
            out[key][k], out[f"{key}_err"][k] = linear(x[i], **{f"{name}_{k}": 1})
            if key != name:
                continue
            out[f"{key}_err"][k], out[f"{key}_lo"][k], out[f"{key}_hi"][k] = model.interval(
                x, grad, F, dev, i, scale
            )
            change = linear(
                x[i] - x[at[f"{name}_0"]], **({f"{name}_0": -1, f"{name}_{k}": 1} if k else {})
            )
            out[f"{key}_change"][k], out[f"{key}_change_err"][k] = change
    # the errors of the pulses after the burst are free here; what its tone does itself is taken off
    out["heated"] = (out["p1_change"] - tone_p1 > SEEN_SIGMA * out["p1_change_err"]) | (
        out["p2_change"] > SEEN_SIGMA * out["p2_change_err"]
    )
    # a rise the tone could have made by itself is neither heating nor none: tone_p1 is an estimate
    out["rise_unclear"] = ~out["heated"] & (out["p1_change"] > SEEN_SIGMA * out["p1_change_err"])
    out["heated"][0] = out["rise_unclear"][0] = False
    for key, name in _RATES.items():
        value, err = linear(x[at[name]], **{name: 1})
        out[key], out[f"{key}_err"] = 1e6 * value, 1e6 * err
    held = model.interval(x, grad, F, dev, at["g12"], scale)
    out["gamma_12_err"], out["gamma_12_lo"], out["gamma_12_hi"] = (1e6 * v for v in held)

    out["t1_us"], out["t1_us_err"] = 1 / total, out["gamma_10_err"] * 1e-6 * (1 + r01) / total**2
    slope = r01 * (1 + x3 + x3**2) / p0
    out["ratio_01"], out["ratio_01_err"] = linear(r01, p1_0=(1 + r01) / p0, p2_0=slope)
    up = max((g10 + g12) * p1 - g21 * p2, 0.0) / p0
    slopes = dict(g10=p1 / p0, g12=p1 / p0, g21=-p2 / p0, p1_0=(g10 + g12 + up) / p0)
    slopes["p2_0"] = (up * (1 + x3 + x3**2) - g21) / p0
    out["gamma_01"], out["gamma_01_err"] = (1e6 * v for v in linear(up, **slopes))
    r12 = g12 / g21
    out["rate_ratio_12"], out["rate_ratio_12_err"] = linear(r12, g12=1 / g21, g21=-r12 / g21)
    warn = []

    def temperature(key, f_mhz, ratio, err, *ends):
        f, value = f_mhz * 1e-3, float(temperature_mk(f_mhz * 1e-3, ratio))
        if ratio > SEEN_SIGMA * err:
            out[key], out[f"{key}_err"] = value, value**2 / (MK_PER_GHZ * f) * err / ratio
        for end, r in zip(("lo", "hi"), ends, strict=True):
            out[f"{key}_{end}"] = float(temperature_mk(f, r)) if r > 0 else 0.0

    ends = (out["p1_lo"][0], out["p1_hi"][0])
    ends = (p / max(p0 + p1 - p, 1e-9) for p in ends)
    temperature("temp_01_mk", f01_mhz, r01, out["ratio_01_err"], *ends)
    ends = (out["gamma_12_lo"], out["gamma_12_hi"])
    ends = (g / out["gamma_21"] for g in ends)
    temperature("temp_12_rates_mk", f12_mhz, r12, out["rate_ratio_12_err"], *ends)
    if p1 > SEEN_SIGMA * out["p1_err"][0]:
        r = p2 / p1
        out["ratio_12"], out["ratio_12_err"] = linear(r, p2_0=1 / p1, p1_0=-r / p1)
        ends = (out["p2_lo"][0] / p1, out["p2_hi"][0] / p1)
        temperature("temp_12_mk", f12_mhz, r, out["ratio_12_err"], *ends)
        gap, gap_err = linear(r - r12, p2_0=1 / p1, p1_0=-r / p1, g12=-1 / g21, g21=r12 / g21)
        rest = 1.96 * np.sqrt(max(gap_err**2 - (np.sqrt(cov[at["p2_0"], at["p2_0"]]) / p1) ** 2, 0))
        below = np.hypot((p2 - out["p2_lo"][0]) / p1, rest)
        above = np.hypot((out["p2_hi"][0] - p2) / p1, rest)
        # a p2 at zero has a small error by its slopes: the interval on the side of zero counts
        gap_err = max(gap_err, (below if gap > 0 else above) / 1.96)
        out["ratio_gap_12"], out["ratio_gap_12_err"] = gap, gap_err
        out["ratio_gap_12_lo"], out["ratio_gap_12_hi"] = gap - below, gap + above
        if abs(gap) > SEEN_SIGMA * gap_err:
            warn.append(
                "p2/p1 is not the ratio of the 1-2 rates: another channel moves level 2, or the readout "
                "excites the qubit; repeat with half the readout power"
            )
    if seq.rest_us < 3 / total:
        warn.append(f"the relax delay is only {seq.rest_us * total:.1f} T1: use 5")
    if chi2 > SHAPE_CHI2:
        warn.append(f"chi^2 per degree of freedom {chi2:.1f}: the clouds are not quite Gaussian")
    if out["left_out"] > 1e-3:
        warn.append(f"{100 * out['left_out']:.2g} % of the shots lie far from every cloud")
    t1, scatter = blocks_t1(iq, seq)
    moved = scatter > T1_MOVED
    if moved:
        warn.append(
            f"T1 moved during the record ({np.nanmin(t1):.0f} to {np.nanmax(t1):.0f} us in blocks): p1 "
            "and gamma_01 come out too high; take shorter runs"
        )
    excess, err, total, mean, chance = model.misfit(x, F)
    causes, text = _causes(
        seq, excess, err, moved, t1, chi2, (out["pi_error"][0], out["ef_error"][0])
    )
    out.update(t1_blocks_us=t1, t1_scatter=scatter, misfit_share=excess, misfit_share_err=err)
    out.update(misfit_chi2=total, misfit_chi2_mean=mean, misfit_p=chance, misfit_worst=text)
    out["warnings"] = "; ".join(warn)
    if chance < MISFIT_P:
        out["heated"] = np.zeros(n_start, bool)
        return out | {"reason": f"the shots do not follow the model: {causes}"}
    return out | {"ok": True}


# --- several temperatures ----------------------------------------------------------------------


def photons(f_ghz, temp_mk):
    return 1 / np.expm1(MK_PER_GHZ * f_ghz / np.maximum(np.asarray(temp_mk, float), 1e-3))


def check_reading(temp_mk):
    low, high = READING_MK
    if not np.all((np.asarray(temp_mk) >= low) & (np.asarray(temp_mk) <= high)):
        raise ValueError(f"thermometer reading {temp_mk}: give it in mK, {low:g} to {high:g}")


def fit_floor(temp_mk, f_ghz, ratio, err):
    """Population ratio of one transition against the thermometer: ratio = n / (1 + n) with
    n = n_thermal(T) + floor, floor >= 0; and once more with n = share n_thermal(T) + floor. The
    thermometer may be wrong by READING_ERR.

    Returns floor, floor_err, floor_hi (95 %), floor_mk (the temperature that n = floor stands for),
    chi2 per degree of freedom, share, share_err (NaN below three temperatures). The floor is NaN
    with a `reason` when chi2 or the share say that the qubit does not follow the thermometer."""
    check_reading(temp_mk)
    temp_mk, ratio, err = (np.asarray(v, float) for v in (temp_mk, ratio, err))
    n = photons(f_ghz, temp_mk)
    slope = MK_PER_GHZ * f_ghz / temp_mk * n * (1 + n)  # dn / d ln T
    err = np.hypot(err, READING_ERR * slope * (1 - ratio) ** 2)

    def fit(residual, start):
        sol = least_squares(residual, start, x_scale=np.maximum(np.abs(start), 1e-4))
        dof = max(len(n) - len(start), 1)
        chi2 = 2 * sol.cost / dof
        return sol.x, np.sqrt(np.diag(np.linalg.pinv(sol.jac.T @ sol.jac)) * max(chi2, 1)), chi2

    def miss(total):
        return (total / (1 + total) - ratio) / err

    (floor,), (floor_err,), chi2 = fit(lambda q: miss(n + q[0]), [max(np.min(ratio), 1e-4)])
    out = {
        "floor": max(floor, 0.0),
        "floor_err": floor_err,
        "floor_hi": max(floor, 0) + 1.645 * floor_err,
    }
    out.update(floor_mk=float(temperature_mk(f_ghz, floor / (1 + floor))), chi2=chi2)
    out.update(share=np.nan, share_err=np.nan)
    if len(np.unique(temp_mk)) > 2:
        (share, _), (share_err, _), _ = fit(
            lambda q: miss(q[0] * n + q[1]), [1.0, max(floor, 1e-4)]
        )
        out.update(share=share, share_err=share_err)
    out["reason"] = ""
    dof = max(len(n) - 1, 1)
    if (
        chi2_law.sf(chi2 * dof, dof) < FLOOR_P
        or abs(out["share"] - 1) > SEEN_SIGMA * out["share_err"]
    ):
        out.update(dict.fromkeys(("floor", "floor_err", "floor_hi", "floor_mk"), np.nan))
        out["reason"] = "the qubit does not follow the thermometer, or a reading is wrong"
    return out
