"""Live parity-switching rate of a streamed undriven single-shot record.

docs/experiments/undriven_single_shot.md#live-rate-monitor. Feeds the live-rate monitor
(qicklab.analysis.live_rate_monitor); nothing here feeds the saved rates.

Model: the parity x blob HMM of the 2026-11 Q1 campaign. Hidden state (s, q): s the slow
(parity) state, q the readout blob (0: low projection, 1: high). Per rep
P[(s, q) -> (s', q')] = F[s, s'] Q_s'[q, q'], emission z ~ N(mu_q, sig_q) of the undriven read
projected on the cloud's principal axis (units of the mean blob sigma). F = exp(G dt) with
G = [[-g01, g01], [g10, -g10]]; the switching rate is Gamma = (g01 + g10) / 2.

Calibration: Baum-Welch on the last `cal_reps` reps, cut into independent segments so each
forward-backward step is one numpy operation over all of them; repeated every `recal_every_s`
and whenever the data stop fitting the model (an offset-charge jump moves the blobs).
Live: the log-likelihood of each ~10 ms bin on a grid of rates (F rescaled, Q / mu / sig held),
bins independent; a window's rate maximises the summed curves. Burst evidence: the
log-likelihood ratio of "rate >= burst_factor x the calibrated rate" against the calibrated
rate, maximised over windows of BURST_WINDOWS_BINS bins.
"""

import time

import numpy as np

from qicklab.analysis.mixture import fit_two_gaussians

RATE_GRID_HZ = np.geomspace(20.0, 20_000.0, 32)
BURST_WINDOWS_BINS = (1, 3, 10, 30)
# hmm_batch.py starting point of the campaign fits: quiet / active slow state
F_INIT = ((0.97, 0.03), (0.03, 0.97))
Q_INIT = (((0.97, 0.03), (0.5, 0.5)), ((0.6, 0.4), (0.4, 0.6)))
_SQRT2PI = np.sqrt(2.0 * np.pi)


# ---------------------------------------------------------------- model pieces
def joint_transition(F, Q):
    """4 x 4 per-rep matrix of (s, q) -> (s', q'), index 2 s + q: F[s, s'] Q[s'][q, q']."""
    F = np.asarray(F, dtype=float)
    Q = np.asarray(Q, dtype=float)
    return np.einsum("...ab,...bij->...aibj", F, Q).reshape(F.shape[:-2] + (4, 4))


def stationary(P):
    """Stationary distribution of a row-stochastic matrix (or a stack of them)."""
    P = np.asarray(P, dtype=float)
    if P.ndim == 3:
        return np.stack([stationary(p) for p in P])
    w, v = np.linalg.eig(P.T)
    x = np.real(v[:, np.argmin(np.abs(w - 1.0))])
    return x / x.sum()


def slow_flip(g01_hz, g10_hz, dt_s):
    """F = exp(G dt) of the slow state, broadcast over array rates: shape (..., 2, 2)."""
    g01 = np.asarray(g01_hz, dtype=float)
    g10 = np.asarray(g10_hz, dtype=float)
    gs = np.maximum(g01 + g10, 1e-300)
    p1 = g01 / gs  # stationary occupancy of s = 1
    p0 = 1.0 - p1
    e = np.exp(-(g01 + g10) * dt_s)
    return np.stack(
        [np.stack([p0 + e * p1, p1 * (1 - e)], -1), np.stack([p0 * (1 - e), p1 + e * p0], -1)],
        -2,
    )


def rates_from_flip(F, dt_s):
    """(g01, g10) [Hz] of a per-rep slow flip matrix, the exact inverse of slow_flip."""
    f01, f10 = float(F[0][1]), float(F[1][0])
    tot = f01 + f10
    if not tot > 0:
        return 0.0, 0.0
    gs = -np.log(max(1.0 - tot, 1e-12)) / dt_s
    return gs * f01 / tot, gs * f10 / tot


def _emission(z, mu, sig):
    """N(z; mu_q, sig_q) per joint state (2 s + q), shape z.shape + (4,)."""
    mu = np.asarray(mu, dtype=float)
    sig = np.asarray(sig, dtype=float)
    e = np.exp(-0.5 * ((z[..., None] - mu) / sig) ** 2) / (_SQRT2PI * sig)
    return e[..., [0, 1, 0, 1]] + 1e-300


def forward_backward(Z, mu, sig, P, p0):
    """Scaled forward-backward over independent segments Z (M, n).

    Returns (gamma (M, n, 4), xi (4, 4) summed over segments and steps, log-likelihood).
    """
    M, n = Z.shape
    B = _emission(Z, mu, sig)
    al = np.empty((M, n, 4))
    c = np.empty((M, n))
    a = p0 * B[:, 0]
    c[:, 0] = a.sum(1)
    al[:, 0] = a / c[:, :1]
    for k in range(1, n):
        a = (al[:, k - 1] @ P) * B[:, k]
        s = a.sum(1)
        c[:, k] = s
        al[:, k] = a / s[:, None]
    be = np.empty((M, n, 4))
    be[:, -1] = 1.0
    PT = P.T
    for k in range(n - 2, -1, -1):
        be[:, k] = ((B[:, k + 1] * be[:, k + 1]) @ PT) / c[:, k + 1, None]
    g = al * be
    g /= g.sum(-1, keepdims=True)
    W = B[:, 1:] * be[:, 1:] / c[:, 1:, None]
    xi = P * np.einsum("mki,mkj->ij", al[:, :-1], W)
    return g, xi, float(np.log(c).sum())


def _logit(p):
    p = np.clip(p, 1e-9, 1.0 - 1e-9)
    return np.log(p / (1.0 - p))


def _expit(x):
    return 1.0 / (1.0 + np.exp(-x))


class HMMFit:
    """Maximum-likelihood fit of the parity x blob HMM, one EM iteration per step() (the monitor
    interleaves the iterations with drawing). Z: the calibration projection, cut into
    `seg`-rep segments.

    Plain Baum-Welch crawls when the slow state is poorly resolved per rep (long rep periods,
    fast switching, overlapping Q): it gains little per iteration while still far from the
    maximum, and stopping there reads the rate low. SQUAREM (Varadhan & Roland 2008) therefore
    extrapolates after every second iteration, in unconstrained coordinates; an extrapolation
    that lowers the likelihood is dropped for the EM iterate it started from. Converged when a
    whole cycle gains less than `tol` nats.
    """

    def __init__(
        self,
        Z,
        dt_s,
        F=F_INIT,
        Q=Q_INIT,
        mu=(-1.6, 1.6),
        sig=(1.0, 1.0),
        *,
        seg=500,
        max_iter=200,
        tol=0.003,
    ):
        Z = np.asarray(Z, dtype=float).ravel()
        n = (Z.size // seg) * seg
        if n < 4 * seg:
            raise ValueError(f"HMMFit needs >= {4 * seg} reps, got {Z.size}")
        self.Z = Z[:n].reshape(-1, seg)
        self.dt_s = float(dt_s)
        self.F = np.array(F, dtype=float)
        self.Q = np.array(Q, dtype=float)
        self.mu = np.array(mu, dtype=float)
        self.sig = np.array(sig, dtype=float)
        self.max_iter, self.tol = int(max_iter), float(tol)
        self.iters, self.ll, self.done = 0, -np.inf, False
        self._x0 = None  # (parameters, log-likelihood) at the start of the current cycle
        self._ll_cycle = -np.inf  # log-likelihood at the start of the previous cycle
        self._fallback = None  # EM iterate and log-likelihood behind a pending extrapolation

    def _params(self):
        """Unconstrained coordinates: logits of F and Q, mu, log sig."""
        off = [self.F[0, 1], self.F[1, 0], *self.Q[..., 1].ravel()]
        return np.concatenate([_logit(np.array(off)), self.mu, np.log(self.sig)])

    def _set_params(self, x):
        p = _expit(x[:6])
        self.F = np.array([[1.0 - p[0], p[0]], [p[1], 1.0 - p[1]]])
        q = p[2:].reshape(2, 2)
        self.Q = np.stack([1.0 - q, q], axis=-1)
        self.mu, self.sig = x[6:8].copy(), np.exp(x[8:10])

    def step(self):
        """One EM iteration, then the SQUAREM extrapolation when it completes a cycle."""
        if self.done:
            return
        x = self._params()
        ll = self._em()
        self.iters += 1
        self.done = self.iters >= self.max_iter
        if self._fallback is not None:
            x_em, ll_em = self._fallback
            self._fallback = None
            if not ll >= ll_em:  # the extrapolation overshot (or is not finite)
                self._set_params(x_em)
                return
        self.ll = ll
        if self._x0 is None:
            self._x0 = (x, ll)
            return
        (x0, ll0), self._x0 = self._x0, None
        if ll0 - self._ll_cycle < self.tol:
            self.done = True
        self._ll_cycle = ll0
        if self.done:
            return
        x2 = self._params()
        r, v = x - x0, x2 - 2.0 * x + x0
        nv = float(np.linalg.norm(v))
        a = float(np.linalg.norm(r)) / nv if nv > 0 else 1.0
        if a > 1.0:  # a = 1 is the EM iterate x2 itself
            self._fallback = (x2, ll)
            self._set_params(x0 + 2.0 * a * r + a * a * v)

    def _em(self):
        """E and M step, the M-step tied to the product form F x Q_s'; returns the
        log-likelihood of the parameters it started from."""
        P = joint_transition(self.F, self.Q)
        g, X, ll = forward_backward(self.Z, self.mu, self.sig, P, stationary(P))
        Fc = X.reshape(2, 2, 2, 2).sum(axis=(1, 3))
        self.F = Fc / Fc.sum(1, keepdims=True)
        Qc = X.reshape(2, 2, 2, 2).sum(axis=0)  # [q, s', q']
        Qc = np.moveaxis(Qc, 1, 0)  # [s', q, q']
        self.Q = Qc / Qc.sum(-1, keepdims=True)
        gq = g[..., [0, 1]] + g[..., [2, 3]]
        den = gq.sum((0, 1))
        self.mu = (gq * self.Z[..., None]).sum((0, 1)) / den
        self.sig = np.sqrt((gq * (self.Z[..., None] - self.mu) ** 2).sum((0, 1)) / den)
        return ll

    def result(self):
        g01, g10 = rates_from_flip(self.F, self.dt_s)
        return dict(
            F=self.F.copy(),
            Q=self.Q.copy(),
            mu=self.mu.copy(),
            sig=self.sig.copy(),
            ll=self.ll,
            iters=self.iters,
            n_reps=int(self.Z.size),
            ll_per_rep=self.ll / self.Z.size,
            g01_hz=g01,
            g10_hz=g10,
            rate_hz=0.5 * (g01 + g10),
        )


def fit_parity_blob_hmm(Z, dt_s, **kw):
    """Run HMMFit to convergence; returns its result() dict."""
    fit = HMMFit(Z, dt_s, **kw)
    while not fit.done:
        fit.step()
    return fit.result()


def grid_matrices(model, rates_hz, dt_s):
    """(P (G, 4, 4), p0 (G, 4)): the model's joint matrices with its slow rate rescaled so that
    (g01 + g10) / 2 = each grid rate (g01 / g10 kept)."""
    rates = np.asarray(rates_hz, dtype=float)
    base = max(float(model["rate_hz"]), 1e-9)
    scale = rates / base
    F = slow_flip(model["g01_hz"] * scale, model["g10_hz"] * scale, dt_s)
    Qs = np.broadcast_to(np.asarray(model["Q"], dtype=float), (rates.size, 2, 2, 2))
    P = joint_transition(F, Qs)
    return P, stationary(P)


def bin_loglik(Zb, model, P, p0):
    """Log-likelihood (M, G) of independent bins Zb (M, n) under each grid matrix P (G, 4, 4)."""
    Zb = np.atleast_2d(np.asarray(Zb, dtype=float))
    M, n = Zb.shape
    B = _emission(Zb, model["mu"], model["sig"])  # (M, n, 4)
    a = p0[:, None, :] * B[None, :, 0, :]  # (G, M, 4)
    s = a.sum(-1)
    ll = np.log(s)
    a /= s[..., None]
    for k in range(1, n):
        a = np.matmul(a, P) * B[None, :, k, :]
        s = a.sum(-1)
        ll += np.log(s)
        a /= s[..., None]
    return ll.T


def ml_rate(curves, rates_hz):
    """Maximum-likelihood rate of log-likelihood curves (..., G) on a log-spaced grid.

    Parabola through the best grid point and its neighbours; returns (rate, lo, hi) [Hz], lo/hi
    the +-1 sigma points of the parabola in log rate (NaN at a grid edge, where rate is the edge).
    """
    curves = np.asarray(curves, dtype=float)
    x = np.log(np.asarray(rates_hz, dtype=float))
    h = x[1] - x[0]
    j = np.argmax(curves, -1)
    jj = np.clip(j, 1, x.size - 2)

    def take(o):
        return np.take_along_axis(curves, (jj + o)[..., None], -1)[..., 0]

    y0, y1, y2 = take(-1), take(0), take(1)
    den = y0 - 2.0 * y1 + y2
    with np.errstate(divide="ignore", invalid="ignore"):
        off = np.where(den < 0, 0.5 * (y0 - y2) / den, 0.0)
        sig = np.where(den < 0, h / np.sqrt(-den), np.nan)
    edge = (j == 0) | (j == x.size - 1)
    xv = np.where(edge, x[j], x[jj] + np.clip(off, -1.0, 1.0) * h)
    sig = np.where(edge, np.nan, sig)
    return np.exp(xv), np.exp(xv - sig), np.exp(xv + sig)


def interp_curve(curves, rates_hz, rate_hz):
    """Curves (..., G) linearly interpolated in log rate at `rate_hz` (scalar)."""
    x = np.log(np.asarray(rates_hz, dtype=float))
    t = np.clip(np.log(rate_hz), x[0], x[-1])
    j = int(np.clip(np.searchsorted(x, t) - 1, 0, x.size - 2))
    w = (t - x[j]) / (x[j + 1] - x[j])
    return (1 - w) * curves[..., j] + w * curves[..., j + 1]


def cloud_axis(i, q, prev_axis=None):
    """(center, axis) of an IQ cloud: median centre, principal axis oriented like prev_axis
    (else with axis[0] >= 0), so blob 0 / 1 keep their identity across recalibrations."""
    center = np.array([np.median(i), np.median(q)])
    ev, evec = np.linalg.eigh(np.cov(np.vstack([i, q])))
    axis = evec[:, int(np.argmax(ev))]
    ref = np.array([1.0, 0.0]) if prev_axis is None else np.asarray(prev_axis, dtype=float)
    if float(axis @ ref) < 0:
        axis = -axis
    return center, axis


class _Grow:
    """Append-only numpy array with amortised growth; .a is the filled view."""

    def __init__(self, width=None, dtype=float):
        self._w = width
        shape = (64,) if width is None else (64, width)
        self._buf = np.empty(shape, dtype=dtype)
        self.n = 0

    def extend(self, rows):
        rows = np.asarray(rows, dtype=self._buf.dtype)
        k = rows.shape[0]
        if self.n + k > self._buf.shape[0]:
            new = np.empty(
                (max(2 * self._buf.shape[0], self.n + k),) + self._buf.shape[1:],
                dtype=self._buf.dtype,
            )
            new[: self.n] = self._buf[: self.n]
            self._buf = new
        self._buf[self.n : self.n + k] = rows
        self.n += k

    @property
    def a(self):
        return self._buf[: self.n]


# ---------------------------------------------------------------- live estimator
class LiveRateEstimator:
    """Bin-by-bin switching rate and burst evidence of one streamed acquisition.

    feed(i, q) appends undriven reads in rep order; work(budget_s) advances the calibration
    and analyses every complete bin it can within the budget. Per-bin outputs (rep_start,
    p_high, amp, rate_fast / _lo / _hi, rate_slow / _lo / _hi, model_rate, llr, llr_window,
    ll_model) are numpy views; `models` lists every calibration, `bursts` every burst
    (rep_start, rep_end, peak_llr, peak_rate_hz, window_bins).
    """

    def __init__(
        self,
        rep_period_us,
        *,
        bin_ms=10.0,
        fast_window_ms=100.0,
        slow_window_ms=1000.0,
        cal_s=10.0,
        cal_max_reps=150_000,
        recal_every_s=30.0,
        burst_factor=4.0,
        burst_llr=15.0,
        health_drop=0.04,
        health_window_s=1.0,
        mismatch_cal_s=3.0,
        rates_hz=RATE_GRID_HZ,
        seg=500,
        warm=None,
    ):
        self.T_us = float(rep_period_us)
        self.dt_s = self.T_us * 1e-6
        self.nb = max(4, int(round(bin_ms * 1e3 / self.T_us)))
        self.bin_s = self.nb * self.dt_s
        self.fast_bins = max(1, int(round(fast_window_ms * 1e-3 / self.bin_s)))
        self.slow_bins = max(1, int(round(slow_window_ms * 1e-3 / self.bin_s)))
        self.seg = int(seg)
        self.cal_reps = max(8 * self.seg, min(int(cal_s / self.dt_s), int(cal_max_reps)))
        self.recal_reps = int(recal_every_s / self.dt_s)
        self.mismatch_cal_reps = max(8 * self.seg, int(mismatch_cal_s / self.dt_s))
        self.health_bins = max(5, int(round(health_window_s / self.bin_s)))
        self._mismatch_since = None  # rep where the data stopped fitting the model
        self.burst_factor, self.burst_llr = float(burst_factor), float(burst_llr)
        self.health_drop = float(health_drop)
        self.rates = np.asarray(rates_hz, dtype=float)
        self.burst_windows = tuple(w for w in BURST_WINDOWS_BINS)
        self.warm = warm  # a previous acquisition's model: starting point of the first fit

        self._iq = _Grow(2, np.float32)
        self._base = 0  # absolute rep index of self._iq row 0
        self.n_received = 0
        self.next_bin = 0  # absolute rep index where the next bin starts
        self.model = None
        self.models = []
        self._fit = None  # (HMMFit, calibration meta) while a calibration runs
        self._last_cal_rep = 0
        self._next_cal_rep = 0
        self._failed_until = 0  # reps before this end a failed first calibration: never used
        self.mismatches = []  # [rep_from, rep_to or None]: data that did not fit the model
        self.status = "waiting for data"

        G = self.rates.size
        self._ll = _Grow(G, np.float64)
        self.rep_start = _Grow(None, np.int64)
        self.p_high = _Grow()
        self.amp = _Grow()
        self.model_rate = _Grow()
        self.model_index = _Grow(None, np.int64)
        self.ll_model = _Grow()  # per-rep log-likelihood at the calibrated rate
        self.llr = _Grow()
        self.llr_window = _Grow(None, np.int64)
        self.rate_fast = _Grow(3)
        self.rate_slow = _Grow(3)
        self.bursts = []
        self._open_burst = None

    # -------------------------------------------------------------- input
    def feed(self, i, q):
        rows = np.column_stack(
            [np.asarray(i, np.float32).ravel(), np.asarray(q, np.float32).ravel()]
        )
        self._iq.extend(rows)
        self.n_received += rows.shape[0]

    def _rows(self, a, b):
        return self._iq.a[a - self._base : b - self._base]

    def _trim(self):
        if self.model is None and self._failed_until > self.next_bin:
            self.next_bin = self._failed_until  # no model from those reps: skip them
        keep_from = min(self.next_bin, max(0, self.n_received - self.cal_reps))
        drop = keep_from - self._base
        if drop > 4 * self.cal_reps:
            rest = self._iq.a[drop:]
            self._iq = _Grow(2, np.float32)
            self._iq.extend(rest)
            self._base = keep_from

    # -------------------------------------------------------------- calibration
    def _maybe_start_cal(self):
        """Schedule: the first cal_reps reps; every recal_every_s on the last cal_reps; on a
        model mismatch, mismatch_cal_s of data after the change, then (refine) a full cal_reps
        of it."""
        if self._fit is not None:
            return
        n = self.n_received
        if self.model is None:
            start = self._failed_until
            if n - start >= self.cal_reps:
                self._start_cal(start, start + self.cal_reps, "first")
            return
        if self._mismatch_since is not None:
            if n - self._mismatch_since >= self.mismatch_cal_reps:
                a = max(self._mismatch_since, n - self.cal_reps)
                self._start_cal(a, n, "model mismatch")
                # refine once a full calibration window of post-change data exists
                self._next_cal_rep = min(self._next_cal_rep, self._mismatch_since + self.cal_reps)
                self._mismatch_since = None
            return
        if n >= self._next_cal_rep:
            reason = "scheduled" if n - self._last_cal_rep >= self.recal_reps else "refine"
            self._start_cal(n - self.cal_reps, n, reason)
        elif self._unhealthy():
            self._mismatch_since = int(self.rep_start.a[-self.health_bins])
            self.mismatches.append(
                [max(0, self._mismatch_since - self.health_bins * self.nb), None]
            )
            for b in self.bursts:
                b["suspect"] = self.is_suspect(b)
            self.status = "model mismatch (offset-charge jump?): recalibrating on new data"

    def _unhealthy(self):
        """The last health window stops fitting the model: its per-rep log-likelihood at the
        calibrated rate moved by more than health_drop either way from the model's first
        health window (2026-11-11 15:05 pass: 1 s windows within +-0.007 sd before an offset-
        charge jump, +0.06..0.10 after), or its rate sits at the bottom of the grid."""
        m = self.model
        if m is None or self.ll_model.n < self.health_bins:
            return False
        idx = self.model_index.a[-self.health_bins :]
        if np.any(idx != m["index"]):
            return False  # the window still holds bins of an older model
        recent = self.ll_model.a[-self.health_bins :]
        if m.get("ll_ref") is None:
            m["ll_ref"] = float(np.mean(recent))  # reference: the model's first full window
            return False
        if abs(float(np.mean(recent)) - m["ll_ref"]) > self.health_drop:
            return True
        return bool(np.all(self.rate_slow.a[-self.health_bins :, 0] <= 1.5 * self.rates[0]))

    def _start_cal(self, a, b, reason):
        a = max(a, self._base)
        self._last_cal_rep = b
        self._next_cal_rep = b + self.recal_reps
        rows = self._rows(a, b).astype(float)
        i, q = rows[:, 0], rows[:, 1]
        prev = self.model or self.warm
        center, axis = cloud_axis(i, q, None if prev is None else prev["axis"])
        proj = (i - center[0]) * axis[0] + (q - center[1]) * axis[1]
        blobs = fit_two_gaussians(proj)
        if blobs is None:
            self.status = f"calibration failed on reps {a}..{b}: no two-blob fit"
            if self.model is None:
                self._failed_until = b
            return  # with a model: keep it, retry at the next schedule
        mu, sd = blobs["means"], blobs["sigmas"]
        if not blobs["two_blobs"]:
            # The histogram alone shows one blob, but the HMM also uses the correlation from shot to
            # shot: start it from an even split of the cloud.
            mu = np.mean(proj) + np.array([-0.75, 0.75]) * np.std(proj)
            sd = np.full(2, np.sqrt(1 - 0.75**2) * np.std(proj))
        mid, sg = float(np.mean(mu)), float(np.mean(sd))
        z = (proj - mid) / sg
        init = dict(mu=(mu - mid) / sg, sig=sd / sg)
        if prev is not None:
            init.update(F=prev["F"], Q=prev["Q"])
        self._fit = (
            HMMFit(z, self.dt_s, seg=self.seg, **init),
            dict(
                center=center,
                axis=axis,
                mid=mid,
                sigma=sg,
                rep_from=int(a),
                rep_to=int(b),
                reason=reason,
                started=time.time(),
            ),
        )
        self.status = f"calibrating ({reason}) on reps {a}..{b}"

    def _advance_cal(self, t_end):
        while self._fit is not None and time.perf_counter() < t_end:
            fit, meta = self._fit
            fit.step()
            if fit.done:
                self._install(fit, meta)

    def _install(self, fit, meta):
        res = fit.result()
        model = dict(meta, **res)
        model["P"], model["p0"] = grid_matrices(model, self.rates, self.dt_s)
        model["index"] = len(self.models)
        model["rep_installed"] = int(self.n_received)
        model["cal_seconds"] = time.time() - meta["started"]
        self.models.append(model)
        self.model = model
        self._fit = None
        if (
            meta["reason"] == "model mismatch"
            and self.mismatches
            and self.mismatches[-1][1] is None
        ):
            self.mismatches[-1][1] = int(self.n_received)
        self.status = (
            f"model {model['index']} ({meta['reason']}): {model['rate_hz']:.0f} Hz "
            f"(g01 {model['g01_hz']:.0f}, g10 {model['g10_hz']:.0f}), {fit.iters} EM iterations"
        )

    # -------------------------------------------------------------- bins
    def _analyse_bins(self, t_end, max_batch=50):
        m = self.model
        while m is not None and time.perf_counter() < t_end:
            n_full = (self.n_received - self.next_bin) // self.nb
            if n_full <= 0:
                return
            k = min(n_full, max_batch)
            a, b = self.next_bin, self.next_bin + k * self.nb
            rows = self._rows(a, b).astype(float)
            i, q = rows[:, 0], rows[:, 1]
            proj = (i - m["center"][0]) * m["axis"][0] + (q - m["center"][1]) * m["axis"][1]
            z = ((proj - m["mid"]) / m["sigma"]).reshape(k, self.nb)
            ll = bin_loglik(z, m, m["P"], m["p0"])
            self._ll.extend(ll)
            self.rep_start.extend(a + self.nb * np.arange(k))
            self.p_high.extend((z > 0).mean(1))
            self.amp.extend(np.hypot(i, q).reshape(k, self.nb).mean(1))
            self.model_rate.extend(np.full(k, m["rate_hz"]))
            self.model_index.extend(np.full(k, m["index"]))
            self.ll_model.extend(interp_curve(ll, self.rates, m["rate_hz"]) / self.nb)
            self._windows(k, m)
            self.next_bin = b

    def _windows(self, k, m):
        """Fast / slow window rates and burst evidence of the last k bins."""
        L = self._ll.a
        n = L.shape[0]
        wmax = max(self.slow_bins, max(self.burst_windows))
        lo = max(0, n - k - wmax)
        S = np.vstack([np.zeros(L.shape[1]), np.cumsum(L[lo:], axis=0)])  # S[j] = sum L[lo:lo+j]
        idx = np.arange(n - k, n) - lo + 1  # S index just past each new bin

        def window(w):
            start = np.maximum(idx - w, 0)
            return S[idx] - S[start]

        for w, out in ((self.fast_bins, self.rate_fast), (self.slow_bins, self.rate_slow)):
            r, rlo, rhi = ml_rate(window(w), self.rates)
            out.extend(np.column_stack([r, rlo, rhi]))
        hi = self.rates >= self.burst_factor * m["rate_hz"]
        best = np.full(k, -np.inf)
        best_w = np.zeros(k, np.int64)
        if hi.any():
            for w in self.burst_windows:
                W = window(w)
                v = W[:, hi].max(1) - interp_curve(W, self.rates, m["rate_hz"])
                better = v > best
                best[better], best_w[better] = v[better], w
        self.llr.extend(best)
        self.llr_window.extend(best_w)
        self._track_bursts(k)

    def _track_bursts(self, k):
        n = self.llr.n
        for j in range(n - k, n):
            v = self.llr.a[j]
            if v >= self.burst_llr:
                w = int(self.llr_window.a[j])
                start = int(self.rep_start.a[max(0, j - w + 1)])
                end = int(self.rep_start.a[j]) + self.nb
                if self._open_burst is None:
                    self._open_burst = dict(
                        rep_start=start,
                        rep_end=end,
                        peak_llr=float(v),
                        peak_rate_hz=float(self.rate_fast.a[j, 0]),
                        window_bins=w,
                        bin_last=j,
                    )
                else:
                    ob = self._open_burst
                    ob.update(rep_start=min(ob["rep_start"], start), rep_end=end, bin_last=j)
                    if v > ob["peak_llr"]:
                        ob.update(
                            peak_llr=float(v),
                            window_bins=w,
                            peak_rate_hz=float(self.rate_fast.a[j, 0]),
                        )
            elif self._open_burst is not None and j - self._open_burst["bin_last"] > 3:
                self.close_burst()

    def close_burst(self):
        """Close the burst being tracked (if any) and return it."""
        if self._open_burst is not None:
            ob = self._open_burst
            ob.pop("bin_last", None)
            ob["suspect"] = self.is_suspect(ob)
            ob["model_index"] = None if self.model is None else self.model["index"]
            self.bursts.append(ob)
            self._open_burst = None
            return ob
        return None

    def is_suspect(self, burst):
        """True when the burst overlaps data that did not fit the model (an offset-charge jump
        or a readout change can look like fast switching to a stale model)."""
        if self._mismatch_since is not None and burst["rep_end"] >= self._mismatch_since:
            return True
        return any(
            a <= burst["rep_end"] and (b is None or burst["rep_start"] <= b)
            for a, b in self.mismatches
        )

    # -------------------------------------------------------------- driver
    def work(self, budget_s=0.1):
        """Advance calibration and bin analysis for up to budget_s seconds; returns the number
        of new bins."""
        t_end = time.perf_counter() + budget_s
        n0 = self.llr.n
        self._maybe_start_cal()
        self._advance_cal(t_end)
        self._analyse_bins(t_end)
        self._trim()
        return self.llr.n - n0

    @property
    def backlog_reps(self):
        return self.n_received - self.next_bin

    def idle(self):
        """Nothing left to do after work(): no calibration running and every complete bin
        analysed (or no model, and not enough data for a first calibration)."""
        return self._fit is None and (self.backlog_reps < self.nb or self.model is None)

    def bin_center_rep(self):
        return self.rep_start.a + 0.5 * self.nb


def simulate_record(n, model, dt_s, rate_scale=None, rng=None):
    """Projection z (n,) drawn from a model dict (F from g01/g10 x rate_scale per rep, Q, mu,
    sig). rate_scale: None (1) or an (n,) array of per-rep multipliers. For tests and replay."""
    rng = np.random.default_rng(rng)
    scale = np.ones(n) if rate_scale is None else np.asarray(rate_scale, dtype=float)
    Q = np.asarray(model["Q"], dtype=float)
    levels = np.unique(scale)
    Ps = {
        s: joint_transition(slow_flip(model["g01_hz"] * s, model["g10_hz"] * s, dt_s), Q)
        for s in levels
    }
    cum = {s: np.cumsum(P, 1) for s, P in Ps.items()}
    states = np.empty(n, np.int64)
    u = rng.random(n)
    states[0] = int(np.searchsorted(np.cumsum(stationary(Ps[scale[0]])), u[0]))
    for k in range(1, n):
        states[k] = min(int(np.searchsorted(cum[scale[k]][states[k - 1]], u[k])), 3)
    qb = states % 2
    mu = np.asarray(model["mu"], dtype=float)
    sig = np.asarray(model["sig"], dtype=float)
    return mu[qb] + sig[qb] * rng.standard_normal(n), states
