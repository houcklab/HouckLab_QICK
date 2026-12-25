"""Joint tune-up of a pi/2 pulse: error-amplifying trains, response surface, EF calibration fits.

Two kinds of sequences, because each is blind to something the other one sees.

Trains (`train_names`) repeat a pulse k times and measure, to first order in k,
  eps   the rotation angle minus pi/2 [rad],
  zeta  the rotation about z per pulse [rad]: a pulse is Rz(zeta/2) Rx(pi/2 + eps) Rz(zeta/2),
  phi   the rotation about z per idle slot [rad].
`fit_trains` fits all of them together with the exact rotation of the Bloch vector, from k = 1 up, so
that the branch is fixed by the short trains and the precision by the long ones. A phase error makes
the angle of a train of equal pulses larger (a tilted axis), which a fit of eps alone would absorb.
Trains do not see leakage, and a pulse that spills into the next one biases them (gates-1q report,
section 7: up to four times the reachable error).

Random Clifford circuits (analysis.clifford_rb) see every error with the weight it has in use. Their
contrast against several parameters at once is a paraboloid; `fit_surface` finds its minimum. The
loss of contrast is quadratic in the errors, so it has no sign and no capture range: trains first.

Signals are differences of pairs: d = P0(-) - P0(+), P0 the readout-corrected probability of 0, + and - being
two versions of a sequence that end in opposite states. Offsets, relaxation towards |0> and, for any
position of its cloud, population of |2> drop out of the difference; what leaked is missing from d.
"""

import numpy as np
from scipy.optimize import least_squares

from qicklab.analysis.clifford_rb import GATES_PER_CLIFFORD, fit_contrast, fit_leakage

HALF_PI = np.pi / 2
# loss of contrast (-ln d) per pulse of random circuits: angle error eps^2 / 3, phase error zeta^2 / 6. They only
# set the steps. Errors of neighboring pulses add, so the exact numbers are 0.45 and 0.23, and a step adds
# a third more than planned; everything quoted was simulated with these steps
LOSS_EPS, LOSS_ZETA = 1 / 3, 1 / 6
STIFF = 3.0  # an unresolved curvature is raised by this many of its standard errors

# --- trains ------------------------------------------------------------------------------------

_BODY = {
    "angle": lambda k: ["X"] * (4 * k),  # d = sin(4 k eps)
    "angle_ref": lambda k: ["X"] * (4 * k + 1),  # d = cos((4 k + 1) eps)
    "phase": lambda k: ["X", "-X"] * k,  # d = k zeta
    "idle": lambda k: ["X"] + ["I"] * k,  # d = sin(k phi)
    "idle_ref": lambda k: ["X"] + ["I"] * k,  # d = cos(k phi)
}
_LAST = {"angle": "X", "angle_ref": "X", "phase": "Y", "idle": "Y", "idle_ref": "X"}


def train_names(kind, k):
    """(+, -): the gate names of the two versions of a train."""
    return [_BODY[kind](k) + [sign + _LAST[kind]] for sign in ("", "-")]


# rotations as unit quaternions (w, x, y, z), one array per component
def _then(q, p):
    """Rotation q, then rotation p."""
    (w, x, y, z), (a, b, c, d) = q, p
    return (a * w - b * x - c * y - d * z, a * x + b * w + c * z - d * y,
            a * y - b * z + c * w + d * x, a * z + b * y - c * x + d * w)  # fmt: skip


def _rz(angle):
    return np.cos(angle / 2), 0.0, 0.0, np.sin(angle / 2)


def _pulse(eps, zeta, phase=0.0):
    """A pulse about the axis at `phase` from +x."""
    half = (HALF_PI + eps) / 2
    q = _then(_rz(zeta / 2 - phase), (np.cos(half), np.sin(half), 0.0, 0.0))
    return _then(q, _rz(zeta / 2 + phase))


def _power(q, k):
    s = np.sqrt(q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
    half = k * np.arctan2(s, q[0])
    f = np.sin(half) / np.where(s < 1e-12, 1.0, s)
    return np.cos(half), *(f * v for v in q[1:])


def _polarization(q):
    """z component of the state that q makes of |0>."""
    return 1 - 2 * (q[1] ** 2 + q[2] ** 2)


def train_signal(kind, k, eps, zeta, phi):
    """d of a train without decay; all arguments but `kind` broadcast."""
    x = _pulse(eps, zeta)
    if kind in ("angle", "angle_ref"):
        body = _power(x, 4 * k + (kind == "angle_ref"))
    elif kind == "phase":
        body = _power(_then(x, _pulse(eps, zeta, np.pi)), k)
    else:
        body = _then(x, _rz(k * phi))
    turn = HALF_PI if _LAST[kind] == "Y" else 0.0
    plus, minus = (_polarization(_then(body, _pulse(eps, zeta, turn + s))) for s in (0.0, np.pi))
    return (minus - plus) / 2


def scan_signal(factor, eps, zeta):
    """P1 after two pulses whose gain is `factor` times the one with angle pi/2 + eps."""
    x = _pulse((HALF_PI + eps) * factor - HALF_PI, zeta)
    return (1 - _polarization(_then(x, x))) / 2


def _length(kind, k):
    return {"angle": 4 * k, "angle_ref": 4 * k + 1, "phase": 2 * k}.get(kind, k)


def fit_trains(trains, d, err, scan=None, max_chi2=4.0):
    """Joint fit of eps and zeta of every setting and of phi.

    trains: [(setting, kind, k), ...] with settings 0..n-1, of which only 0 may have idle trains
    (without any, phi_err is NaN and phi means nothing); d, err: their signals.
    scan: (gain factors, signals, errors) of two pulses at other gains of setting 0; it tells pi/2
    from 3 pi/2 and other multiples that every train of equal gain confuses.
    Returns dict(eps, eps_err, zeta, zeta_err (arrays over settings), phi, phi_err, scale, chi2, margin, ok,
    reason). margin: chi2 of the next best branch minus the best one.
    """
    d, err = np.asarray(d, float), np.asarray(err, float)
    where = np.array([t[0] for t in trains])
    n = where.max() + 1
    idle = np.array([t[1].startswith("idle") for t in trains])
    size = np.array([_length(t[1], t[2]) for t in trains])

    def split(p):
        return p[:n], p[n : 2 * n], p[2 * n], p[2 * n + 1], p[2 * n + 2], p[2 * n + 3]

    kinds = np.array([t[1] for t in trains])
    ks = np.array([t[2] for t in trains])

    def residuals(p, limit=np.inf):
        """Residuals of one parameter vector, or of many in the columns of p. Trains longer than
        `limit` are left out."""
        p = np.asarray(p)
        eps, zeta, phi, scale, driven, free = split(p.reshape(len(p), -1))
        out = []
        for kind in dict.fromkeys(kinds):
            rows = np.flatnonzero((kinds == kind) & (size <= limit))
            s, col = where[rows], (slice(None), None)
            decay = np.exp(-size[rows][col] * (free if idle[rows].any() else driven))
            model = scale * decay * train_signal(kind, ks[rows][col], eps[s], zeta[s], phi)
            out.append((model - d[rows][col]) / err[rows][col])
        if scan is not None:
            x, y, e = (np.asarray(v, float)[:, None] for v in scan)
            out.append((scale * scan_signal(x, eps[0], zeta[0]) - y) / e)
        return np.concatenate(out).reshape(-1, *p.shape[1:])

    def jacobian(p, limit=np.inf):
        h = np.r_[np.full(2 * n + 1, 1e-5), 1e-4, 1e-6, 1e-6]
        steps = np.concatenate([p[:, None] + np.diag(h), p[:, None] - np.diag(h)], 1)
        r = residuals(steps, limit)
        return (r[:, : len(p)] - r[:, len(p) :]) / (2 * h)

    # start values on a grid: phi from the idle trains, then eps and zeta of setting 0; the others
    # are small changes of it
    def grid_search(rows, axes, extra=None):
        """Grid points sorted by the misfit; each has its own best scale; one per local minimum."""
        mesh = np.meshgrid(*axes, indexing="ij")
        ab, bb, aa = 0.0, 0.0, 0.0
        for r in rows:
            m = train_signal(*trains[r][1:], *mesh)
            ab, bb, aa = (
                ab + m * d[r] / err[r] ** 2,
                bb + m**2 / err[r] ** 2,
                aa + (d[r] / err[r]) ** 2,
            )
        if extra is not None:
            for x, y, e in zip(*extra, strict=True):
                m = scan_signal(x, mesh[0], mesh[1])
                ab, bb, aa = ab + m * y / e**2, bb + m**2 / e**2, aa + (y / e) ** 2
        scale = np.clip(ab / np.maximum(bb, 1e-9), 0.05, None)
        misfit = aa - 2 * scale * ab + scale**2 * bb
        padded = np.pad(misfit, 1, constant_values=np.inf)
        core = tuple(slice(1, -1) for _ in axes)
        low = np.ones(misfit.shape, bool)
        for axis in range(misfit.ndim):
            for step in (1, -1):
                low &= misfit <= np.roll(padded, step, axis)[core]
        order = np.argwhere(low)[np.argsort(misfit[low])]
        return [(tuple(m[tuple(i)] for m in mesh), scale[tuple(i)]) for i in order]

    short = size <= 9
    phi_axis = np.linspace(-np.pi, np.pi, 121)
    phi0 = 0.0
    if idle.any():
        phi0 = grid_search(np.flatnonzero(idle), ([0.0], [0.0], phi_axis))[0][0][2]
    wide = scan is not None
    axes = (np.linspace(-1.2, 4.0, 105) if wide else np.linspace(-0.4, 0.4, 17),
            np.linspace(-1.4, 1.4, 29), [0.0])  # fmt: skip
    starts = grid_search(np.flatnonzero((where == 0) & ~idle & short), axes, scan)
    fits = []
    low = np.concatenate([np.full(n, -1.5), np.full(n + 1, -np.pi), [0.02, 0.0, 0.0]])
    high = np.concatenate([np.full(n, 6.0), np.full(n + 1, np.pi), [5.0, 0.5, 0.5]])
    for (eps0, zeta0, _), scale in starts[:3]:
        p0 = [eps0] * n + [zeta0] * n + [phi0, scale, 1e-3, 1e-3]
        # each step to longer trains starts where the shorter ones leave less than a turn open
        for limit in (9, 33, np.inf):
            fit = least_squares(
                residuals, np.clip(p0, low + 1e-6, high - 1e-6), jacobian, bounds=(low, high),
                x_scale=np.r_[np.full(2 * n + 1, 0.01), 0.1, 1e-3, 1e-3], max_nfev=30, args=(limit,),
            )  # fmt: skip
            p0 = fit.x
        fits.append(fit)
    fits.sort(key=lambda f: f.cost)
    best = fits[0]
    away = [f for f in fits[1:] if np.abs(f.x[[0, n]] - best.x[[0, n]]).max() > 0.05]
    dof = max(1, len(best.fun) - len(best.x))
    chi2 = 2 * best.cost / dof
    margin = 2 * (away[0].cost - best.cost) / max(1.0, chi2) if away else np.inf
    used = np.any(best.jac != 0, axis=0)  # phi and the free decay are not, without idle trains
    e = np.full(len(best.x), np.nan)
    e[used] = np.linalg.norm(np.linalg.pinv(best.jac[:, used]), axis=1)
    e *= np.sqrt(max(1.0, chi2))
    eps, zeta, phi, scale, *_ = split(best.x)
    reason = ""
    if not scale > 4 * e[2 * n + 1]:
        reason = "the trains show no contrast"
    elif margin < 9:
        reason = "two rotation angles fit the short trains equally well"
    elif chi2 > max_chi2:
        reason = (
            f"the trains are not rotations of a two-level system (chi2 {chi2:.1f}): the frequency moves "
            "or is split in two (charge parity), or the pulses leak strongly"
        )
    return {"eps": eps, "eps_err": e[:n], "zeta": zeta, "zeta_err": e[n : 2 * n], "phi": float(phi),
            "phi_err": float(e[2 * n]), "scale": float(scale), "chi2": float(chi2),
            "margin": float(margin), "ok": not reason, "reason": reason}  # fmt: skip


# --- random circuits ---------------------------------------------------------------------------


def pair_signals(p, err):
    """(d, d_err, out, out_err) of random circuits played in two versions, one that ends in |0> and
    the same with a pi pulse behind it.

    p, err: (..., version, state) probabilities of 0, 1, 2, or of 0 and "not 0", and their errors.
    d = P0(first) - P0(second) loses the whole error of the rotations, but only half of the leakage,
    whatever |2> reads as. out is the population of |2>, or without a |2> reference
    1 - P0(first) - P0(second): the leakage times an unknown factor between 1 (|2> reads as 1) and
    -1 (as 0). With two different circuits the coherent errors would not cancel in this sum.
    """
    d = p[..., 0, 0] - p[..., 1, 0]
    d_err = np.hypot(err[..., 0, 0], err[..., 1, 0])
    if p.shape[-1] > 2:
        return d, d_err, p[..., 2].mean(-1), np.hypot(err[..., 0, 2], err[..., 1, 2]) / 2
    return d, d_err, 1 - p[..., 0, 0] - p[..., 1, 0], d_err


def circuit_loss(d, out, out_err, weight=2.0):
    """What random circuits lose at each setting, as one number to minimize: -ln <d> + weight <out>.

    Arguments: (setting, circuit), from pair_signals. The sign of `out` is the one of its mean over
    all settings; if that is not resolved, nothing leaks and it is left out. weight 2: d has only half
    of the leakage, and at the end of a long circuit part of it has returned.
    Returns the loss (setting) and the loss without each of the circuits (circuit, setting).
    """
    n = d.shape[1]
    mean, mean_err = out.mean(), np.sqrt(np.mean(out_err**2) / out.size)
    seen = np.sign(mean) if abs(mean) > max(4 * mean_err, 0.005) else 0.0

    def loss(keep):
        return -np.log(np.maximum(d[:, keep].mean(1), 0.02)) + weight * seen * out[:, keep].mean(1)

    return loss(slice(None)), np.array([loss(np.arange(n) != i) for i in range(n)])


def benchmark(m, d, out, out_err):
    """Error and leakage per gate from paired circuits: d, out, out_err (length, circuit), m Cliffords.

    Errors by the jackknife over the circuits, so they hold the scatter between circuits as well as
    the shot noise. Without a |2> reference `leakage` is a lower bound of its size, and `error` misses
    half of what it misses. Returns dict(ok, error, error_err, leakage, leakage_err, jackknife, lengths,
    contrast, contrast_err, outside, outside_err, fit = (r per Clifford without leakage, B)).
    """
    m, n = np.asarray(m, float), d.shape[1]
    se = np.full(len(m), max(np.sqrt(np.mean(out_err**2) / n), 1e-4))

    def rates(keep):
        rb = fit_contrast(m, d[:, keep].mean(1), np.full(len(m), 0.02))
        leak = fit_leakage(m, out[:, keep].mean(1), se, (0.0, 0.05))["L1"]
        return rb["r"] + abs(leak) / 2, abs(leak), rb["r"], rb["B"]

    z = d.mean(1)
    r = {"ok": False, "error": np.nan, "error_err": np.nan, "leakage": np.nan, "leakage_err": np.nan,
         "lengths": m, "contrast": z, "contrast_err": d.std(1, ddof=1) / np.sqrt(n),
         "outside": out.mean(1), "outside_err": out.std(1, ddof=1) / np.sqrt(n)}  # fmt: skip
    if not z[0] > 0.3:
        return r
    try:
        best = np.array(rates(slice(None)))
        each = np.array([rates(np.arange(n) != i) for i in range(n)])
    except (RuntimeError, ValueError):
        return r
    e = np.sqrt((n - 1) * np.var(each, axis=0))
    k = GATES_PER_CLIFFORD
    r.update(ok=bool(best[0] > 0), error=best[0] / k, error_err=e[0] / k, leakage=best[1] / k,
             leakage_err=e[1] / k, jackknife=each[:, 0] / k, fit=best[2:])  # fmt: skip
    return r


def design(n):
    """Settings of one round for n parameters: the center, +1 of each, -1 of each. No corners: errors
    about different axes add up in random circuits without a cross term, and what the derivative
    part does to angle and phase is taken back before (GateTuneup._moved)."""
    return np.vstack([np.zeros((1, n)), np.eye(n), -np.eye(n)])


def fit_surface(u, y, y_without, known=(), near=(), reach=1.5):
    """Minimum of y = a + b u + c u^2 over the settings u (rows, in units of the step sizes).

    y_without: y with one circuit left out (circuit, setting); every error below is the jackknife over
    them. known: the expected curvature of the first parameters, taken with an error of 40 percent;
    near: how far from the center their minimum can be (standard deviation), from the trains.
    A direction whose slope and curvature are not resolved holds the center: each curvature is
    stiffened by STIFF times its own standard error, less when the slope is significant; no step is
    longer than `reach`. Returns dict(step, step_err, step_cov, center, center_err, drop, drop_err, left,
    curvature, curvature_err, resolved, slope, slope_err); drop: how much lower y is at the step;
    left: how much lower each parameter could make it within `reach`, slope and curvature both one
    standard error on the hopeful side. A small step alone proves nothing: it may be the stiffness.
    """
    u = np.asarray(u, float)
    n = u.shape[1]
    square, linear = slice(1 + n, 1 + 2 * n), slice(1, 1 + n)

    def terms(v):
        v = np.atleast_2d(v)
        return np.column_stack([np.ones(len(v)), v, v**2])

    rows = np.eye(1 + 2 * n)[square][: len(known)]
    prior = 0.02 / 0.4 / np.asarray(known, float).reshape(-1, 1)  # against an error of 0.02 of y
    A = np.linalg.pinv(np.vstack([terms(u), prior * rows]))

    def solve(y):
        return A @ np.append(y, np.full(len(known), 0.02 / 0.4))

    def spread(x):
        return (len(x) - 1) * np.cov(np.array(x).T, bias=True)

    p, each = solve(y), np.array([solve(v) for v in y_without])
    sd = np.sqrt(np.maximum(np.diag(spread(each)), 1e-20))
    noise = 2 * sd[linear] / np.maximum(np.abs(p[linear]), 1e-12)
    stiff = STIFF * sd[square] * np.minimum(1, noise**2)
    k = len(near)
    stiff[:k] = sd[linear][:k] ** 2 / (4 * np.asarray(known)[:k] * np.asarray(near) ** 2)

    def step(p):
        out = -0.5 * p[linear] / np.maximum(np.maximum(p[square], 0) + stiff, 1e-3)
        return out / max(1.0, np.abs(out).max() / reach)

    def drop(p, move):
        return -float((terms(move) - terms(np.zeros(n)))[0] @ p)

    s = np.linspace(0, reach, 31)[:, None]
    hope = (np.abs(p[linear]) + sd[linear]) * s - np.maximum(p[square] - sd[square], 0) * s**2
    move = step(p)
    cov = spread([step(v) for v in each])
    return {"step": move, "step_err": np.sqrt(np.diag(cov)), "step_cov": cov, "center": float(p[0]),
            "center_err": sd[0], "left": hope.max(0), "drop": drop(p, move), "slope": p[linear], "slope_err": sd[linear],
            "drop_err": float(np.sqrt(spread([drop(v, move) for v in each]))), "curvature": p[square],
            "curvature_err": sd[square], "resolved": p[square] > 3 * sd[square]}  # fmt: skip


# --- 1-2 transition ----------------------------------------------------------------------------


MIN_MOVED = 0.7  # a 1-2 pulse that moves less of level 1 is no pi pulse
GOOD_MOVED = 0.85  # below, the line is split, or level 2 decays during the readout


def _fit_shape(shape, x, shots, starts, low, high):
    """Least squares fit of mean(shots) = a + b shape(x, *p), shots (point, shot), complex a and b.
    Returns (p, errors, (a, b), significance of b).

    The signal is turned onto the real axis, and both parts have the weights of their own scatter:
    shots that are divided between two levels scatter along the signal, most of all on the flanks."""
    x, z = np.asarray(x, float), np.mean(shots, axis=1)
    turn = np.exp(-0.5j * np.angle(np.sum((z - z.mean()) ** 2)))
    parts = [((shots * turn).real, 1 / turn), ((shots * turn).imag, 1j / turn)]
    parts = [(v.mean(1), v.std(1, ddof=1) / np.sqrt(v.shape[1]), unit) for v, unit in parts]

    def solve(s):
        """Residuals in errors, (a, b) and the squared significance of b."""
        res, c, seen = [], np.zeros(2, complex), 0.0
        for y, err, unit in parts:
            A = np.column_stack([np.ones(len(x)), s]) / err[:, None]
            k, *_ = np.linalg.lstsq(A, y / err, rcond=None)
            res.append(y / err - A @ k)
            c += k * unit
            seen += k[1] ** 2 * np.sum(((s - np.average(s, weights=err**-2.0)) / err) ** 2)
        return np.concatenate(res), c, seen

    def res(p):
        return solve(shape(x, *p))[0]

    width = np.subtract(high, low)
    fits = [
        least_squares(res, s, bounds=(low, high), max_nfev=60, x_scale=width / 10) for s in starts
    ]
    fit = min(fits, key=lambda f: f.cost)
    var = max(1.0, 2 * fit.cost / max(1, 2 * len(z) - 4 - len(fit.x)))
    err = np.sqrt(np.diag(np.linalg.pinv(fit.jac.T @ fit.jac)) * var)
    _, c, seen = solve(shape(x, *fit.x))
    return fit.x, err, c, np.sqrt(seen / var)


def moved_share(shots, before, b):
    """(share of level 1 that a pulse carries to 2 when it displaces the mean signal by b, error).

    shots, before: IQ (point, shot) with and without that pulse at several strengths. Where 2 reads is not
    known, so the displacement P d alone does not give P. The scatter does: along d it grows by P (1 - P) d^2."""
    x, y = ((v * np.conj(b) / abs(b)).real for v in (shots, before))
    n = x.shape[1]
    noise = (x.var(1, ddof=1) + y.var(1, ddof=1)) / n
    m = x.mean(1) - y.mean(1)
    both = x.var(1, ddof=1) - y.var(1, ddof=1).mean() + m**2 - noise  # P d^2
    d = (m @ both) / max(m @ m - noise.sum(), 1e-30)
    err = np.sqrt(np.mean((both - d * m) ** 2) / max(m @ m, 1e-30))
    share = abs(b) / d if d > 0 else np.nan
    return share, share * err / d


def fit_ef_line(f_mhz, shots, pulse_us):
    """Center of the 1-2 line from the IQ (point, shot) after pi, EF pulse against the EF frequency.

    Returns dict(f, f_err, ok, reason). The line of a short pulse of length pulse_us is taken as a
    Gaussian of free width: its center does not depend on the shape as long as it is symmetric."""
    f = np.asarray(f_mhz, float)
    width = 0.8 / pulse_us  # about the half width at half maximum for a raised-cosine pi pulse
    low, high = [f.min(), width / 6], [f.max(), 3 * width]

    def shape(x, f0, w):
        return np.exp(-(((x - f0) / w) ** 2) / 2)

    starts = [(f0, width / 2) for f0 in np.linspace(f.min(), f.max(), 9)[1:-1]]
    p, err, c, signal = _fit_shape(shape, f, shots, starts, low, high)
    reason = ""
    if signal < 6:
        reason = "no line in the sweep"
    elif min(p[0] - f.min(), f.max() - p[0]) < p[1]:
        reason = "the line is at the edge of the sweep"
    elif not err[0] < width / 4:
        reason = "the center is not determined"
    return {"f": float(p[0]), "f_err": float(err[0]), "width": float(p[1]), "a": c[0], "b": c[1],
            "signal": float(signal), "ok": not reason, "reason": reason}  # fmt: skip


def fit_ef_rabi(gain, shots, before):
    """Pi gain from the IQ (point, shot) against the gain of the EF pulse, mean = a + b sin^2(pi g / 2 g_pi).
    before: the same without the EF pulse. `moved`: share of level 1 that the pi pulse carries to 2.

    A tone moves only the charge parity it is resonant with, if the two lines lie further apart than the
    pulse is wide. The line in the middle of the two, or one of them, then looks like a good one."""
    g = np.asarray(gain, float)

    def shape(x, g_pi):
        return np.sin(HALF_PI * x / g_pi) ** 2

    top = g.max()
    starts = [(s * top,) for s in (0.3, 0.45, 0.6, 0.8, 1.1)]
    p, err, c, signal = _fit_shape(shape, g, shots, starts, [0.2 * top], [3 * top])
    moved, moved_err = moved_share(shots, before, c[1])
    moved_err = np.hypot(moved_err, moved / signal)
    most = moved + 2 * moved_err
    reason = warning = ""
    if signal < 6:
        reason = "no oscillation in the sweep"
    elif p[0] > 0.95 * top:
        reason = "the sweep does not reach a pi pulse"
    elif most < MIN_MOVED:
        reason = (f"the best pulse moves only {100 * moved:.0f} % of level 1: the line is split by the charge "
                  "parity (park the bias where the two meet, or give a shorter pulse, ef_cycles) or wider than "
                  "the pulse")  # fmt: skip
    elif most < GOOD_MOVED:
        warning = (f"the pulse moves only {100 * moved:.0f} % of level 1: the line is split by the charge parity "
                   "and f12 may be the one of a single parity, or level 2 decays during the readout")  # fmt: skip
    elif not moved_err < 0.08:
        warning = "the readout is too weak to tell whether the pulse moves all of level 1"
    return {"gain": float(p[0]), "gain_err": float(err[0]), "a": c[0], "b": c[1], "moved": float(moved),
            "moved_err": float(moved_err), "signal": float(signal), "ok": not reason, "reason": reason,
            "warning": warning}  # fmt: skip
