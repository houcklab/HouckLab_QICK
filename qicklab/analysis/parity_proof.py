"""Parity proof for the undriven blobs: pi-pulsed reference, 2e-period check, four-state HMM.

The interleaved record alternates an undriven readout u_k with a readout pi_k that follows a
pi pulse, both in one rep. Hidden states are (qubit q, parity p), index s = 2 q + p:
0 = (g, p0), 1 = (g, p1), 2 = (e, p0), 3 = (e, p1). p0 is the more populated undriven blob.

Three tests (docs/experiments/undriven_single_shot.md#parity-proof):
1. fit_four_state_mixture + parity_pair_correlation: the undriven blob a shot sits in predicts
   which |e> blob the pi pulse lands it in half a rep later. A slow variable that shifts |g>
   and |e> alike does that; thermal |e> does not. Parity is one such variable, a readout gain or
   offset that switches between two levels is another: test 2 tells them apart.
2. fit_parity_period: across a charge sweep the |g> and |e> splittings both follow
   |cos(2 pi (V - V0) / P)|, with nodes at the charge degeneracies, P the 2e period.
3. fit_four_state_hmm: parity rates separated from the qubit's own |g> <-> |e> jumps.
"""

import math

import numpy as np
from scipy import linalg, optimize

G0, G1, E0, E1 = 0, 1, 2, 3
_LOG_2PI = math.log(2 * math.pi)


# ------------------------------------------------------------------------------------------
# static four-blob mixture (both streams, shared means and covariance)
# ------------------------------------------------------------------------------------------


def _as_iq(i_shots, q_shots):
    return np.column_stack(
        [np.asarray(i_shots, dtype=float).ravel(), np.asarray(q_shots, dtype=float).ravel()]
    )


def log_emissions(iq, means, cov):
    """(N, K) log densities of 2D Gaussians with the given means and one shared covariance."""
    iq = np.asarray(iq, dtype=float)
    inv = np.linalg.inv(cov)
    logdet = float(np.linalg.slogdet(cov)[1])
    out = np.empty((iq.shape[0], len(means)))
    for k, mu in enumerate(means):
        d = iq - mu
        out[:, k] = -0.5 * np.einsum("ij,jk,ik->i", d, inv, d) - 0.5 * logdet - _LOG_2PI
    return out


def mahalanobis(a, b, cov):
    """sqrt((a - b)^T cov^-1 (a - b)): a blob separation in units of the readout noise."""
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    if not np.all(np.isfinite(d)):
        return np.nan
    return float(np.sqrt(max(d @ np.linalg.solve(cov, d), 0.0)))


def _split_seed(iq):
    """Two seed means along the principal axis of `iq` (excess variance -> blob distance)."""
    c = np.median(iq, axis=0)
    if iq.shape[0] < 3:
        return c, c.copy()
    w, v = np.linalg.eigh(np.cov(iq, rowvar=False))
    excess = max(w[1] - w[0], 0.01 * max(w[0], 1e-30))
    half = np.sqrt(excess) * v[:, 1]  # distance 2 sqrt(excess) for two equal blobs
    return c - half, c + half


def _seed_means(iq_u, iq_pi):
    """(4, 2) seeds: |g> pair from the |g>-side undriven shots, |e> pair from the |e>-side pi
    shots (the side split at the midpoint of the two stream medians, so thermal |e> in the
    undriven stream does not pull the |g> pair apart along g -> e)."""
    cu, cp = np.median(iq_u, axis=0), np.median(iq_pi, axis=0)
    ge = cp - cu
    if np.hypot(*ge) > 0:
        mid = 0.5 * (cu + cp)
        g_side = iq_u[(iq_u - mid) @ ge < 0]
        e_side = iq_pi[(iq_pi - mid) @ ge > 0]
    else:
        g_side, e_side = iq_u, iq_pi
    g0, g1 = _split_seed(g_side if g_side.shape[0] >= 3 else iq_u)
    e0, e1 = _split_seed(e_side if e_side.shape[0] >= 3 else iq_pi)
    return np.array([g0, g1, e0, e1])


def _subsample(iq, max_points, rng):
    if max_points is None or iq.shape[0] <= max_points:
        return iq
    return iq[np.sort(rng.choice(iq.shape[0], size=int(max_points), replace=False))]


def fit_four_state_mixture(
    iq_u, iq_pi, init_means=None, max_points=200_000, n_iter=300, tol=1e-8, seed=0
):
    """EM for four 2D Gaussians with one shared covariance, seen through two streams.

    Each stream (undriven, pi) has its own weights over the same four means. Returns means
    (4, 2) in the state order G0, G1, E0, E1 (|g> = the pair with more undriven weight, p0 = the
    heavier undriven |g> blob; E0/E1 are NOT yet paired with G0/G1, see parity_pair_correlation),
    cov, w_u, w_pi, loglik, n_iter, converged.
    """
    rng = np.random.default_rng(seed)
    xu = _subsample(np.asarray(iq_u, dtype=float), max_points, rng)
    xp = _subsample(np.asarray(iq_pi, dtype=float), max_points, rng)
    means = np.array(init_means, dtype=float) if init_means is not None else _seed_means(xu, xp)
    x_all = np.vstack([xu, xp])
    cov = np.cov(xu - np.median(xu, axis=0), rowvar=False) * 0.5 + 1e-12 * np.eye(2)
    w_u = np.array([0.45, 0.45, 0.05, 0.05])
    w_pi = np.array([0.05, 0.05, 0.45, 0.45])
    prev = -np.inf
    converged = False
    it = 0
    for it in range(1, n_iter + 1):
        # E step, per stream
        resp, ll = [], 0.0
        for x, w in ((xu, w_u), (xp, w_pi)):
            lp = log_emissions(x, means, cov) + np.log(np.maximum(w, 1e-300))
            m = lp.max(axis=1, keepdims=True)
            norm = m + np.log(np.exp(lp - m).sum(axis=1, keepdims=True))
            resp.append(np.exp(lp - norm))
            ll += float(norm.sum())
        # M step: weights per stream, means and covariance pooled
        w_u = np.maximum(resp[0].mean(axis=0), 1e-9)
        w_u /= w_u.sum()
        w_pi = np.maximum(resp[1].mean(axis=0), 1e-9)
        w_pi /= w_pi.sum()
        r_all = np.vstack(resp)
        nk = r_all.sum(axis=0)
        for k in range(4):
            if nk[k] > 1e-6:
                means[k] = r_all[:, k] @ x_all / nk[k]
        cov = np.zeros((2, 2))
        for k in range(4):
            d = x_all - means[k]
            cov += (d * r_all[:, k : k + 1]).T @ d
        cov = cov / x_all.shape[0] + 1e-12 * np.eye(2)
        if abs(ll - prev) <= tol * abs(ll):
            converged = True
            break
        prev = ll

    # canonical order: |g> = more undriven weight, p0 = the heavier undriven |g> blob
    order = [0, 1, 2, 3]
    if w_u[2] + w_u[3] > w_u[0] + w_u[1]:
        order = [2, 3, 0, 1]
    if w_u[order[1]] > w_u[order[0]]:
        order[0], order[1] = order[1], order[0]
    means, w_u, w_pi = means[order], w_u[order], w_pi[order]
    return {
        "means": means,
        "cov": cov,
        "w_u": w_u,
        "w_pi": w_pi,
        "loglik": ll,
        "n_iter": it,
        "converged": converged,
    }


def classify_states(iq, means, cov, weights):
    """MAP state (0..3) of each shot under the static mixture with the stream's weights."""
    lp = log_emissions(iq, means, cov) + np.log(np.maximum(np.asarray(weights), 1e-300))
    return np.argmax(lp, axis=1)


def _free_evolution_p_e(states_before, states_after):
    """p(g->e) / (p(g->e) + p(e->g)) over undisturbed intervals: the thermal |e> population
    the qubit relaxes towards (any interval length). NaN without both kinds of start state."""
    qb = np.asarray(states_before) >= 2
    qa = np.asarray(states_after) >= 2
    if qb.all() or not qb.any():
        return np.nan
    p_ge = float(np.mean(qa[~qb]))
    p_eg = float(np.mean(~qa[qb]))
    return p_ge / (p_ge + p_eg) if p_ge + p_eg > 0 else np.nan


def parity_pair_correlation(states_u, states_pi):
    """Does the undriven blob predict the |e> blob after the pi pulse? (same-rep pairs)

    Counted over the reps whose pi pulse flipped the qubit (q_u != q_pi): the 2 x 2 table of
    the parity label before vs after. phi is its correlation coefficient (+1: E0 pairs with G0,
    -1: E0 pairs with G1, 0: the blob identity does not survive the change of qubit state).

    Null: the same statistic with the pi record circularly shifted by n_controls lags spread
    over the record (each far beyond a parity dwell). Their mean and spread are phi_control and
    phi_control_std; z = (phi - mean) / spread. A slow label is not n independent samples (its
    scatter is set by the number of dwells), so z is the significance, not a chi^2 p-value on n.
    """
    su = np.asarray(states_u, dtype=int).ravel()
    sp = np.asarray(states_pi, dtype=int).ravel()
    n = min(su.size, sp.size)
    su, sp = su[:n], sp[:n]
    n_controls = 24

    def table(a, b):
        flip = (a // 2) != (b // 2)
        t = np.zeros((2, 2), dtype=np.int64)
        np.add.at(t, (a[flip] % 2, b[flip] % 2), 1)
        return t

    def phi_of(t):
        r0, r1 = t.sum(axis=1)
        c0, c1 = t.sum(axis=0)
        den = math.sqrt(float(r0) * r1 * c0 * c1)
        return float((t[0, 0] * t[1, 1] - t[0, 1] * t[1, 0]) / den) if den > 0 else np.nan

    t = table(su, sp)
    phi = phi_of(t)
    n_pairs = int(t.sum())
    controls = np.array([np.nan])
    if n >= 4 * n_controls:
        lags = np.linspace(0.1 * n, 0.9 * n, n_controls).astype(int)
        controls = np.array([phi_of(table(su, np.roll(sp, int(k)))) for k in lags])
    finite = controls[np.isfinite(controls)]
    mean = float(finite.mean()) if finite.size else np.nan
    # floor: the scatter of independent pairs, so a short quiet record cannot fake a huge z
    spread = (
        float(max(finite.std(ddof=1), 1 / math.sqrt(max(n_pairs, 1))))
        if finite.size > 1
        else np.nan
    )
    z = (phi - mean) / spread if np.isfinite(phi) and np.isfinite(spread) else np.nan
    return {
        "table": t,
        "n_pairs": n_pairs,
        "phi": phi,
        "phi_control": mean,
        "phi_control_std": spread,
        "z": float(abs(z)) if np.isfinite(z) else np.nan,
        "swapped": bool(np.isfinite(phi) and phi < 0),
    }


# ------------------------------------------------------------------------------------------
# 2e periodicity across the charge sweep
# ------------------------------------------------------------------------------------------


def parity_split_model(v, period, v0, amp, floor):
    """sqrt((amp cos(2 pi (v - v0) / period))^2 + floor^2): splitting with a noise floor."""
    c = np.cos(2 * np.pi * (np.asarray(v, dtype=float) - v0) / period)
    return np.sqrt((amp * c) ** 2 + floor**2)


def _nonneg_lsq(a, y):
    """min ||a x - y|| with x >= 0 for two columns (enumerates the active sets)."""
    best, best_rss = np.zeros(2), float(y @ y)
    x, *_ = np.linalg.lstsq(a, y, rcond=None)
    candidates = [x] if np.all(x >= 0) else []
    for j in range(2):
        col = a[:, j]
        cc = col @ col
        if cc > 0:
            xj = max((col @ y) / cc, 0.0)
            c = np.zeros(2)
            c[j] = xj
            candidates.append(c)
    for c in candidates:
        rss = float(np.sum((a @ c - y) ** 2))
        if rss < best_rss:
            best, best_rss = c, rss
    return best


def _aperiodic_bic(v, ys, masks, bic):
    """Lowest BIC of the two aperiodic models of the splittings: a line per curve, or one step at a
    bias shared by all curves (a charge or readout jump during the sweep)."""

    def rss_two_columns(second):
        total = 0.0
        for k, m in masks.items():
            a = np.column_stack([np.ones(m.sum()), second[m]])
            coef = np.linalg.lstsq(a, ys[k][m], rcond=None)[0]
            total += float(np.sum((ys[k][m] - a @ coef) ** 2))
        return total

    vs = np.unique(v)
    n = len(masks)
    line = bic(rss_two_columns(v), 2 * n)
    steps = [rss_two_columns((v > x).astype(float)) for x in 0.5 * (vs[1:] + vs[:-1])]
    return min(line, bic(min(steps), 2 * n + 1))


def fit_parity_period(v, curves, period_hint=None, n_periods=400, n_phases=32):
    """Fit the blob splittings vs charge bias to parity_split_model with a shared period.

    v: bias points [V]. curves: {name: splitting [sigma] per point} (NaN points are skipped);
    every curve shares period and v0 and has its own amp and floor. period_hint: the 2e period
    [V] from charge dispersion; the fitted period is checked against it.
    The splitting itself repeats every period / 2 (it is |cos|); the period reported is the
    2e period that this implies. periodic: the model beats a flat line per curve by
    delta_bic > 10, beats a sloped line and a single step by delta_bic_aperiodic > 10, some amp
    is > 3 sigma from zero, and the sweep covers the fitted period.
    """
    v = np.asarray(v, dtype=float).ravel()
    names = list(curves)
    ys = {k: np.asarray(curves[k], dtype=float).ravel() for k in names}
    masks = {k: np.isfinite(ys[k]) for k in names}
    out = {
        "ok": False,
        "periodic": False,
        "period_v": np.nan,
        "period_err_v": np.nan,
        "v0": np.nan,
        "v0_err": np.nan,
        "amp": {k: np.nan for k in names},
        "amp_err": {k: np.nan for k in names},
        "floor": {k: np.nan for k in names},
        "delta_bic": np.nan,
        "delta_bic_aperiodic": np.nan,
        "period_hint_v": np.nan if period_hint is None else float(period_hint),
        "period_ratio": np.nan,
        "period_consistent": False,
        "nodes_v": np.zeros(0),
        "warnings": [],
    }
    n_tot = int(sum(m.sum() for m in masks.values()))
    k_per = 2 + 2 * len(names)
    if v.size < 2 or n_tot < k_per + 2:
        out["warnings"].append(
            f"{n_tot} usable splitting points: the period fit needs at least {k_per + 2}"
        )
        return out
    vs = np.sort(np.unique(v))
    step = float(np.median(np.diff(vs))) if vs.size > 1 else np.nan
    span = float(vs[-1] - vs[0])
    if period_hint is not None:
        hint = float(period_hint)
        if hint <= 0:
            raise ValueError("period_hint (charge_period_v) must be positive")
        grid = np.geomspace(0.25 * hint, 4.0 * hint, n_periods)
        if step > hint / 8:
            out["warnings"].append(
                f"bias step {step * 1e3:.3g} mV > 1/8 of the 2e period ({hint * 1e3:.3g} mV): "
                "the splitting nodes are undersampled"
            )
        if span + step < hint:  # a half-open grid of one period ends one step before it
            out["warnings"].append(
                f"the sweep spans {span * 1e3:.3g} mV, less than one 2e period "
                f"({hint * 1e3:.3g} mV)"
            )
    else:
        # |cos| repeats every period/2: needs >= 2 steps per half period, <= 2 spans
        grid = np.geomspace(max(4 * step, 1e-12), max(4 * span, 8 * step), n_periods)

    # grid scan: for fixed (period, v0) the model is linear in (amp^2, floor^2) on y^2
    best = (np.inf, None)
    for period in grid:
        for v0 in np.linspace(0.0, period / 2, n_phases, endpoint=False):
            c2 = np.cos(2 * np.pi * (v - v0) / period) ** 2
            rss = 0.0
            params = []
            for k in names:
                m = masks[k]
                a = np.column_stack([c2[m], np.ones(m.sum())])
                coef = _nonneg_lsq(a, ys[k][m] ** 2)
                pred = np.sqrt(a @ coef)
                rss += float(np.sum((ys[k][m] - pred) ** 2))
                params += [math.sqrt(coef[0]), math.sqrt(coef[1])]
            if rss < best[0]:
                best = (rss, [period, v0] + params)

    def resid(p):
        r = []
        for j, k in enumerate(names):
            m = masks[k]
            r.append(ys[k][m] - parity_split_model(v[m], p[0], p[1], p[2 + 2 * j], p[3 + 2 * j]))
        return np.concatenate(r)

    p0 = np.array(best[1], dtype=float)
    lo = np.full(p0.size, -np.inf)
    hi = np.full(p0.size, np.inf)
    lo[0], hi[0] = grid[0] * 0.9, grid[-1] * 1.1
    lo[2:], hi[2:] = 0.0, np.inf
    p0[2:] = np.maximum(p0[2:], 1e-9)
    try:
        fit = optimize.least_squares(resid, p0, bounds=(lo, hi))
        p = fit.x
        rss = float(np.sum(fit.fun**2))
        dof = max(n_tot - p.size, 1)
        try:
            pcov = np.linalg.inv(fit.jac.T @ fit.jac) * rss / dof
            perr = np.sqrt(np.clip(np.diag(pcov), 0, np.inf))
        except np.linalg.LinAlgError:
            perr = np.full(p.size, np.nan)
    except Exception as err:  # keep the grid optimum
        out["warnings"].append(f"least_squares refinement failed ({err!r}); grid optimum")
        p, rss, perr = p0, best[0], np.full(p0.size, np.nan)

    rss_flat = 0.0
    for k in names:
        y = ys[k][masks[k]]
        rss_flat += float(np.sum((y - y.mean()) ** 2))
    tiny = 1e-300

    def bic(r, k):
        return n_tot * math.log(max(r, tiny) / n_tot) + k * math.log(n_tot)

    delta_bic = bic(rss_flat, len(names)) - bic(rss, k_per)
    delta_bic_aperiodic = _aperiodic_bic(v, ys, masks, bic) - bic(rss, k_per)
    period, v0 = float(p[0]), float(p[1]) % (float(p[0]) / 2)
    out.update(
        ok=True,
        period_v=period,
        period_err_v=float(perr[0]),
        v0=v0,
        v0_err=float(perr[1]),
        amp={k: float(p[2 + 2 * j]) for j, k in enumerate(names)},
        amp_err={k: float(perr[2 + 2 * j]) for j, k in enumerate(names)},
        floor={k: float(p[3 + 2 * j]) for j, k in enumerate(names)},
        delta_bic=float(delta_bic),
        delta_bic_aperiodic=float(delta_bic_aperiodic),
    )
    amp_sig = [
        out["amp"][k] / out["amp_err"][k]
        for k in names
        if np.isfinite(out["amp_err"][k]) and out["amp_err"][k] > 0
    ]
    covered = period <= 1.05 * (span + step)  # np.arange grids stop one step short
    out["periodic"] = bool(
        min(delta_bic, delta_bic_aperiodic) > 10 and amp_sig and max(amp_sig) > 3 and covered
    )
    if not covered:
        out["warnings"].append(
            f"the fitted 2e period, {period * 1e3:.3g} mV, is longer than the sweep "
            f"({span * 1e3:.3g} mV): the sweep does not cover one period"
        )
    # nodes of |cos|: v0 + period/4 + n period/2
    first = v0 + period / 4
    n_lo = math.ceil((vs[0] - first) / (period / 2))
    n_hi = math.floor((vs[-1] - first) / (period / 2))
    out["nodes_v"] = first + np.arange(n_lo, n_hi + 1) * period / 2
    if period_hint is not None:
        hint = float(period_hint)
        out["period_ratio"] = period / hint
        tol = (
            max(3 * out["period_err_v"], 0.05 * hint)
            if np.isfinite(out["period_err_v"])
            else (0.05 * hint)
        )
        out["period_consistent"] = bool(abs(period - hint) <= tol)
    return out


# ------------------------------------------------------------------------------------------
# four-state HMM over the interleaved record
# ------------------------------------------------------------------------------------------


def four_state_generator(gamma01, gamma10, gamma_up, gamma_down):
    """4 x 4 rate matrix [1/s] of independent parity (p) and qubit (q) jumps; s = 2 q + p."""
    qp = np.array([[-gamma01, gamma01], [gamma10, -gamma10]], dtype=float)
    qq = np.array([[-gamma_up, gamma_up], [gamma_down, -gamma_down]], dtype=float)
    return np.kron(qq, np.eye(2)) + np.kron(np.eye(2), qp)


def pi_flip_matrix(eta0, eta1):
    """4 x 4 map of the pi pulse: flips q with probability eta_p, never changes p."""
    f = np.zeros((4, 4))
    for p, eta in ((0, eta0), (1, eta1)):
        g, e = p, 2 + p
        f[g, g] = f[e, e] = 1 - eta
        f[g, e] = f[e, g] = eta
    return f


def _stationary(gamma01, gamma10, gamma_up, gamma_down):
    sp = gamma01 + gamma10
    sq = gamma_up + gamma_down
    pp = np.array([gamma10, gamma01]) / sp if sp > 0 else np.array([0.5, 0.5])
    pq = np.array([gamma_down, gamma_up]) / sq if sq > 0 else np.array([1.0, 0.0])
    return np.kron(pq, pp)


def _interleaved_emissions(iq_u, iq_pi, means, cov):
    """(2N, 4) emission likelihoods scaled per row, and the summed log scale."""
    le = np.empty((2 * iq_u.shape[0], 4))
    le[0::2] = log_emissions(iq_u, means, cov)
    le[1::2] = log_emissions(iq_pi, means, cov)
    m = le.max(axis=1, keepdims=True)
    return np.exp(le - m), float(m.sum())


def _forward_loglik4(em, m_u2pi, m_pi2u, p_init):
    """log-likelihood of the scaled emissions `em` (2N, 4) alternating u, pi, u, pi, ...

    Plain-float loop (faster than per-step numpy for 4 states)."""
    a = [float(p_init[j]) * em[0, j] for j in range(4)]
    s = a[0] + a[1] + a[2] + a[3]
    if not s > 0:
        return -np.inf
    a = [x / s for x in a]
    logs = [s]
    rows = em.tolist()
    m1 = m_u2pi.tolist()
    m2 = m_pi2u.tolist()
    for i in range(1, len(rows)):
        m = m1 if i % 2 else m2
        e = rows[i]
        a0, a1, a2, a3 = a
        b0 = (a0 * m[0][0] + a1 * m[1][0] + a2 * m[2][0] + a3 * m[3][0]) * e[0]
        b1 = (a0 * m[0][1] + a1 * m[1][1] + a2 * m[2][1] + a3 * m[3][1]) * e[1]
        b2 = (a0 * m[0][2] + a1 * m[1][2] + a2 * m[2][2] + a3 * m[3][2]) * e[2]
        b3 = (a0 * m[0][3] + a1 * m[1][3] + a2 * m[2][3] + a3 * m[3][3]) * e[3]
        s = b0 + b1 + b2 + b3
        if not s > 0:
            return -np.inf
        a = [b0 / s, b1 / s, b2 / s, b3 / s]
        logs.append(s)
    return float(np.log(np.asarray(logs)).sum())


def _unpack(x):
    r = np.exp(x[:4])
    eta = 1.0 / (1.0 + np.exp(-x[4:6]))
    return r, eta


def _hmm4_nll(x, em, log_scale, t_u2pi_s, t_pi2u_s):
    (g01, g10, gu, gd), (eta0, eta1) = _unpack(x)
    q = four_state_generator(g01, g10, gu, gd)
    m1 = np.clip(linalg.expm(q * t_u2pi_s), 0.0, None) @ pi_flip_matrix(eta0, eta1)
    m2 = np.clip(linalg.expm(q * t_pi2u_s), 0.0, None)
    ll = _forward_loglik4(em, m1, m2, _stationary(g01, g10, gu, gd))
    return -(ll + log_scale) if np.isfinite(ll) else 1e300


def fit_four_state_hmm(
    iq_u,
    iq_pi,
    rep_period_us,
    pi_offset_us,
    means,
    cov,
    max_pairs=20_000,
    x0_rates_hz=None,
    eta0=0.9,
):
    """Four-state HMM on the interleaved record; emissions fixed to the four-blob fit.

    iq_u, iq_pi: (N, 2) same-rep undriven / pi shots; rep_period_us: rep period; pi_offset_us:
    undriven readout -> pi readout. means (4, 2) in the order G0, G1, E0, E1 with E_p paired to
    G_p, cov the shared covariance. Fitted (on the first max_pairs reps): parity rates
    gamma01 (p0 -> p1), gamma10, qubit rates gamma_up (g -> e), gamma_down, and the pi-pulse
    flip probability per parity eta0, eta1. Errors from the numerical Hessian of the NLL.
    """
    iq_u = np.asarray(iq_u, dtype=float)
    iq_pi = np.asarray(iq_pi, dtype=float)
    n = min(iq_u.shape[0], iq_pi.shape[0])
    if max_pairs:
        n = min(n, int(max_pairs))
    if n < 50:
        raise ValueError(f"four-state HMM needs at least 50 pairs, got {n}")
    if not 0 < pi_offset_us < rep_period_us:
        raise ValueError(
            f"pi_offset_us={pi_offset_us} must lie inside the rep period {rep_period_us} us"
        )
    em, log_scale = _interleaved_emissions(iq_u[:n], iq_pi[:n], means, cov)
    t1 = pi_offset_us * 1e-6
    t2 = (rep_period_us - pi_offset_us) * 1e-6
    rep_s = rep_period_us * 1e-6
    if x0_rates_hz is None:
        x0_rates_hz = (0.02 / rep_s, 0.02 / rep_s, 0.02 / rep_s, 0.2 / rep_s)
    eta0 = min(max(eta0, 1e-3), 1 - 1e-3)
    x0 = np.r_[np.log(x0_rates_hz), [math.log(eta0 / (1 - eta0))] * 2]
    # rates between 1/(1e4 record lengths) and 20 per pi-offset; eta logit within +-9
    lo_rate = math.log(1e-4 / (2 * n * rep_s))
    hi_rate = math.log(20.0 / min(t1, t2))
    bounds = [(lo_rate, hi_rate)] * 4 + [(-9.0, 9.0)] * 2
    x0 = np.clip(x0, [b[0] for b in bounds], [b[1] for b in bounds])
    args = (em, log_scale, t1, t2)
    res = optimize.minimize(_hmm4_nll, x0, args=args, method="L-BFGS-B", bounds=bounds)
    if not res.success or not np.isfinite(res.fun):
        res2 = optimize.minimize(
            _hmm4_nll, res.x, args=args, method="Powell", bounds=bounds, options={"xtol": 1e-4}
        )
        if res2.fun < res.fun:
            res = res2
    x = res.x
    err_x = _hessian_errors(lambda z: _hmm4_nll(z, *args), x)
    (g01, g10, gu, gd), (e0, e1) = _unpack(x)
    rates = np.array([g01, g10, gu, gd])
    rate_err = rates * err_x[:4]
    at_bound = [
        name
        for name, xi, (b_lo, b_hi) in zip(
            ("gamma01", "gamma10", "gamma_up", "gamma_down", "eta0", "eta1"), x, bounds
        )
        if xi <= b_lo + 1e-6 or xi >= b_hi - 1e-6
    ]
    s_eta = [e0 * (1 - e0) * err_x[4], e1 * (1 - e1) * err_x[5]]
    return {
        "gamma01_hz": float(g01),
        "gamma10_hz": float(g10),
        "gamma_parity_mean_hz": float(0.5 * (g01 + g10)),
        "gamma_up_hz": float(gu),
        "gamma_down_hz": float(gd),
        "gamma01_err_hz": float(rate_err[0]),
        "gamma10_err_hz": float(rate_err[1]),
        "gamma_up_err_hz": float(rate_err[2]),
        "gamma_down_err_hz": float(rate_err[3]),
        "t1_us": float(1e6 / (gu + gd)),
        "p_e_thermal": float(gu / (gu + gd)),
        "parity_p1": float(g01 / (g01 + g10)),
        "eta": np.array([e0, e1]),
        "eta_err": np.array(s_eta, dtype=float),
        "loglik": float(-res.fun),
        "n_pairs": int(n),
        "success": bool(res.success) and not at_bound,
        "at_bound": at_bound,
    }


def _hessian_errors(f, x, h=1e-3):
    """sqrt(diag(H^-1)) of f at x by central differences; NaN where H is not invertible."""
    k = x.size
    f0 = f(x)
    hmat = np.empty((k, k))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k)
            ej = np.zeros(k)
            ei[i] = h
            ej[j] = h
            if i == j:
                v = (f(x + ei) - 2 * f0 + f(x - ei)) / h**2
            else:
                v = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h**2)
            hmat[i, j] = hmat[j, i] = v
    try:
        cov = np.linalg.inv(hmat)
        d = np.diag(cov)
        return np.where(d > 0, np.sqrt(np.abs(d)), np.nan)
    except np.linalg.LinAlgError:
        return np.full(k, np.nan)


def simulate_interleaved_record(
    n_pairs,
    rep_period_us,
    pi_offset_us,
    gamma01,
    gamma10,
    gamma_up,
    gamma_down,
    eta=(1.0, 1.0),
    means=None,
    cov=None,
    seed=0,
):
    """(iq_u, iq_pi, states_u, states_pi) of the interleaved record under the four-state model.

    states_pi is the state after the pi pulse (the one the pi readout sees).
    """
    rng = np.random.default_rng(seed)
    q = four_state_generator(gamma01, gamma10, gamma_up, gamma_down)
    m1 = np.clip(linalg.expm(q * pi_offset_us * 1e-6), 0, None) @ pi_flip_matrix(*eta)
    m2 = np.clip(linalg.expm(q * (rep_period_us - pi_offset_us) * 1e-6), 0, None)
    c1, c2 = np.cumsum(m1, axis=1), np.cumsum(m2, axis=1)
    p0 = _stationary(gamma01, gamma10, gamma_up, gamma_down)
    su = np.empty(n_pairs, dtype=int)
    sp = np.empty(n_pairs, dtype=int)
    u = rng.random(2 * n_pairs)
    s = int(np.searchsorted(np.cumsum(p0), rng.random()))
    for k in range(n_pairs):
        su[k] = s
        s = min(int(np.searchsorted(c1[s], u[2 * k])), 3)
        sp[k] = s
        s = min(int(np.searchsorted(c2[s], u[2 * k + 1])), 3)
    if means is None:
        means = np.array([[0.0, 0.0], [1.0, 0.0], [4.0, 3.0], [6.0, 3.0]])
    if cov is None:
        cov = 0.3**2 * np.eye(2)
    means = np.asarray(means, dtype=float)
    chol = np.linalg.cholesky(cov)
    iq_u = means[su] + rng.standard_normal((n_pairs, 2)) @ chol.T
    iq_pi = means[sp] + rng.standard_normal((n_pairs, 2)) @ chol.T
    return iq_u, iq_pi, su, sp


# ------------------------------------------------------------------------------------------
# per-acquisition driver
# ------------------------------------------------------------------------------------------

# scalars of analyze_parity_reference kept per bias in a charge sweep (sweep_pr_<name><r>)
PR_SWEEP_SCALARS = (
    "sep_g_sigma",
    "sep_e_sigma",
    "sep_ge_sigma",
    "pair_phi",
    "hmm_gamma_parity_mean_hz",
    "hmm_t1_us",
    "hmm_p_e_thermal",
)


def analyze_parity_reference(
    i_u,
    q_u,
    i_pi,
    q_pi,
    rep_period_us,
    pi_offset_us,
    undriven_cloud=None,
    min_separation_sigma=2.0,
    hmm_max_pairs=20_000,
    max_points=200_000,
):
    """Four-blob fit, pair correlation and (when the blobs allow it) the four-state HMM.

    undriven_cloud: the analyze_undriven_cloud result of the undriven stream; with two blobs its
    minority blob is checked against the pi |e> blobs (thermal |e> sits on one). Returns a flat
    dict (arrays and scalars) plus "warnings" (list of str).
    """
    iq_u, iq_pi = _as_iq(i_u, q_u), _as_iq(i_pi, q_pi)
    n = min(iq_u.shape[0], iq_pi.shape[0])
    iq_u, iq_pi = iq_u[:n], iq_pi[:n]
    warnings = []
    mix = fit_four_state_mixture(iq_u, iq_pi, max_points=max_points)
    means, cov, w_u, w_pi = mix["means"], mix["cov"], mix["w_u"], mix["w_pi"]
    su = classify_states(iq_u, means, cov, w_u)
    sp = classify_states(iq_pi, means, cov, w_pi)

    def relabel(order):
        """New state j = old state order[j], in the means, weights and both label streams."""
        nonlocal means, w_u, w_pi, su, sp
        order = np.asarray(order)
        inv = np.argsort(order)
        means, w_u, w_pi = means[order], w_u[order], w_pi[order]
        su, sp = inv[su], inv[sp]

    # Which pair is |g>: the free evolution pi read -> next undriven read relaxes towards the
    # thermal P_e = p(g->e) / (p(g->e) + p(e->g)) < 1/2. The undriven weights alone cannot
    # tell when relax_delay < T1: pi-excited shots then survive into the next undriven read.
    p_e_free = _free_evolution_p_e(sp[:-1], su[1:])
    if np.isfinite(p_e_free) and p_e_free > 0.5:
        relabel([2, 3, 0, 1])
        p_e_free = 1.0 - p_e_free
    if w_u[G1] > w_u[G0]:  # p0 = the heavier undriven |g> blob
        relabel([1, 0, 2, 3])
    pair = parity_pair_correlation(su, sp)
    if pair["swapped"]:  # pair E0 with G0, in both streams (the undriven one has |e> shots too)
        relabel([0, 1, 3, 2])
        pair = parity_pair_correlation(su, sp)

    sep_g = mahalanobis(means[G1], means[G0], cov)
    sep_e = mahalanobis(means[E1], means[E0], cov)
    sep_ge = mahalanobis(0.5 * (means[E0] + means[E1]), 0.5 * (means[G0] + means[G1]), cov)
    p_e_pi = float(w_pi[E0] + w_pi[E1])
    # what the pi pulse does: P(|e> after pi | |g> before) - P(|e> before). ~eta when it works
    # (whatever the relax_delay), ~0 when the "pi" read is just another undriven read.
    from_g = su < 2
    pi_contrast = float(np.mean(sp[from_g] >= 2) - np.mean(su >= 2)) if from_g.any() else np.nan

    minority_to_e = minority_to_g = np.nan
    if undriven_cloud is not None and int(undriven_cloud.get("n_blobs", 0)) == 2:
        centers = np.asarray(undriven_cloud["blob_centers_iq"], dtype=float)
        weights = np.asarray(undriven_cloud["blob_weights"], dtype=float)
        mino = centers[int(np.argmin(weights))]
        minority_to_e = min(mahalanobis(mino, means[k], cov) for k in (E0, E1))
        minority_to_g = min(mahalanobis(mino, means[k], cov) for k in (G0, G1))
        if minority_to_e < minority_to_g:
            warnings.append(
                f"the undriven minority blob sits on a pi |e> blob ({minority_to_e:.2f} sigma "
                f"from it, {minority_to_g:.2f} from |g>): thermal |e>, not parity"
            )

    ok_pi = bool(sep_ge >= min_separation_sigma and pi_contrast >= 0.3)
    if not ok_pi:
        warnings.append(
            f"the pi reference did not reach |e> (|g>-|e> separation {sep_ge:.2f} sigma, "
            f"pi contrast {pi_contrast:.2f} < 0.3): check pi_reference_freq / qubit_gain"
        )
    pair_ok = bool(ok_pi and np.isfinite(pair["phi"]) and pair["phi"] >= 0.3 and pair["z"] >= 5)

    out = {
        "means": means,
        "cov": cov,
        "weights_undriven": w_u,
        "weights_pi": w_pi,
        "mixture_converged": int(mix["converged"]),
        "sep_g_sigma": sep_g,
        "sep_e_sigma": sep_e,
        "sep_ge_sigma": sep_ge,
        "p_e_after_pi": p_e_pi,
        "pi_contrast": pi_contrast,
        "p_e_free_evolution": p_e_free,
        "minority_to_e_sigma": minority_to_e,
        "minority_to_g_sigma": minority_to_g,
        "pair_table": pair["table"],
        "pair_n": pair["n_pairs"],
        "pair_phi": pair["phi"],
        "pair_z": pair["z"],
        "pair_phi_control": pair["phi_control"],
        "pair_phi_control_std": pair["phi_control_std"],
        "pair_ok": int(pair_ok),
        "states_undriven": su,
        "states_pi": sp,
    }
    hmm_keys = (
        "gamma01_hz",
        "gamma10_hz",
        "gamma_parity_mean_hz",
        "gamma_up_hz",
        "gamma_down_hz",
        "gamma01_err_hz",
        "gamma10_err_hz",
        "gamma_up_err_hz",
        "gamma_down_err_hz",
        "t1_us",
        "p_e_thermal",
        "parity_p1",
        "loglik",
    )
    for key in hmm_keys:
        out["hmm_" + key] = np.nan
    out["hmm_eta"] = np.array([np.nan, np.nan])
    out["hmm_eta_err"] = np.array([np.nan, np.nan])
    out["hmm_n_pairs"] = 0
    out["hmm_ok"] = 0

    parity_visible = max(sep_g, sep_e) >= min_separation_sigma
    if not hmm_max_pairs:
        pass
    elif not ok_pi:
        warnings.append("four-state HMM skipped: no |e> reference")
    elif not parity_visible:
        warnings.append(
            f"four-state HMM skipped: neither parity splitting reaches {min_separation_sigma} "
            f"sigma (|g> {sep_g:.2f}, |e> {sep_e:.2f})"
        )
    else:
        try:
            h = fit_four_state_hmm(
                iq_u,
                iq_pi,
                rep_period_us,
                pi_offset_us,
                means,
                cov,
                max_pairs=hmm_max_pairs,
                eta0=min(max(p_e_pi, 0.05), 0.95),
            )
            for key in hmm_keys:
                out["hmm_" + key] = h[key]
            out["hmm_eta"] = h["eta"]
            out["hmm_eta_err"] = h["eta_err"]
            out["hmm_n_pairs"] = h["n_pairs"]
            out["hmm_ok"] = int(h["success"])
            if h["at_bound"]:
                warnings.append(f"four-state HMM: {', '.join(h['at_bound'])} at a bound")
        except Exception as err:
            warnings.append(f"four-state HMM failed: {err!r}")
    out["warnings"] = warnings
    return out
