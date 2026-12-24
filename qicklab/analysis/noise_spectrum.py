"""Dephasing noise spectrum of a qubit from CPMG, XY4 and XY8 trains, with T1 in the same record.
docs/experiments/noise_spectrum.md

Conventions. S(f) is the single-sided spectral density of the qubit's angular frequency in
(rad/s)^2/Hz = 1/s, so white noise dephases at the rate S/4. Times in us, frequencies in MHz, rates
in 1/us inside the fits; the results are in 1/s and MHz.

A train of pi pulses `spacing` apart (center to center) turns the noise operator into a periodic
function y(t); its decay rate is (1/2) sum_h S(f_h) |c_h|^2 over the harmonics of y, mostly
S(1/(2 spacing)). y(t) is computed for Gaussian pulses of finite width. Its part along the state
does not dephase; while the state passes a pole in an X-type pulse it decays faster by T1.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf

# axis of each pi pulse: "a" along the state after the first pi/2 pulse, "b" across it
CYCLES = {"cpmg": "aaaaaaaa", "xy4": "babababa", "xy8": "babaabab"}
MIN_SNR = 5.0  # of the readout contrast
SEEN_SIGMA = 3.0
# chi^2 by which a falling spectrum must beat a flat one: 3 sigma for 1 and 2 more parameters
FALLING_CHI2 = {"1/f": 9.0, "lorentzian": 11.8}
DECIDED_AIC = 6.0  # between 1/f and Lorentzian
MISFIT = 2.0  # chi^2 per degree of freedom above which no spectrum is quoted
T1_BLOCKS = 10  # consecutive parts of the record in which T1 is fitted on its own
T1_MOVED = 3.0  # their chi^2 per degree of freedom, by chance 1 in 700
AMP_SPREAD = 0.02  # by which the amplitudes of two spin-lock decays may differ
ECHO_AMP_SPREAD = 0.05  # and that of the echo, which has a pi pulse
POWERS = (0.5, 0.75, 1.0, 1.5)  # exponents tried for noise that falls without a corner
PENALTY = np.exp(-1) / len(POWERS)  # weight of each against a fit without, at equal chi^2
DRAWS = 2000
STEP_LINE_PER_S = 180.0  # photon step that decides between less photons and another coupler


@dataclass
class Calibrated:
    """IQ -> population scale of one or several programs: 0 is the |0> level, 1 the |1> level."""

    zero: np.ndarray
    step: np.ndarray
    snr: float

    def scale(self, shots):
        """Every shot projected on the 0-1 axis (program axis first)."""
        shape = self.zero.shape + (1,) * (np.ndim(shots) - self.zero.ndim)
        zero, step = self.zero.reshape(shape), self.step.reshape(shape)
        return ((np.asarray(shots) - zero) * np.conj(step)).real / np.abs(step) ** 2


def mean_and_error(shots):
    return np.mean(shots, axis=-1), np.std(shots, axis=-1) / np.sqrt(np.shape(shots)[-1])


def calibrated_signal(shots_g, shots_e):
    """`Calibrated` from the complex shots (last axis) after no pulse and after a pi pulse."""
    zero = np.mean(shots_g, axis=-1)
    cal = Calibrated(zero, np.mean(shots_e, axis=-1) - zero, 0.0)
    errors = [mean_and_error(cal.scale(s))[1] for s in (shots_g, shots_e)]
    cal.snr = float(np.min(1 / np.hypot(*errors)))
    return cal


def fit_relaxation(t, y, err, floor=None):
    """Weighted fit of floor + amp exp(-rate t); without `floor` (value, error) it is zero.

    Returns {ok, rate, rate_err, amp, amp_err, chi2, dof}; rate in 1/(units of t), may be <= 0."""
    t, y, err = (np.asarray(v, float).ravel() for v in (t, y, err))
    span = np.ptp(t)
    extra = floor is not None

    def residual(p):
        r = (p[0] * np.exp(-np.clip(p[1] * t / span, -50, 500)) + (p[2] if extra else 0) - y) / err
        return np.append(r, (p[2] - floor[0]) / floor[1]) if extra else r

    best = None
    for rate in (0.3, 1.0, 3.0):
        sol = least_squares(residual, [np.max(y), rate] + [0.0] * extra, x_scale="jac")
        if best is None or sol.cost < best.cost:
            best = sol
    try:
        e = np.sqrt(np.diag(np.linalg.inv(best.jac.T @ best.jac)))
    except np.linalg.LinAlgError:
        e = np.full(best.x.size, np.inf)
    ok = bool(np.all(np.isfinite(e)) and best.x[0] > SEEN_SIGMA * e[0])
    return {
        **{"ok": ok, "rate": best.x[1] / span, "rate_err": e[1] / span},
        **{"amp": best.x[0], "amp_err": e[0], "chi2": 2 * best.cost, "dof": t.size - 2},
    }


def toggling_function(cycle, spacing, std, length, points=48):
    """(times, weights, y) of the noise operator over one cycle, y with rows a, b, z.

    y(t) is sigma_z seen from the frame that moves with the pulses: free gaps and Gaussian pi pulses
    (standard deviation `std`, cut to `length`) centered in every interval of `spacing`."""
    gap = (spacing - length) / 2
    x = (np.arange(points) + 0.5) / points
    local = np.concatenate([gap * x, gap + length * x, gap + length + gap * x])
    weight = np.repeat([gap / points, length / points, gap / points], points)
    edge = length / 2 / std / np.sqrt(2)
    angle = np.pi / 2 * (1 + erf(np.clip((local - spacing / 2) / std / np.sqrt(2), -edge, edge)) / erf(edge))  # fmt: skip
    frame, ys = np.eye(3), []  # rotation of all pulses so far; axes a, b, z
    for axis in cycle:
        c, s = np.cos(angle), np.sin(angle)
        if axis == "a":  # last row of the rotation about a, then about b
            row = np.stack([np.zeros_like(c), s, c])
            full = np.diag([1.0, -1.0, -1.0])
        else:
            row = np.stack([-s, np.zeros_like(c), c])
            full = np.diag([-1.0, 1.0, -1.0])
        ys.append(frame.T @ row)
        frame = full @ frame
    t = np.concatenate([local + k * spacing for k in range(len(cycle))])
    return t, np.tile(weight, len(cycle)), np.concatenate(ys, axis=1)


class TrainFilter:
    """What one train (sequence type and spacing) sees: harmonics, white-noise and T1 weights."""

    def __init__(self, kind, spacing, std, length, harmonics=200):
        cycle = CYCLES[kind]
        t, w, y = toggling_function(cycle, spacing, std, length)
        total = len(cycle) * spacing
        h = np.arange(1, harmonics + 1)
        wave = np.exp(-2j * np.pi * np.outer(h, t) / total)
        power = np.sum(np.abs(wave @ (w * y[1:]).T / total) ** 2, axis=1)
        keep = power > 1e-6
        self.freqs, self.power = h[keep] / total, power[keep]
        self.along = float(np.sum(w * y[0] ** 2) / total)  # share of the time through the poles
        self.white = 1 - self.along  # relative to instantaneous pulses

    def rate(self, density):
        """Decay rate from S(f) = density(f)."""
        return 0.5 * np.sum(density(self.freqs) * self.power)


class EchoFilter:
    """The same for one Hahn echo of total time `time`; `rate` is its exponent over `time`."""

    def __init__(self, time, std, length):
        t, w, y = toggling_function("a", time, std, length, points=200)
        x = (np.arange(3000) + 0.5) * 0.02  # f * time
        wave = np.exp(-2j * np.pi * np.outer(x, t) / time)
        self.freqs = x / time
        self.power = np.sum(np.abs(wave @ (w * y[1:]).T) ** 2, axis=1) * 0.02 / time**2
        self.along, self.white = 0.0, 1.0

    rate = TrainFilter.rate


_echo_filter = lru_cache(maxsize=32)(EchoFilter)  # 0.1 s each, the same in every record of a loop


def _covariance(sol):
    """(J^T J)^-1; a parameter the data do not touch gets an infinite variance."""
    j = sol.jac
    size = np.sqrt(np.sum(j**2, axis=0))
    used = size > 0
    cov = np.full((j.shape[1], j.shape[1]), np.inf)
    scaled = j[:, used] / size[used]
    try:
        inner = np.linalg.inv(scaled.T @ scaled) / np.outer(size[used], size[used])
    except np.linalg.LinAlgError:
        return cov
    cov[np.ix_(used, used)] = inner
    return cov


SHAPES = {  # S(f) in units of its first parameter; f in MHz
    "flat": lambda q: lambda f: q[0] * np.ones_like(f),
    "1/f": lambda q: lambda f: q[0] + q[1] * 0.1 / f,  # q[1]: the density at 0.1 MHz
    "lorentzian": lambda q: lambda f: q[0] + q[1] / (1 + (f / q[2]) ** 2),
}


def _fit_spectrum(shape, trains, w, err, relax, kinds):
    """Fit W = amp exp(-T [G1/2 (1 + along) + rate of S] - n p_kind) with one spectral shape.

    The flat part and the loss per pulse may come out negative: held at zero they would bias the
    corner, which is correlated with both."""
    filters, times, n_pulses, which = trains
    along = np.array([f.along for f in filters])
    white = np.array([f.white for f in filters])
    scale = 1 / np.max(times)

    def noise_rate(p):
        q = np.array(p[2 + len(kinds) :])
        q[:2] *= scale
        s0, rest = q[0], SHAPES[shape](np.concatenate([[0.0], q[1:]]))
        rate = s0 / 4 * white
        if shape != "flat":
            rate = rate + np.array([f.rate(rest) for f in filters])
        return rate

    def exponent(p):
        pulse = np.append(p[2 : 2 + len(kinds)], 0.0)[which] * 0.01
        return times * (p[1] * scale / 2 * (1 + along) + noise_rate(p)) + n_pulses * pulse

    def residual(p):
        r = (p[0] * np.exp(-exponent(p)) - w) / err
        return np.append(r, (p[1] * scale - relax["rate"]) / relax["rate_err"])

    f_used = np.array([f.freqs[np.argmax(f.power)] for f in filters])
    g1 = max(relax["rate"], 1e-3 * scale) / scale
    head, low = [1.0, g1] + [0.05] * len(kinds), [0.0, 0.0] + [-np.inf] * len(kinds)
    high = [3.0, np.inf] + [np.inf] * len(kinds)
    starts, lo, hi = [[1.0]], [-np.inf], [np.inf]
    if shape == "1/f":
        starts, lo, hi = [[0.5, 0.5], [0.1, 3.0]], [-np.inf, 0.0], [np.inf] * 2
    elif shape == "lorentzian":
        corners = np.geomspace(f_used.min(), f_used.max(), 5)
        starts = [[0.5, 3.0, c] for c in corners]
        lo, hi = [-np.inf, 0.0, f_used.min() / 3], [np.inf, np.inf, 3 * f_used.max()]
    best = None
    for q0 in starts:
        sol = least_squares(residual, head + q0, bounds=(low + lo, high + hi), x_scale="jac")
        if best is None or sol.cost < best.cost:
            best = sol
    unit = np.array([1, scale] + [0.01] * len(kinds) + [scale, scale, 1][: len(lo)])
    p, cov = best.x * unit, _covariance(best) * np.outer(unit, unit)
    n = 2 + len(kinds)
    return {
        **{"chi2": 2 * best.cost, "dof": w.size + 1 - p.size, "amp": p[0], "p": p[2:n]},
        **{"p_err": np.sqrt(np.diag(cov))[2:n], "q": p[n:], "q_err": np.sqrt(np.diag(cov))[n:]},
        **{"corner_at_edge": bool(shape == "lorentzian" and not
                                  1.01 * lo[2] < best.x[-1] < 0.99 * hi[2])},
        **{"fit_w": p[0] * np.exp(-exponent(best.x)), "rate": noise_rate(best.x)},
    }  # fmt: skip


def _fit_rates(along, times, labels, w, err, relax, spread=None):
    """One free dephasing rate per label (sequence type and spacing), amplitude and T1 common.

    along: extra share of T1 per train; spread: how far the amplitude of each label may be from the
    common one (default: not at all). Returns (labels, index of their first train, rates, their
    covariance, total rates + errors)."""
    names = list(dict.fromkeys(labels))
    index = np.array([names.index(x) for x in labels])
    scale = 1 / np.max(times)

    def residual(p):
        total = p[1] / 2 * (1 + along) + p[2 + index]
        own = 0 if spread is None else p[2 + len(names) :]  # in units of spread
        amp = p[0] if spread is None else p[0] * (1 + (own * spread)[index])
        r = (amp * np.exp(-times * scale * np.clip(total, -20, 200)) - w) / err
        return np.hstack([r, (p[1] * scale - relax["rate"]) / relax["rate_err"], own])

    free = 0 if spread is None else len(names)
    p0 = np.concatenate([[1.0, relax["rate"] / scale], np.full(len(names), 0.5), np.zeros(free)])
    sol = least_squares(residual, p0, x_scale="jac")
    cov = _covariance(sol)
    rate = sol.x[2 : 2 + len(names)] * scale
    # total decay rate: its error includes the covariance with 1/T1
    first = np.array([np.flatnonzero(index == k)[0] for k in range(len(names))])
    g = 0.5 * (1 + along[first])
    k = np.arange(len(names)) + 2
    total = sol.x[1] * g * scale + rate
    total_err = scale * np.sqrt(cov[k, k] + g**2 * cov[1, 1] + 2 * g * cov[1, k])
    return names, first, rate, cov[np.ix_(k, k)] * scale**2, (total, total_err)


def _extra_loss(names, rate, cov, kind):
    """(loss per pulse of `kind` beyond CPMG, error): slope of the rate difference with 1/spacing.

    Noise acts on both alike and T1, readout and amplitude errors cancel, so this is the pulses."""
    pairs = [(names.index((kind, s)), names.index(("cpmg", s)), s) for k, s in names
             if k == kind and ("cpmg", s) in names]  # fmt: skip
    pairs = [x for x in pairs if np.isfinite(cov[x[0], x[0]] + cov[x[1], x[1]])]
    if not pairs:
        return np.nan, np.nan
    i, j, s = (np.array(x) for x in zip(*pairs))
    c = cov[np.ix_(i, i)] + cov[np.ix_(j, j)] - cov[np.ix_(i, j)] - cov[np.ix_(j, i)]
    weight = np.linalg.pinv(c)
    norm = 1 / s @ weight @ (1 / s)
    return float(1 / s @ weight @ (rate[i] - rate[j]) / norm), float(norm**-0.5)


def _start(record):
    """What both analyses begin with: (results so far, populations or None if there is no result).

    Every shot becomes a population; T1 is fitted from the whole record and from its parts."""
    kind, time = np.asarray(record["kind"]).astype(str), np.asarray(record["time_us"], float)
    shots = np.asarray(record["shots"])
    out = {"ok": False, "reason": "", "warnings": ""}
    for key in ("t1_us", "t2_hahn_us"):
        out[key] = out[key + "_err"] = float("nan")

    first_g, first_e = (int(np.flatnonzero(kind == k)[0]) for k in "ge")
    cal = calibrated_signal(shots[first_g], shots[first_e])
    out["contrast_snr"] = cal.snr
    if not cal.snr > MIN_SNR:
        out["reason"] = f"no readout contrast between 0 and 1 ({cal.snr:.1f} sigma)"
        return out, None
    each = cal.scale(shots)
    u, u_err = mean_and_error(each)
    relaxing = (kind == "t1") | (kind == "e")

    def fit_t1(u, u_err):
        floor = (u[first_g], u_err[first_g])
        return fit_relaxation(time[relaxing], u[relaxing], u_err[relaxing], floor)

    relax = fit_t1(u, u_err)
    if not relax["ok"] or not relax["rate"] > 0:
        out["reason"] = "no T1 decay within the times used: raise max_time"
        return out, None
    out.update(t1_us=1 / relax["rate"], t1_us_err=relax["rate_err"] / relax["rate"] ** 2)

    # does T1 move during the record?
    n_blocks = max(min(T1_BLOCKS, each.shape[1] // 100), 1)
    fits = [fit_t1(*mean_and_error(b)) for b in np.array_split(each, n_blocks, axis=1)]
    rates, rate_errs = (np.array([f[k] for f in fits]) for k in ("rate", "rate_err"))
    out["t1_blocks_us"] = 1 / np.where(rates > 0, rates, np.nan)
    moved = np.sum(((rates - np.average(rates, weights=rate_errs**-2.0)) / rate_errs) ** 2)
    out["t1_scatter"] = float(moved / max(len(rates) - 1, 1))
    return out, (u, u_err, relax)


def analyze_noise_spectrum(record):
    """Analyze one record: a dict of arrays over the sequences of a shot,

    kind ("g", "e", "t1", "hahn", "cpmg", "xy4", "xy8"), n_pulses, spacing_us, time_us (waiting or
    total free time, center to center), sign (+1 / -1: first pi/2 pulse at 0 / 180 degrees),
    and shots (sequences, shots), complex IQ in the order taken; pulse_std_us, pulse_length_us.

    Never raises on bad data: `ok` is False with a `reason`. Rates in 1/s, S in 1/s, f in MHz."""
    kind = np.asarray(record["kind"]).astype(str)
    n_pulses, time = np.asarray(record["n_pulses"]), np.asarray(record["time_us"], float)
    spacing, sign = np.asarray(record["spacing_us"], float), np.asarray(record["sign"])
    nan = float("nan")
    out, levels = _start(record)
    out["verdict"] = "none"
    for key in ("s_flat_per_s", "s_step_per_s", "corner_mhz"):
        out[key] = out[key + "_err"] = nan
    out["dephasing_limit_per_s"] = nan
    if levels is None:
        return out
    u, u_err, relax = levels

    # echo signal of every train: difference of the two first pulses
    plus = np.flatnonzero(np.isin(kind, ("hahn", *CYCLES)) & (sign > 0))
    minus = [
        np.flatnonzero((kind == kind[j]) & (n_pulses == n_pulses[j]) & (spacing == spacing[j])
                       & (sign < 0))[0]
        for j in plus
    ]  # fmt: skip
    w, w_err = u[plus] - u[minus], np.hypot(u_err[plus], u_err[minus])
    std, length = float(record["pulse_std_us"]), float(record["pulse_length_us"])
    filters, held = [], {}
    for j in plus:
        key = (kind[j], spacing[j])
        if key not in held:
            held[key] = (EchoFilter(time[j], std, length) if kind[j] == "hahn"
                         else TrainFilter(*key, std, length))  # fmt: skip
        filters.append(held[key])
    out.update(train_kind=kind[plus], train_n=n_pulses[plus], train_spacing_us=spacing[plus])
    out.update(train_time_us=time[plus], w=w, w_err=w_err)
    if not np.max(w / w_err) > MIN_SNR:
        out["reason"] = "no echo signal: check the pulses, shorten max_time"
        return out

    labels = [(kind[j], 0.0 if kind[j] == "hahn" else spacing[j]) for j in plus]
    along = np.array([f.along for f in filters])
    names, first, rate, cov, total = _fit_rates(along, time[plus], labels, w, w_err, relax)
    rate_err = np.sqrt(np.diag(cov))
    # gone before the first time played: the fit cannot give a rate
    gone = ~np.isfinite(rate_err) | (w[first] < SEEN_SIGMA * w_err[first])
    cov[gone, gone] = np.inf
    rate, total = np.where(gone, nan, rate), np.where(gone, nan, total)
    out.update(rate_kind=np.array([n[0] for n in names]))
    out.update(rate_spacing_us=np.array([n[1] for n in names]))
    out.update(rate_per_s=1e6 * rate, rate_err_per_s=1e6 * np.where(gone, nan, rate_err))
    out.update(t2_us=1 / total[0], t2_us_err=total[1] / total[0] ** 2)
    if "hahn" in out["rate_kind"]:
        echo = list(out["rate_kind"]).index("hahn")
        out.update(t2_hahn_us=out["t2_us"][echo], t2_hahn_us_err=out["t2_us_err"][echo])

    # A train type that loses more than CPMG shows errors of the pulses, and those need not add up
    # evenly from pulse to pulse: it is left out of the spectrum.
    kinds = [k for k in CYCLES if k in kind]
    xy = [k for k in kinds if k != "cpmg"]
    extra = np.array([_extra_loss(names, rate, cov, k) for k in xy]).reshape(-1, 2)
    out.update(xy_kind=np.array(xy), xy_extra_loss=extra[:, 0], xy_extra_loss_err=extra[:, 1])
    bad = [k for k, (loss, err) in zip(xy, extra) if loss > SEEN_SIGMA * err]
    kinds = [k for k in kinds if k not in bad]
    keep = ~np.isin(kind[plus], bad)
    which = np.array([kinds.index(k) if k in kinds else len(kinds) for k in kind[plus][keep]])
    used = ([filters[i] for i in np.flatnonzero(keep)], time[plus][keep], n_pulses[plus][keep], which)  # fmt: skip

    fits = {s: _fit_spectrum(s, used, w[keep], w_err[keep], relax, kinds) for s in SHAPES}
    gain = {s: fits["flat"]["chi2"] - fits[s]["chi2"] for s in FALLING_CHI2}
    aic = {s: fits[s]["chi2"] + 2 * len(fits[s]["q"]) for s in SHAPES}
    better = [s for s in FALLING_CHI2 if gain[s] > FALLING_CHI2[s]]
    if better:
        chosen = min(better, key=aic.get)
        other = "1/f" if chosen == "lorentzian" else "lorentzian"
        verdict = chosen if aic[other] - aic[chosen] > DECIDED_AIC else "falling, shape undecided"
    else:
        chosen = "flat"
        seen = fits["flat"]["q"][0] > SEEN_SIGMA * fits["flat"]["q_err"][0]
        verdict = "flat" if seen else "none"
    fit = fits[chosen]
    if fit["chi2"] > MISFIT * fit["dof"] or fit["q"][0] < -SEEN_SIGMA * fit["q_err"][0]:
        verdict = "no model fits"  # nor is a number taken from one
        fit = dict(fit, **{k: np.full_like(fit[k], nan) for k in ("q", "q_err", "p", "p_err")})
    out.update(verdict=verdict, model=chosen, w_fit=np.full(w.size, nan))
    out["w_fit"][keep] = fit["fit_w"]
    out.update({f"chi2_{s.replace('/', '')}": fits[s]["chi2"] for s in SHAPES})
    out.update({f"dof_{s.replace('/', '')}": fits[s]["dof"] for s in SHAPES})
    out.update(s_flat_per_s=1e6 * fit["q"][0], s_flat_per_s_err=1e6 * fit["q_err"][0])
    if chosen != "flat":  # Lorentzian: height; 1/f: density at 0.1 MHz
        out.update(s_step_per_s=1e6 * fit["q"][1], s_step_per_s_err=1e6 * fit["q_err"][1])
    if chosen == "lorentzian" and not fit["corner_at_edge"]:
        out.update(corner_mhz=fit["q"][2], corner_mhz_err=fit["q_err"][2])
    if verdict == "none":
        flat, flat_err = fit["q"][0], fit["q_err"][0]
        out["dephasing_limit_per_s"] = 1e6 * (max(flat, 0) + 1.645 * flat_err) / 4
    out.update(pulse_kind=np.array(kinds), pulse_loss=fit["p"], pulse_loss_err=fit["p_err"])

    # S at the main frequency of each spacing: the chosen fit, corrected by the measured rates. The
    # fit supplies the share of the higher harmonics and the loss per pulse.
    points = []
    model_rate = dict(zip([labels[k] for k in np.flatnonzero(keep)], fit["rate"]))
    for tau in sorted({n[1] for n in names if n[1]}):
        i = np.array(
            [i for i, n in enumerate(names) if n[1] == tau and n[0] in kinds and not gone[i]]
        )
        if not i.size:
            points.append((0.5 / tau, nan, nan))
            continue
        p, p_err = (np.array([fit[x][kinds.index(names[k][0])] for k in i]) for x in ("p", "p_err"))
        per_rate = 4 / np.array([filters[first[k]].white for k in i])
        values = per_rate * (rate[i] - p / tau - np.array([model_rate[names[k]] for k in i]))
        # the errors of the train types are correlated: amplitude and T1 are common
        c = np.outer(per_rate, per_rate) * (cov[np.ix_(i, i)] + np.diag((p_err / tau) ** 2))
        weight = np.diag(c) ** -1.0 / np.sum(np.diag(c) ** -1.0)
        at = SHAPES[chosen](fit["q"])(0.5 / tau)
        points.append((0.5 / tau, at + weight @ values, np.sqrt(weight @ c @ weight)))
    f, s, s_err = np.array(points).T
    out.update(s_freq_mhz=f, s_per_s=1e6 * s, s_err_per_s=1e6 * s_err)

    warn = []
    if np.any(gone):
        lost = ", ".join(f"{k} {s:.2f} us" for (k, s), g in zip(names, gone) if g)
        warn.append(
            f"no signal left at the shortest time for {lost}: bad pulses, or lower time_shares"
        )
    if "hahn" in out["rate_kind"]:
        var = np.diag(cov) + cov[echo, echo] - 2 * cov[echo]
        above = rate - rate[echo] > SEEN_SIGMA * np.sqrt(np.where(np.isfinite(var), var, np.inf))
        if np.any(above):
            lost = ", ".join(f"{k} {s:.2f} us" for (k, s), x in zip(names, above) if x)
            warn.append(f"dephasing above that of the echo in {lost}: not falling noise, do not use "
                        "it for the photon step")  # fmt: skip
    if out["t1_scatter"] > T1_MOVED:
        warn.append("T1 moved during the record: the T1 part taken off is an average")
    if verdict == "no model fits":
        warn.append("rates and T2 stand, a spectrum does not: calibrate the pulses, repeat")
    if np.any(fit["p"] > SEEN_SIGMA * fit["p_err"]):
        warn.append("a loss per pulse is seen: noise that rises with frequency looks the same")
    if bad:
        warn.append(f"{', '.join(bad)} loses more per pulse than CPMG: the pulses are imperfect, and "
                    "it is left out of the spectrum")  # fmt: skip
    out.update(ok=True, warnings="; ".join(warn))
    return out


def _fit_nutation(length, u, err, freq):
    """(measured / expected Rabi frequency, error) from the driven Rabi oscillation at `freq`."""

    def residual(p):
        wave = p[1] + p[2] * (1 - np.cos(2 * np.pi * p[0] * freq * length)) / 2
        return np.hstack([(wave - u) / err, p[1] / 0.1, (p[2] - 1) / 0.2])  # levels nearly known

    start = min(np.linspace(0.4, 2.0, 81), key=lambda s: np.sum(residual([s, 0.0, 1.0]) ** 2))
    best = least_squares(residual, [start, 0.0, 1.0], x_scale="jac")
    return float(best.x[0]), float(np.sqrt(_covariance(best)[0, 0]))


def _fit_step(columns, falling, rates, cov):
    """Linear fits of the rates (one set per row) with `columns` (sequences, terms) alone and with
    each column of `falling` (sequences, exponents) added, whose height is not negative.

    Returns (values [fit, row, terms + 1], chi^2 [fit, row]); fit 0 has no falling noise."""
    root = np.linalg.inv(np.linalg.cholesky(cov))
    b = root @ np.atleast_2d(rates).T
    values, chi2 = [], []
    for extra in (None, *falling.T):
        x = root @ (columns if extra is None else np.column_stack([columns, extra]))
        v = np.linalg.pinv(x) @ b
        miss = np.sum((x @ v - b) ** 2, axis=0)
        if extra is None:
            v = np.vstack([v, np.zeros(v.shape[1])])
        else:
            negative = v[-1] < 0
            v, miss = np.where(negative, values[0].T, v), np.where(negative, chi2[0], miss)
        values.append(v.T)
        chi2.append(miss)
    return np.array(values), np.array(chi2)


def analyze_spin_lock(record, kappa_mhz, chi2_mhz, dispersion_mhz=0.0, seed=0):
    """Photon step from spin locking: the record of `analyze_noise_spectrum` with the kinds "lock"
    (drive along the state) and "rabi" (the same drive from 0), and `drive_mhz`, the Rabi frequency
    of each sequence expected from the pi pulse.

    The decay under a drive of Rabi frequency f is G1/2 + S(f)/4. S/4 = step / (1 + (f/corner)^2) +
    white + power law, corner = sqrt(kappa^2 + (2chi)^2), and the echo of the same record is the low
    end. dispersion_mhz: full width of the charge dispersion; half of it is the largest detuning.

    Never raises on bad data: `ok` is False with a `reason`."""
    kind, time = np.asarray(record["kind"]).astype(str), np.asarray(record["time_us"], float)
    sign, drive = np.asarray(record["sign"]), np.asarray(record["drive_mhz"], float)
    nan = float("nan")
    out, levels = _start(record)
    for key in ("photon_step_per_s", "n_photon", "white_per_s", "power_per_s", "echo_rate_per_s"):
        out[key] = out[key + "_err"] = nan
    out.update(photon_step_seen=False, photon_step_limit_per_s=nan, step_above_line=nan)
    corner = float(np.hypot(kappa_mhz, chi2_mhz))
    k, x = 2e6 * np.pi * kappa_mhz, 2e6 * np.pi * chi2_mhz
    per_photon = k * x**2 / (k**2 + x**2)  # dephasing per thermal photon, few photons
    out.update(step_corner_mhz=corner, dephasing_per_photon_per_s=per_photon)
    if levels is None:
        return out
    u, u_err, relax = levels

    # Rabi frequency against the one expected from the pi pulse, at the strongest and weakest drive
    tested = np.unique(drive[kind == "rabi"])[::-1]
    scale = [_fit_nutation(time[pick], u[pick], u_err[pick], f)
             for f in tested for pick in [(kind == "rabi") & (drive == f)]]  # fmt: skip
    out.update(
        rabi_scale=np.array([s[0] for s in scale]), rabi_scale_err=np.array([s[1] for s in scale])
    )
    out["rabi_scale_mhz"] = tested

    plus = np.flatnonzero(np.isin(kind, ("lock", "hahn")) & (sign > 0))
    minus = [np.flatnonzero((kind == kind[j]) & (drive == drive[j]) & (time == time[j])
                            & (sign < 0))[0] for j in plus]  # fmt: skip
    w, w_err = u[plus] - u[minus], np.hypot(u_err[plus], u_err[minus])
    out.update(lock_kind=kind[plus], lock_drive_mhz=drive[plus], lock_time_us=time[plus])
    out.update(lock_w=w, lock_w_err=w_err)
    if not np.max(w / w_err) > MIN_SNR:
        out["reason"] = "no signal after the spin lock: check the pulses, shorten max_time"
        return out

    # A detuned drive tilts the axis: more T1, less noise. Half the largest tilt is taken off, and
    # three tenths of it are counted as its error.
    labels = [(kind[j], drive[j]) for j in plus]
    names = list(dict.fromkeys(labels))
    lock = np.array([n[0] == "lock" for n in names])
    freq = np.array([n[1] for n in names]) * scale[0][0]
    offset = dispersion_mhz / 2
    tilt = np.where(lock, offset**2 / (offset**2 + freq**2 + 1e-12), 0.0)
    spread = np.where(lock, AMP_SPREAD + tilt / 2, ECHO_AMP_SPREAD)
    at = np.array([names.index(x) for x in labels])
    _, first, rate, cov, total = _fit_rates(
        tilt[at] / 2, time[plus], labels, w, w_err, relax, spread
    )
    cov = cov + np.outer(tilt, tilt) * (0.3 * relax["rate"] / 2) ** 2
    good = np.isfinite(np.diag(cov)) & (w[first] > SEEN_SIGMA * w_err[first])
    rate_err = np.sqrt(np.where(good, np.diag(cov), np.nan))
    rate = np.where(good, rate, np.nan)
    out.update(lock_freq_mhz=freq[lock], lock_rate_per_s=1e6 * rate[lock])
    out.update(lock_rate_err_per_s=1e6 * rate_err[lock])
    echo = int(np.flatnonzero(~lock)[0])
    out.update(echo_rate_per_s=1e6 * rate[echo], echo_rate_per_s_err=1e6 * rate_err[echo])
    out.update(t2_hahn_us=1 / total[0][echo], t2_hahn_us_err=total[1][echo] / total[0][echo] ** 2)
    if good[lock].sum() < 2:
        out["reason"] = "fewer than two Rabi frequencies with a signal: lower time_shares"
        return out

    # rate of each sequence per unit of step, white noise and power law (1 at 0.1 MHz)
    pick = kind[plus] == "hahn"
    width = float(record["pulse_std_us"]), float(record["pulse_length_us"])
    filters = [_echo_filter(float(t), *width) for t in time[plus][pick]]

    def row(shape):
        """Of the lock at its Rabi frequency; of the echo the slope of its exponent with time."""
        t = time[plus][pick]
        exponent = [t_ * f.rate(shape) / f.rate(np.ones_like) for t_, f in zip(t, filters)]
        slope = (
            np.polyfit(t, exponent, 1, w=w[pick] / w_err[pick])[0]
            if t.size > 1
            else exponent[0] / t[0]
        )
        with np.errstate(divide="ignore"):
            return np.where(lock, shape(np.hypot(freq, offset)) * (1 - tilt / 2), slope)

    columns = np.column_stack([row(lambda f: 1 / (1 + (f / corner) ** 2)), row(np.ones_like)])[good]
    falling = np.column_stack([row(lambda f, a=a: (0.1 / f) ** a) for a in POWERS])[good]
    y, c = 1e6 * rate[good], 1e12 * cov[np.ix_(good, good)]
    values, chi2 = (x[:, 0] for x in _fit_step(columns, falling, y, c))
    # how much each fit counts: a falling noise has to earn its extra parameter (AIC)
    weight = np.exp(-(chi2 - chi2.min()) / 2) * np.append(1, np.full(len(POWERS), PENALTY))
    weight /= weight.sum()
    best = weight @ values
    # scatter: new noise on the rates, each time read with one of the fits
    rng = np.random.default_rng(seed)
    again = _fit_step(columns, falling, rng.multivariate_normal(y, c, DRAWS), c)[0]
    draws = again[rng.choice(len(weight), DRAWS, p=weight), np.arange(DRAWS)]
    for key, value, column in zip(("photon_step", "white", "power"), best, draws.T):
        out[key + "_per_s"] = float(value)
        out[key + "_per_s_err"] = float(np.diff(np.percentile(column, [16, 84]))[0] / 2)
    without = _fit_step(columns[:, 1:], falling, y, c)[1].min()
    seen = best[0] > 0 and without - chi2.min() > SEEN_SIGMA**2
    out.update(photon_step_seen=bool(seen), step_delta_chi2=float(without - chi2.min()))
    out["photon_step_limit_per_s"] = float(np.percentile(draws[:, 0], 95) - min(best[0], 0))
    out["step_above_line"] = float(np.mean(draws[:, 0] > STEP_LINE_PER_S))
    out.update(falling_weight=float(1 - weight[0]), power_exponent=POWERS[np.argmin(chi2[1:])])
    out.update(
        n_photon=best[0] / per_photon, n_photon_err=out["photon_step_per_s_err"] / per_photon
    )
    dof = int(good.sum()) - columns.shape[1] - int(np.argmin(chi2) > 0)
    out.update(step_chi2=float(chi2.min()), step_dof=dof)

    warn = []
    if out["t1_scatter"] > T1_MOVED:
        warn.append("T1 moved during the record: the T1 part taken off is an average")
    if abs(scale[0][0] - 1) > 0.05:
        warn.append(f"the drive is {scale[0][0]:.2f} times as strong as the pi pulse says: recalibrate "
                    "it (the frequencies used here are the measured ones)")  # fmt: skip
    fast = scale[-1][0] / scale[0][0]
    fast_err = np.hypot(scale[-1][1], scale[0][1])
    if fast > 1 + SEEN_SIGMA * fast_err:
        seen = freq[lock].min() * np.sqrt(fast**2 - 1)
        if seen > max(offset, 0.1 * freq[lock].min()):
            warn.append(f"the weakest drive is detuned by about {seen:.3f} MHz")
    if not np.all(good):
        warn.append("no signal left at the shortest time for some Rabi frequencies")
    if out["step_chi2"] > 2 * out["step_dof"] + 4:
        warn.append(f"step, white noise and power law miss the data (chi^2 {out['step_chi2']:.0f} for "
                    f"{out['step_dof']}): a narrow feature, or a corner that is not at kappa")  # fmt: skip
    out.update(ok=True, warnings="; ".join(warn))
    return out
