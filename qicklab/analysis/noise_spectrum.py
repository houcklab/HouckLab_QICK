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
WAIT_T1 = 5.0  # wait between sequences in T1, below which what the last one left shows
WAIT_NO_VERDICT = 3.0  # and below which no conclusion is drawn
AMP_SPREAD = 0.02  # by which the amplitudes of two spin-lock decays may differ
ECHO_AMP_SPREAD = 0.05  # and that of the echo, which has a pi pulse
FALLING = (0.25, 0.5, 0.75, 1.0, 1.5, 2.0)  # exponents tried for noise that falls without a corner
MIN_TESTED = 4  # Rabi frequencies from which on the step can be told from other noise
AS_GOOD = 4.0  # by which chi^2 + 2 per parameter of a fit may exceed the best one's and still count
DRAWS = 4000
PHOTON_LINE = 7e-4  # thermal photons above which the wiring is worth changing (coherence, 321f0eb)
CORNERS = np.geomspace(0.25, 4, 33)  # tried for the corner, in units of the one of the mode
CORNER_CHI2 = 3.84  # 95 % for the corner
DECIDED = 0.95  # probability of one side of the line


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


def short_wait(kind, time, u, u_err, wait_us, echo):
    """Compare the wait between sequences with T1: (wait in T1, warning or "").

    A sequence starts with a share s = exp(-wait/T1) of the population the one before it ended with:
    a pulse train then has its signal times 1 - 2 s, a T1 decay times 1 - s. `u` (programs,
    sequences) is on the scale of the two levels, in the order played; echo(u, u_err) gives (time,
    signal, error) of the echo without anything added. The size of the error comes from the same
    data with s taken out."""
    first_g, first_e = (int(np.flatnonzero(kind == k)[0]) for k in "ge")
    decays = (kind == "e") | (kind == "t1")

    def rates(v, err):
        t1 = fit_relaxation(time[decays], v[decays], err[decays], (v[first_g], err[first_g]))
        dephasing = fit_relaxation(*echo(v, err))["rate"] - t1["rate"] / 2
        return np.array([t1["rate"], dephasing, t1["rate_err"]])

    found = []
    for v, err in zip(u, u_err):
        raw = now = rates(v, err)
        for _ in range(8 if 0 < raw[0] * wait_us < 1.2 * WAIT_T1 else 0):
            kept, p = np.exp(-wait_us * max(now[0], 0)), v
            for _ in range(20):  # the levels 0 and 1 start with something left, too
                s = np.minimum(kept * np.roll(p, 1), 0.4)
                p = s[first_g] + v * (1 - s[first_e] - s[first_g])
            free = np.where(decays, p / (1 - s), 0.5 + (p - 0.5) / (1 - 2 * s))
            free[first_g] = 0.0
            now = rates(free, err)
        found.append(np.append(raw, now))
    raw_t1, raw_echo, _, true_t1, true_echo, err = np.mean(found, axis=0)
    ratio, ratio_err = wait_us * true_t1, wait_us * err / np.sqrt(len(found))
    if not 0 < ratio < WAIT_T1 - 2 * ratio_err:
        return ratio, ""
    return ratio, (
        f"relax_delay is {ratio:.1f} T1, not {WAIT_T1:.0f}: T1 reads about "
        f"{100 * (1 - true_t1 / raw_t1):.0f} % low and the echo dephasing about "
        f"{1e6 * (true_echo - raw_echo):.0f} /s low"
    )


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
    """What both analyses begin with: (results so far, None if there is no result, else populations,
    their errors, the T1 fit and a list of warnings).

    Every shot becomes a population; T1 is fitted from the whole record and from its parts."""
    kind, time = np.asarray(record["kind"]).astype(str), np.asarray(record["time_us"], float)
    shots = np.asarray(record["shots"])
    out = {"ok": False, "reason": "", "warnings": ""}
    for key in ("t1_us", "t2_hahn_us"):
        out[key] = out[key + "_err"] = float("nan")

    out["wait_t1"], warn = float("nan"), []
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

    if "relax_delay_us" in record:
        plus, minus = (np.flatnonzero((kind == "hahn") & (np.asarray(record["sign"]) == s))
                       for s in (1, -1))  # fmt: skip

        def echo(v, err):
            return time[plus], v[plus] - v[minus], np.hypot(err[plus], err[minus])

        out["wait_t1"], text = short_wait(
            kind, time, u[None], u_err[None], float(record["relax_delay_us"]), echo
        )
        warn += [text] if text else []
    if out["t1_scatter"] > T1_MOVED:
        warn.append("T1 moved during the record: the T1 part taken off is an average")
    return out, (u, u_err, relax, warn)


def negative_rate(rate, err):
    """A warning, in a list, when a dephasing rate is below zero by more than 3 sigma."""
    if not np.any(np.asarray(rate) < -SEEN_SIGMA * np.asarray(err)):  # False where a rate is NaN
        return []
    return ["a dephasing rate is below zero by more than 3 sigma: T1 reads too short, by a short "
            "relax_delay or by the readout"]  # fmt: skip


def analyze_noise_spectrum(record):
    """Analyze one record: a dict of arrays over the sequences of a shot,

    kind ("g", "e", "t1", "hahn", "cpmg", "xy4", "xy8"), n_pulses, spacing_us, time_us (waiting or
    total free time, center to center), sign (+1 / -1: first pi/2 pulse at 0 / 180 degrees),
    and shots (sequences, shots), complex IQ in the order taken; pulse_std_us, pulse_length_us;
    relax_delay_us, which is compared with T1 when it is there.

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
    u, u_err, relax, warn = levels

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
    if chosen == "lorentzian" and (
        fit["corner_at_edge"] or fit["q"][2] < 0.5 / np.max(spacing[plus][kind[plus] != "hahn"])
    ):
        # a steeper power law than 1/f gives this as well
        verdict, fit["corner_at_edge"] = "falling, shape undecided", True
    if fit["chi2"] > MISFIT * fit["dof"] or fit["q"][0] < -SEEN_SIGMA * fit["q_err"][0]:
        verdict = "no model fits"  # nor is a number taken from one
    if out["wait_t1"] < WAIT_NO_VERDICT:
        verdict = "relax_delay too short"
    if verdict in ("no model fits", "relax_delay too short"):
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

    warn += negative_rate(rate, rate_err)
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
            warn.append(f"dephasing above that of the echo in {lost}: not falling noise, do not "
                        "use it for the photon step")  # fmt: skip
    if verdict == "no model fits":
        warn.append("rates and T2 stand, a spectrum does not: noise of another shape than 1/f or "
                    "one corner, or, when XY loses more than CPMG, the pulses")  # fmt: skip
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


def _other_noise(lock, freq, falling_row, tested):
    """What besides the step and white noise may be in the rates: {name: (share, columns)}.

    One power law for echo and locks. When the Rabi frequencies test it also a slow fluctuator (the
    echo loses all it can at the switching rate, the locks see the 1/f^2 tail: two free heights) and
    a rate that grows with the power of the drive (heating, phase noise of the generator)."""
    out = {"no other noise": (1.0, np.empty((lock.size, 0)))}
    for a in FALLING:
        out[f"1/f^{a:g} noise"] = (1 / len(FALLING), falling_row(a)[:, None])
    if tested:
        with np.errstate(divide="ignore"):
            tail = np.where(lock, (0.1 / freq) ** 2, 0.0)
        out["a slow fluctuator"] = (1.0, np.column_stack([tail, ~lock]))
        rise = np.where(lock, freq**2, 0.0)
        for name, (share, columns) in list(out.items()):
            name = "" if name == "no other noise" else name + " and "
            out[name + "a rate growing with the drive"] = (share, np.column_stack([columns, rise]))
    return out


def _fit_step(base, others, y, cov, rng):
    """Linear fits of the rates y with the columns `base` and those of each of `others`, whose
    heights are not negative. Every added column has to earn its place (Akaike).

    Returns (names, weights, chi^2 + 2 per column, values of `base` per fit, draws of `base` over all
    fits, smallest chi^2 and its degrees of freedom)."""
    root, n = np.linalg.inv(np.linalg.cholesky(cov)), base.shape[1]
    fits = []
    for name, (share, extra) in others.items():
        x = root @ np.column_stack([base, extra])
        v = np.linalg.pinv(x) @ root @ y
        if x.shape[1] <= y.size and np.all(v[n:] >= 0):  # else a smaller fit is the better one
            chi2 = np.sum((x @ v - root @ y) ** 2)
            fits.append((name, share, chi2, x.shape[1], v, x))
    names, shares, chi2, size, v, x = zip(*fits)
    score = np.array(chi2) + 2 * (np.array(size) - n)
    weight = np.array(shares) * np.exp(-(score - score.min()) / 2)
    weight /= weight.sum()
    draws = []
    for k, count in enumerate(np.round(weight * DRAWS).astype(int)):
        d = rng.multivariate_normal(v[k], np.linalg.pinv(x[k].T @ x[k]), 8 * count + 1)
        draws.append(d[np.all(d[:, n:] >= 0, axis=1)][:count, :n])
    best = int(np.argmin(chi2))
    values = np.array([w[:n] for w in v])
    return (names, weight, score, values, np.concatenate(draws), chi2[best], y.size - size[best])


def analyze_spin_lock(record, kappa_mhz, chi2_mhz, dispersion_mhz=0.0, seed=0):
    """Photon step from spin locking: the record of `analyze_noise_spectrum` with the kinds "lock"
    (drive along the state) and "rabi" (the same drive from 0), and `drive_mhz`, the Rabi frequency
    of each sequence expected from the pi pulse.

    The decay under a drive of Rabi frequency f is G1/2 + S(f)/4. S/4 = step / (1 + (f/corner)^2) +
    white + other noise, corner = sqrt(kappa^2 + (2chi)^2), and the echo of the same record is the
    low end. All kinds of other noise that fit count in the step, its error and the verdict: more or
    fewer than PHOTON_LINE thermal photons, which kappa and 2chi turn into a step.
    dispersion_mhz: full width of the charge dispersion; half of it is the largest detuning.

    Never raises on bad data: `ok` is False with a `reason`."""
    kind, time = np.asarray(record["kind"]).astype(str), np.asarray(record["time_us"], float)
    sign, drive = np.asarray(record["sign"]), np.asarray(record["drive_mhz"], float)
    nan = float("nan")
    out, levels = _start(record)
    for key in ("photon_step_per_s", "n_photon", "white_per_s", "echo_rate_per_s"):
        out[key] = out[key + "_err"] = nan
    out.update(photon_step_seen=False, photon_step_limit_per_s=nan, step_above_line=nan)
    out.update(corner_free_mhz=nan, corner_free_lo_mhz=nan, corner_free_hi_mhz=nan)
    out.update(verdict="undecided", verdict_reason="", step_tested=False)
    corner = float(np.hypot(kappa_mhz, chi2_mhz))
    k, x = 2e6 * np.pi * kappa_mhz, 2e6 * np.pi * chi2_mhz
    per_photon = k * x**2 / (k**2 + x**2)  # dephasing per thermal photon, few photons
    line = PHOTON_LINE * per_photon
    out.update(step_corner_mhz=corner, dephasing_per_photon_per_s=per_photon, step_line_per_s=line)
    if levels is None:
        return out
    u, u_err, relax, warn = levels

    # Rabi frequency against the one expected from the pi pulse, at the strongest and weakest drive
    tested = np.unique(drive[kind == "rabi"])[::-1]
    scale = [_fit_nutation(time[pick], u[pick], u_err[pick], f)
             for f in tested for pick in [(kind == "rabi") & (drive == f)]]  # fmt: skip
    out.update(
        rabi_scale=np.array([s[0] for s in scale]), rabi_scale_err=np.array([s[1] for s in scale])
    )
    out["rabi_scale_mhz"] = tested

    # the partner of a lock is half a Rabi period longer (experiments/noise_spectrum.py)
    plus = np.flatnonzero(np.isin(kind, ("lock", "hahn")) & (sign > 0))
    minus = np.array([
        min(np.flatnonzero((kind == kind[j]) & (drive == drive[j]) & (sign < 0)),
            key=lambda i: abs(time[i] - time[j]))
        for j in plus
    ])  # fmt: skip
    w, w_err, when = u[plus] - u[minus], np.hypot(u_err[plus], u_err[minus]), time[plus]
    when = (when + time[minus]) / 2
    out.update(lock_kind=kind[plus], lock_drive_mhz=drive[plus], lock_time_us=when)
    out.update(lock_w=w, lock_w_err=w_err)
    if not np.max(w / w_err) > MIN_SNR:
        out["reason"] = "no signal after the spin lock: check the pulses, shorten max_time"
        return out

    # A detuned drive tilts the axis: more T1, less noise. The square of the detuning is known from
    # the dispersion (half its largest value, +/- 0.3 of it) and from how much faster than the
    # strongest the weakest drive turns the state.
    labels = [(kind[j], drive[j]) for j in plus]
    names = list(dict.fromkeys(labels))
    lock = np.array([n[0] == "lock" for n in names])
    freq = np.array([n[1] for n in names]) * scale[0][0]
    weakest, offset = freq[lock].min(), dispersion_mhz / 2
    fast = scale[-1][0] / scale[0][0]
    fast_err = float(np.hypot(scale[-1][1], scale[0][1]))
    square = square_err = 0.0
    if offset:
        weight = np.array([0.3 * offset**2, 2 * fast * fast_err * weakest**2]) ** -2.0
        square = weight @ [offset**2 / 2, (fast**2 - 1) * weakest**2] / weight.sum()
        square, square_err = np.clip(square, 0, offset**2), weight.sum() ** -0.5
    detuned = fast > np.hypot(1, max(offset / weakest, 0.1)) + SEEN_SIGMA * fast_err
    tilt = np.where(lock, square / (square + freq**2 + 1e-12), 0.0)
    tilt_err = np.where(lock, square_err / (square + freq**2 + 1e-12), 0.0)
    spread = np.where(lock, AMP_SPREAD + tilt / 2, ECHO_AMP_SPREAD)
    at = np.array([names.index(x) for x in labels])
    _, first, rate, cov, total = _fit_rates(tilt[at], when, labels, w, w_err, relax, spread)
    cov = cov + np.outer(tilt_err, tilt_err) * (relax["rate"] / 2) ** 2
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
            return np.where(lock, shape(np.sqrt(freq**2 + square)) * (1 - tilt), slope)

    def step_and_white(at):
        return np.column_stack([row(lambda f: 1 / (1 + (f / at) ** 2)), row(np.ones_like)])[good]

    base = step_and_white(corner)
    out["step_tested"] = bool(good[lock].sum() >= MIN_TESTED)
    others = _other_noise(lock, freq, lambda a: row(lambda f: (0.1 / f) ** a), out["step_tested"])
    others = {name: (share, x[good]) for name, (share, x) in others.items()}
    y, c = 1e6 * rate[good], 1e12 * cov[np.ix_(good, good)]
    rng = np.random.default_rng(seed)
    other, weight, score, values, draws, chi2, dof = _fit_step(base, others, y, c, rng)
    for key, value, column in zip(("photon_step", "white"), weight @ values, draws.T):
        out.update({key + "_per_s": float(value), key + "_per_s_err": float(np.std(column))})
    step, step_err = out["photon_step_per_s"], out["photon_step_per_s_err"]
    without = _fit_step(base[:, 1:], others, y, c, rng)[5]
    out.update(photon_step_seen=bool(step > 0 and without - chi2 > SEEN_SIGMA**2))
    out.update(step_delta_chi2=float(without - chi2), step_chi2=float(chi2), step_dof=dof)
    out["photon_step_limit_per_s"] = float(np.percentile(draws[:, 0], 95) - min(step, 0))
    out.update(n_photon=step / per_photon, n_photon_err=step_err / per_photon)
    out.update(other_noise=np.array(other), other_weight=weight, other_step_per_s=values[:, 0])

    # the corner as the data have it: noise of another origin has its own
    elsewhere = ""
    if out["photon_step_seen"] and out["step_tested"]:
        fits = [_fit_step(step_and_white(corner * x), others, y, c, rng) for x in CORNERS]
        cost = np.array([f[2].min() for f in fits])
        near = corner * CORNERS[cost < cost.min() + CORNER_CHI2]
        out.update(corner_free_mhz=float(corner * CORNERS[np.argmin(cost)]))
        out.update(corner_free_lo_mhz=float(near.min()), corner_free_hi_mhz=float(near.max()))
        if not near.min() <= corner <= near.max():
            elsewhere = (f"the step fits a corner at {out['corner_free_mhz']:.2f} MHz ({near.min():.2f} to "
                         f"{near.max():.2f}) better than at {corner:.2f}, where this mode has it: noise of "
                         "another origin, or kappa and 2chi are wrong")  # fmt: skip

    # which side of the line, or why none can be named
    warn += negative_rate(rate, rate_err)
    above = float(np.mean(draws[:, 0] > line))
    against = (score - score.min() < AS_GOOD) & ((values[:, 0] > line) != (step > line))
    held = ""
    if out["wait_t1"] < WAIT_NO_VERDICT:
        held = f"relax_delay is only {out['wait_t1']:.1f} T1"
    elif detuned:
        held = (f"the weakest drive is detuned by about {weakest * np.sqrt(fast**2 - 1):.3f} MHz: "
                "correct f_ge, or give the charge dispersion as dispersion_mhz")  # fmt: skip
    elif chi2 > 2 * dof + 4:
        held = (f"no combination of step and other noise fits (chi^2 {chi2:.0f} for {dof} degrees "
                "of freedom): a narrow feature, or a corner that is not at kappa")  # fmt: skip
    elif step - out["echo_rate_per_s"] > 2 * np.hypot(step_err, out["echo_rate_per_s_err"]):
        held = "the step exceeds the echo dephasing, which it is a part of"
    elif step < -2 * step_err:
        held = ("the step is below zero by more than 2 sigma: something adds to the decay at "
                "strong drive")  # fmt: skip
    elif elsewhere:
        held = elsewhere
    if held:
        out["verdict_reason"] = held
        warn.append(held)
    else:
        out["step_above_line"] = above
        if np.any(against):
            k = int(np.argmax(np.where(against, weight, 0)))
            out["verdict_reason"] = f"with {other[k]} it is {values[k, 0]:.0f} /s"
        elif min(above, 1 - above) > 1 - DECIDED:
            out["verdict_reason"] = "the error reaches across the line"
        else:
            out["verdict"] = "above" if above > 0.5 else "below"
    if abs(scale[0][0] - 1) > 0.05:
        warn.append(f"the drive is {scale[0][0]:.2f} times as strong as the pi pulse says: "
                    "recalibrate it (the frequencies used here are the measured ones)")  # fmt: skip
    if not np.all(good):
        warn.append("no signal left at the shortest time for some Rabi frequencies")
    out.update(ok=True, warnings="; ".join(warn))
    return out
