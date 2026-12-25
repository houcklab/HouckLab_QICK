"""Slow drift of an output against a reference: slope, random walk or 1/f noise, white floor, Allan
deviation.

Works on a relative quantity y(t): the logarithm of an amplitude ratio (0.01 % is 1e-4) or a
phase in rad. Model of the points: y = offset + slope t + k temperature + white noise + either a random
walk or flicker (1/f) noise, points equally spaced. docs/experiments/output_drift.md#analysis.
"""

import datetime

import numpy as np
from scipy.fft import dst
from scipy.ndimage import maximum_filter1d, minimum_filter1d
from scipy.optimize import minimize_scalar
from scipy.stats import chi2, norm

from qicklab.analysis.phase_noise import ADC_FULL_SCALE, db

MAX_SHOT = 0.05  # relative shot error of a point above which there is no signal to follow
Z95 = 1.645  # one-sided 95 %
WINDOWS_S = (3600.0, 86400.0)  # the change of the output is quoted within these times
CLIPS_DBFS = -3.0  # ADC level above which a drift may be hidden


# model fit --------------------------------------------------------------------------------------


def fit_drift(t_s, y, temperature=None):
    """Maximum-likelihood slope, temperature coefficient, white noise and slow noise of y(t).

    Uses the first differences of y: their covariance (white noise: tridiagonal, random walk:
    diagonal, flicker noise: nearly so) is diagonal in the sine transform. Slow noise is a random walk or
    flicker noise, whichever fits better. Returns a dict: ok, error, slope and slope_err
    per second, slope_seen (above 2 standard errors), slope_upper (95 % limit on |slope|),
    temp_coef / temp_coef_err per unit of temperature, white (standard deviation of a point),
    walk (standard deviation of the walk after one second), walk_seen, walk_upper, and the same for flicker
    noise: its spectrum is flicker^2 / (2 sin(pi f step_s)) per sample. The one that fits worse is 0;
    its limit is 0 once the data exclude it.
    """
    t_s, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    good = np.isfinite(t_s) & np.isfinite(y)
    columns = [t_s]
    if temperature is not None:
        columns.append(np.asarray(temperature, dtype=float))
        good &= np.isfinite(columns[1])
    names = ("slope", "slope_err", "slope_upper", "temp_coef", "temp_coef_err", "white", "walk")
    out = dict.fromkeys((*names, "walk_upper", "flicker", "flicker_upper", "step_s"), np.nan)
    out |= {
        "ok": False,
        "error": "",
        "slope_seen": False,
        "walk_seen": False,
        "flicker_seen": False,
    }
    if good.sum() < 10:
        return out | {"error": f"{good.sum()} usable points, at least 10 needed"}
    if temperature is not None and np.ptp(columns[1][good]) == 0:
        return out | {"error": "the temperature does not change"}
    d = np.diff(y[good])
    x = np.stack([np.diff(c[good]) for c in columns], 1)
    n, dt = len(d), float(np.median(x[:, 0]))
    if not np.any(d):
        return out | {"error": "the values do not change"}
    k = np.arange(1, n + 1)
    lam = 2 - 2 * np.cos(np.pi * k / (n + 1))
    d, x = dst(d, type=1, norm="ortho"), dst(x, type=1, norm="ortho", axis=0)
    dof = n - x.shape[1]

    def solve(mix, slow):
        """mix = share of the slow noise in the variance of a difference, 0 (white) to 1 (slow)."""
        var = (1 - mix) * lam + mix * slow
        cov = np.linalg.inv((x / var[:, None]).T @ x)
        beta = cov @ ((x / var[:, None]).T @ d)
        s2 = np.sum((d - x @ beta) ** 2 / var) / dof
        # restricted likelihood: the regressors do not eat the noise estimate
        nll = 0.5 * (dof * np.log(s2) + np.log(var).sum() - np.linalg.slogdet(cov)[1])
        return nll, beta, cov * s2, s2

    grid = np.concatenate([[0.0], np.logspace(-9, -0.5, 171), 1 - np.logspace(-0.2, -4, 39), [1.0]])
    fits = {}
    for name, slow in (("walk", 1.0), ("flicker", np.sqrt(lam))):
        scan = [solve(m, slow) for m in grid]
        nll = np.array([r[0] for r in scan])
        i = int(np.argmin(nll))
        lo, hi = np.log(max(grid[max(i - 1, 0)], 1e-10)), np.log(grid[min(i + 1, len(grid) - 1)])
        fine = minimize_scalar(
            lambda u, slow=slow: solve(np.exp(u), slow)[0], bounds=(lo, hi), method="bounded"
        )
        best = float(np.exp(fine.x)) if fine.fun < nll[i] else float(grid[i])
        scan.append(solve(best, slow))
        fits[name] = best, scan[-1], np.append(nll, scan[-1][0]), np.append(grid, best), scan
    kind = min(fits, key=lambda name: fits[name][1][0])
    best, (least, beta, cov, s2), nll = fits[kind][:3]
    err = np.sqrt(np.diag(cov))
    # largest slow noise within the 95 % likelihood contour, over the mix and the overall variance
    top = {}
    for name, (_, _, values, mixes, scan) in fits.items():
        room = 0.5 * Z95**2 - (values - least)
        var = (
            mixes * np.array([r[3] for r in scan]) * np.exp(2 * np.sqrt(np.maximum(room, 0) / dof))
        )
        top[name] = np.sqrt(np.max(var, where=room >= 0, initial=0.0))
    size = {"walk": 0.0, "flicker": 0.0} | {kind: np.sqrt(best * s2)}
    out |= {
        "ok": True,
        "slope": beta[0],
        "slope_err": err[0],
        "slope_seen": bool(abs(beta[0]) > 2 * err[0]),
        "slope_upper": abs(beta[0]) + Z95 * err[0],
        "white": np.sqrt((1 - best) * s2),
        "walk": size["walk"] / np.sqrt(dt),
        "walk_upper": top["walk"] / np.sqrt(dt),
        "flicker": size["flicker"],
        "flicker_upper": top["flicker"],
        "step_s": dt,
    }
    out[f"{kind}_seen"] = bool(nll[0] - least > 0.5 * Z95**2)
    if temperature is not None:
        out |= {"temp_coef": beta[1], "temp_coef_err": err[1]}
    return out


def _flicker_square(flicker, step_s, after_s, average=False):
    """Mean square difference of flicker noise between two points after_s apart, or averaged over all
    distances up to after_s. k steps apart: 4 / pi flicker^2 (1 + 1/3 + ... + 1/(2k - 1))."""
    if not flicker > 0:
        return 0.0
    steps = max(1, int(round(after_s / step_s)))
    total = np.cumsum(1 / (2 * np.arange(1, steps + 1) - 1))
    return 4 / np.pi * flicker**2 * (total.mean() if average else total[-1])


def expected_change(fit, after_s):
    """Rms change of the output `after_s` seconds after a calibration, from the fitted model."""
    slope = fit["slope"] if fit["slope_seen"] else 0.0
    walk = fit["walk"] if fit["walk_seen"] else 0.0
    flicker = fit["flicker"] if fit["flicker_seen"] else 0.0
    slow = walk**2 * after_s + _flicker_square(flicker, fit["step_s"], after_s)
    return np.sqrt((slope * after_s) ** 2 + slow)


def largest_change(fit, after_s):
    """95 % limit on the same change: slope and slow noise both at their limits, the slow noise the
    larger one of walk and flicker noise."""
    slow = fit["walk_upper"] ** 2 * after_s
    slow = max(slow, _flicker_square(fit["flicker_upper"], fit["step_s"], after_s))
    return np.sqrt((fit["slope_upper"] * after_s) ** 2 + slow)


def largest_rms(fit, within_s):
    """The same limit averaged over all times up to within_s after a calibration, as rms."""
    slow = fit["walk_upper"] ** 2 * within_s / 2
    slow = max(slow, _flicker_square(fit["flicker_upper"], fit["step_s"], within_s, average=True))
    return np.sqrt((fit["slope_upper"] * within_s) ** 2 / 3 + slow)


# model-free ---------------------------------------------------------------------------------------


def seen_change(t_s, y, within_s, shot=0.0):
    """Largest difference between two points at most within_s apart, shot noise removed.

    No model: a daily swing, a step or a new value at every point all count in full. The range that
    shot noise alone gives on average over that many points is taken out in quadrature: scatter
    above the shot noise stays in, and the result errs high by a few shot errors at most.
    """
    t_s, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    good = np.isfinite(t_s) & np.isfinite(y)
    t_s, y = t_s[good], y[good]
    if len(y) < 2:
        return np.nan
    n = min(len(y), int(round(within_s / np.median(np.diff(t_s)))) + 1)
    range_n = np.ptp(y) if n == len(y) else np.max(maximum_filter1d(y, n) - minimum_filter1d(y, n))
    alone = 2 * norm.ppf((n - 0.375) / (n + 0.25)) * shot
    return float(np.sqrt(max(range_n**2 - alone**2, 0.0)))


def change_rms(t_s, y, within_s, shot=0.0):
    """Rms difference between a point and the points up to within_s after it, shot noise removed.

    What a pulse height is off on average, in the time within_s after a calibration at any
    moment of the run. No model.
    """
    t_s, y = np.asarray(t_s, dtype=float), np.asarray(y, dtype=float)
    good = np.isfinite(t_s) & np.isfinite(y)
    t_s, y = t_s[good], y[good]
    if len(y) < 2:
        return np.nan
    most = min(len(y) - 1, max(1, int(round(within_s / np.median(np.diff(t_s))))))
    lags = np.unique(np.linspace(1, most, min(most, 500)).astype(int))
    square = np.mean([np.mean((y[k:] - y[:-k]) ** 2) for k in lags])
    return float(np.sqrt(max(square - 2 * shot**2, 0.0)))


def allan(y, dt_s):
    """Overlapping Allan deviation of averages of y: (tau_s, dev, low, high), 68 % interval.

    Half the mean square change between neighbouring averages of length tau. Degrees of freedom
    from NIST SP 1065 (white and random-walk forms); the smaller one is used, so the interval is
    not too narrow for either.
    """
    y = np.asarray(y, dtype=float)
    y = y[np.isfinite(y)]
    n = len(y)
    total = np.concatenate([[0.0], np.cumsum(y - y.mean())])
    big = n + 1
    rows = []
    m = 1
    while 3 * m <= n:
        mean = (total[m:] - total[:-m]) / m
        var = 0.5 * np.mean((mean[m:] - mean[:-m]) ** 2)
        white = (3 * (big - 1) / (2 * m) - 2 * (big - 2) / big) * 4 * m**2 / (4 * m**2 + 5)
        walk = (big - 2) / m * ((big - 1) ** 2 - 3 * m * (big - 1) + 4 * m**2) / (big - 3) ** 2
        edf = max(1.0, min(white, walk))
        low, high = (np.sqrt(var * edf / chi2.ppf(p, edf)) for p in (0.84, 0.16))
        rows.append((m * dt_s, np.sqrt(var), low, high))
        m *= 2
    return tuple(np.array(rows).T) if rows else (np.array([]),) * 4


# external log ----------------------------------------------------------------------------------------

_TO_LOG_AMPLITUDE = {
    "V": np.log,  # voltage or any amplitude
    "W": lambda p: 0.5 * np.log(p),  # power, linear
    "dBm": lambda p: p * np.log(10) / 20,
    "none": lambda v: v,
}


def _seconds(text):
    try:
        return float(text)
    except ValueError:
        return datetime.datetime.fromisoformat(text.replace("Z", "+00:00")).timestamp()


def read_log(path, unit="V", zero=0.0):
    """Log of a voltmeter or power meter: CSV of time, value and optionally temperature.

    Time is Unix seconds or ISO 8601 (local time unless it has an offset); lines that do not
    parse are skipped as headers. unit: "V", "W", "dBm" turn the value into the logarithm of the
    amplitude, "none" keeps it. zero: the reading with the output at gain 0 (V or W), taken off first.
    Returns (t_s, y, temperature or None).
    """
    rows = []
    with open(path, encoding="utf-8-sig", errors="replace") as fid:
        for line in fid:
            cells = [c.strip().strip('"') for c in line.replace(";", ",").split(",")]
            try:
                row = [_seconds(cells[0]), float(cells[1])]
            except (ValueError, IndexError):
                continue
            try:
                row.append(float(cells[2]))
            except (ValueError, IndexError):
                row.append(np.nan)
            rows.append(row)
    if len(rows) < 2:
        raise ValueError(f"{path}: fewer than two lines 'time, value'")
    t, v, temp = np.array(sorted(rows)).T
    if np.any(np.abs(v) > 1e30):
        raise ValueError(f"{path}: {np.sum(np.abs(v) > 1e30)} overload readings (9.9E37)")
    v = v - zero
    if unit in ("V", "W") and np.any(v <= 0):
        raise ValueError(f"{path}: a value <= 0 cannot be a {unit} amplitude; check unit and zero")
    return t, _TO_LOG_AMPLITUDE[unit](v), temp if np.isfinite(temp).any() else None


def analyze_log(path, unit="V", bin_s=60.0, zero=0.0, meter_noise=0.0):
    """Drift of one output held for hours (R.output_hold), from the log of a meter.

    The changes compare single readings, so an output that jitters from reading to reading shows it. The
    log cannot tell such jitter from the noise of the meter: meter_noise is the relative standard deviation
    of one reading of a steady level (a battery, a shorted input), and only that is taken out. The fit works on
    averages over bin_s seconds. zero: the reading with the output at gain 0; a level that sits on a
    common-mode voltage reads too steady without it.
    Returns t_s, y (averages of the logarithm of the amplitude), scatter (of a reading within bin_s, rms),
    shot (error of an average from that scatter), fit (fit_drift, with the temperature column if there is one)
    and changes (as in analyze: "rms_most" is the 95 % limit on the rms change within after_s of a
    calibration; none for a time that the readings do not cover). The drift of the meter is in all of them.
    """
    t, y, temperature = read_log(path, unit, zero)
    index = np.floor((t - t[0]) / bin_s).astype(int)
    columns = [t, y] if temperature is None else [t, y, temperature]
    used, count = np.unique(index, return_counts=True)
    means = [np.bincount(index, c)[used] / count for c in columns]
    many = count > 1
    var = np.bincount(index, (y - np.interp(index, used, means[1])) ** 2)[used]
    var = var[many] / (count - 1)[many]
    shot = float(np.sqrt(np.mean(var / count[many]))) if many.any() else 0.0
    scatter = float(np.sqrt(np.mean(var))) if many.any() else np.nan
    fit = fit_drift(means[0], means[1], *means[2:])
    out = {"t_s": means[0], "y": means[1], "shot": shot, "scatter": scatter, "fit": fit}
    return out | {"changes": _changes(fit, t, y, meter_noise)}


# a whole run --------------------------------------------------------------------------------------------


def ratios(d, i_freq, i_out, i_ref):
    """(t, amplitude ln ratio, phase rad, shot error of a point) of two outputs at one frequency.

    d["z"] has the axes (points, frequencies, outputs, readouts); the readouts are averaged.
    """
    z = np.asarray(d["z"])[:, i_freq]
    err = np.asarray(d["rel_err"])[:, i_freq]
    with np.errstate(divide="ignore", invalid="ignore"):
        q = np.log(np.abs(z[:, i_out] / z[:, i_ref])).mean(-1)
    turns = np.unwrap(np.angle(z[:, i_out] / z[:, i_ref]), axis=0).mean(-1)
    shot = np.sqrt((err[:, i_out] ** 2 + err[:, i_ref] ** 2).sum(-1)) / err.shape[-1]
    return np.asarray(d["t_s"])[:, i_freq], q, turns, shot


def analyze(d, log=None):
    """Drift of the output under test against each reference, and of the references themselves.

    Outputs are ordered [out_ch, *ref_chs]. log: optional (t_s, value, temperature) of read_log;
    only its temperature is used, analyze_log is for the value. Returns a list of dicts. The last ones
    ("amplitude alone", ref None) are the output without a reference, ADC and attenuator included.
    """
    results = []
    names = [int(g) for g in d["gens"]]
    pairs = [(0, k) for k in range(1, len(names))]
    pairs += [(k, 1) for k in range(2, len(names))]  # references against each other: control
    for i, f in enumerate(np.atleast_1d(d["freq_mhz"])):
        for a, b in [*pairs, (0, None)]:
            t, amp, phase, shot = ratios(d, i, a, a if b is None else b)
            kinds = (("amplitude", amp), ("phase", phase))
            if b is None:
                size = np.abs(np.asarray(d["z"])[:, i, 0])
                err = np.asarray(d["rel_err"])[:, i, 0]
                shot = np.sqrt((err**2).sum(-1)) / err.shape[-1]
                with np.errstate(divide="ignore"):
                    kinds = (("amplitude alone", np.log(size).mean(-1)),)
            temp = None
            if log is not None and log[2] is not None:
                temp = np.interp(t, log[0], log[2], left=np.nan, right=np.nan)
            for name, y in kinds:
                fit = fit_drift(t, y, temp)
                if not np.nanmean(shot) < MAX_SHOT:
                    fit |= {"ok": False, "error": "no usable signal on one of the two outputs"}
                ref = None if b is None else names[b]
                row = {"freq_mhz": float(f), "gen": names[a], "ref": ref, "quantity": name}
                row |= {"control": a > 0, "fit": fit, "t_s": t, "y": y}
                row["shot"] = float(np.sqrt(np.nanmean(shot**2)))
                row["allan"] = allan(y, float(np.median(np.diff(t))) if len(t) > 1 else 1.0)
                size = np.abs(np.asarray(d["z"])[:, i, [a, a if b is None else b]])
                row["level_dbfs"] = float(np.max(2 * db(np.median(size, axis=0) / ADC_FULL_SCALE)))
                row["changes"] = _changes(fit, t, y, row["shot"])
                results.append(row)
    return results


def _changes(fit, t, y, shot):
    """_change for every time of WINDOWS_S that the points cover, gaps not counted."""
    if not fit["ok"]:
        return []
    covered = min(t[-1] - t[0], len(t) * np.median(np.diff(t)))
    return [_change(fit, t, y, w, shot) for w in WINDOWS_S if w < 1.1 * covered]


def _change(fit, t, y, after, shot):
    """The change within a time `after` of a calibration: fitted, seen without a model, limits.

    rms and rms_most (the larger one of rms and the limit of the model): averaged over that time.
    seen and most: the largest change.
    """
    model, seen = largest_change(fit, after), seen_change(t, y, after, shot)
    rms = change_rms(t, y, after, shot)
    return {
        "after_s": after,
        "fitted": expected_change(fit, after),
        "model": model,
        "seen": seen,
        "rms": rms,
        "rms_most": max(rms, largest_rms(fit, after)),
        "most": max(model, seen),
    }
