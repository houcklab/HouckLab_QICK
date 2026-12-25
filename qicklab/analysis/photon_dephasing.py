"""Dispersive shift, photon number per drive power and residual dephasing from an echo with a weak
tone on the readout mode during its first half. docs/experiments/photon_dephasing.md

Conventions. The mode sits at f_g with the qubit in 0 and at f_e = f_g + chi2 with the qubit in 1
(chi2 = 2 chi, signed, in MHz); kappa is the full linewidth in MHz (energy decay rate 2 pi kappa).
The tone at f_d drives the mode to a_j = -i eps / (2 pi (kappa/2 + i (f_j - f_d))), and the qubit
coherence obeys d ln(rho_10)/dt = -i 2 pi chi2 a_e conj(a_g): the real part of a_e conj(a_g) moves
the qubit frequency, the imaginary part dephases. Photon numbers are quoted for a tone on resonance,
n_res = |eps|^2 / (pi kappa)^2, unless a detuning is named.
"""

import numpy as np
from scipy.optimize import least_squares

from qicklab.analysis.noise_spectrum import (
    WAIT_NO_VERDICT,
    calibrated_signal,
    fit_relaxation,
    mean_and_error,
    negative_rate,
    short_wait,
)

MIN_FREQS_FOR_KAPPA = 3  # tone frequencies needed to fit kappa and the mode center
MIN_SNR = 5.0  # of the readout contrast and of the echo without a tone
SEEN_SIGMA = 3.0
MISFIT = 2.0  # chi^2 per degree of freedom that gives a warning and wider errors
KAPPA_OFF = 0.1  # share by which the fitted kappa may differ from the given one without a warning


def thermal_dephasing_rate(n_th, chi2_mhz, kappa_mhz):
    """Dephasing rate (1/us) from n_th thermal photons, any chi2/kappa, times >> 1/kappa
    (Clerk and Utami, Phys. Rev. A 75, 042302 (2007))."""
    k, c = 2 * np.pi * np.asarray(kappa_mhz), 2 * np.pi * np.abs(chi2_mhz)
    return k / 2 * (np.sqrt((1 + 1j * c / k) ** 2 + 4j * c * n_th / k) - 1).real


def thermal_photons(rate_per_us, chi2_mhz, kappa_mhz):
    """The inverse of `thermal_dephasing_rate`: the photon number that explains a dephasing rate.

    For few photons this is rate (kappa^2 + chi2^2) / (2 pi kappa chi2^2)."""
    r = np.abs(chi2_mhz) / np.asarray(kappa_mhz)
    a = 1 + 2 * np.asarray(rate_per_us) / (2 * np.pi * np.asarray(kappa_mhz))
    return (a * np.sqrt(a**2 - 1 + r**2) / r - 1) / 2


def _pole(offset_mhz, kappa_mhz):
    return 2 * np.pi * (kappa_mhz / 2 + 1j * offset_mhz)


def photons(tone_mhz, mode_mhz, kappa_mhz):
    """Steady photon number at a tone frequency, relative to the tone on resonance."""
    return (np.pi * kappa_mhz) ** 2 / np.abs(_pole(mode_mhz - tone_mhz, kappa_mhz)) ** 2


def tone_exponent(tone_mhz, tau_us, center_mhz, chi2_mhz, kappa_mhz):
    """ln(echo with tone / echo without) for n_res = 1; it is proportional to n_res.

    The tone is in its steady state for the qubit in 0 when the first pi/2 pulse comes and ends
    with the pi pulse; both halves last tau_us. Included: the ring-up of the field that belongs to
    1, and the ring-down in the second half, where the two fields have changed places. Pulses are
    instants. The real part is -(dephasing), the imaginary part -(phase)."""
    lg = _pole(center_mhz - chi2_mhz / 2 - tone_mhz, kappa_mhz)
    le = _pole(center_mhz + chi2_mhz / 2 - tone_mhz, kappa_mhz)
    eps2 = (np.pi * kappa_mhz) ** 2
    gg, eg = eps2 / np.abs(lg) ** 2, eps2 / (le * np.conj(lg))  # |a_g|^2 and a_e conj(a_g)
    ring = np.exp(-le * tau_us)
    first = eg * tau_us + (gg - eg) * (1 - ring) / le
    decay = lg + np.conj(le)
    second = (eg + (gg - eg) * ring) * (1 - np.exp(-decay * tau_us)) / decay
    return -2j * np.pi * chi2_mhz * (first - second)


def _fit_tone(freqs, tau, gains, coh, err, center, kappa, free_kappa):
    """Joint fit of all complex coherences coh[f, g, t] with errors err (per quadrature).

    The echo without tone is a free complex number per (f, t), eliminated in closed form. Returns
    (parameters [center, chi2, kappa, n_res per gain^2], covariance, chi^2, dof, model, chi2 of the
    other sign if one fits nearly as well)."""
    top2 = np.max(gains) ** 2
    f, t = freqs[:, None, None], tau[None, None, :]

    def unpack(p):
        c, chi2, k, lognorm = p if free_kappa else (0.0, p[0], 0.0, p[1])
        return center + c * kappa, chi2 * kappa, kappa * np.exp(k), np.exp(lognorm) / top2

    def model(p):
        c, chi2, k, per_gain2 = unpack(p)
        m = np.exp(per_gain2 * gains[:, :, None] ** 2 * tone_exponent(f, t, c, chi2, k))
        w = 1 / err**2
        base = np.sum(w * np.conj(m) * coh, axis=1) / np.sum(w * np.abs(m) ** 2, axis=1)
        return m * base[:, None, :]

    def residual(p):
        r = ((model(p) - coh) / err).ravel()
        return np.concatenate([r.real, r.imag])

    found = []
    for chi2 in (-1.5, -0.5, 0.5, 1.5):
        for n_top in (0.003, 0.03, 0.3):
            p0 = [0.0, chi2, 0.0, np.log(n_top)] if free_kappa else [chi2, np.log(n_top)]
            lo, hi = ([-2, -10, -2, -20], [2, 10, 2, 5]) if free_kappa else ([-10, -20], [10, 5])
            sol = least_squares(residual, p0, bounds=(lo, hi), x_scale="jac", max_nfev=200)
            found += [sol] if np.isfinite(sol.cost) else []
    best = min(found, key=lambda sol: sol.cost)
    p = best.x
    near = [s for s in found if 2 * (s.cost - best.cost) < SEEN_SIGMA**2]
    other = [chi2 for chi2 in (float(unpack(s.x)[1]) for s in near) if chi2 * unpack(p)[1] < 0]
    jac = best.jac
    try:
        cov = np.linalg.inv(jac.T @ jac)
    except np.linalg.LinAlgError:
        cov = np.full((p.size, p.size), np.inf)
    values = np.array(unpack(p))
    # d(center, chi2, kappa, per_gain2) / dp
    if free_kappa:
        d = np.diag([kappa, kappa, values[2], values[3]])
    else:
        d = np.array([[0, 0], [kappa, 0], [0, 0], [0, values[3]]])
    dof = 2 * coh.size - 2 * freqs.size * tau.size - p.size
    return values, d @ cov @ d.T, 2 * best.cost, dof, model(p), other


def _average(fits):
    """Weighted mean of the decay rates of the programs."""
    w = np.array([f["rate_err"] for f in fits]) ** -2.0
    chi2, dof = (sum(f[k] for f in fits) for k in ("chi2", "dof"))
    ok = all(f["ok"] for f in fits)
    rate = float(np.sum(w * [f["rate"] for f in fits]) / np.sum(w)) if ok else np.nan
    return {"ok": ok and rate > 0, "rate": rate, "rate_err": float(np.sum(w) ** -0.5),
            "redchi2": chi2 / max(dof, 1)}  # fmt: skip


def analyze_photon_dephasing(record, center_mhz, kappa_mhz, read_freq_mhz, read_gain, seed=0):
    """Analyze one record: a dict with tone_freqs (F,), gains (F, G) with gains[:, 0] = 0,
    tau_us (T,), the sequences of a shot, seq_kind ("g", "e", "t1", "echo"), seq_gain (index into
    G), seq_time_us (tau of an echo, 2 tau of a T1 wait), seq_phase_deg between the pi/2 pulses, and
    shots, complex IQ (F, sequences, shots); relax_delay_us, compared with T1 when it is there.

    center_mhz and kappa_mhz (from chi_shift) are start values; both are fitted when the tone was
    played at three or more frequencies, and held when not. Never raises on bad data: `ok` is
    False with a `reason`, and the numbers are NaN."""
    freqs, tau = np.asarray(record["tone_freqs"], float), np.asarray(record["tau_us"], float)
    gains = np.asarray(record["gains"], float)
    out = {"ok": False, "reason": "", "warnings": "", "tau_us": tau}
    nan = float("nan")
    for key in ("chi2_mhz", "kappa_mhz", "center_mhz", "photons_per_gain2", "read_photons"):
        out[key] = out[key + "_err"] = nan
    for key in ("t1_us", "t2_echo_us", "residual_per_s"):
        out[key] = out[key + "_err"] = nan
    out.update(n_residual=nan, n_residual_err=nan, n_th_limit=nan, residual_limit_per_s=nan)
    out.update(redchi2=nan, chi2_resolved=False, residual_seen=False, wait_t1=nan)
    out["kappa_fitted"] = free_kappa = np.unique(freqs).size >= MIN_FREQS_FOR_KAPPA

    def failed(reason):
        out["reason"] = reason
        return out

    kind, phase = np.asarray(record["seq_kind"]).astype(str), np.asarray(record["seq_phase_deg"])
    shots = np.asarray(record["shots"])
    at_g, at_e = (int(np.flatnonzero(kind == k)[0]) for k in "ge")
    cal = calibrated_signal(shots[:, at_g], shots[:, at_e])
    out["contrast_snr"] = cal.snr
    if not cal.snr > MIN_SNR:
        return failed(f"no readout contrast between 0 and 1 ({cal.snr:.1f} sigma)")
    u, s = mean_and_error(cal.scale(shots))
    shape = (freqs.size, gains.shape[1], tau.size)
    coh, var = np.zeros(shape, complex), np.zeros(shape)
    which = np.abs(np.subtract.outer(np.asarray(record["seq_time_us"]), tau)).argmin(axis=1)
    for j in np.flatnonzero(kind == "echo"):
        at = (slice(None), int(record["seq_gain"][j]), which[j])
        coh[at] += np.exp(1j * np.radians(phase[j])) * u[:, j]
        var[at] += s[:, j] ** 2 / 2
    err = np.sqrt(var)
    out.update(coherence_re=coh.real, coherence_im=coh.imag, coherence_err=err)

    # the echo and T1 without a tone: the residual dephasing
    waits = np.flatnonzero((kind == "e") | (kind == "t1"))
    t1 = _average([
        fit_relaxation(record["seq_time_us"][waits], u[k, waits], s[k, waits],
                       (u[k, at_g], s[k, at_g]))
        for k in range(freqs.size)
    ])  # fmt: skip
    base, base_err = coh[:, 0], err[:, 0]
    base = (base * np.exp(-1j * np.angle(np.sum(base, axis=1, keepdims=True)))).real
    out.update(echo_no_tone=base, echo_no_tone_err=base_err)
    if not np.max(base / base_err) > MIN_SNR:
        return failed("no echo left without a tone: shorten the times or check the pulses")
    decay = _average([fit_relaxation(2 * tau, base[k], base_err[k]) for k in range(freqs.size)])
    warn = []
    if t1["ok"] and decay["ok"]:
        g_phi = decay["rate"] - t1["rate"] / 2
        g_phi_err = float(np.hypot(decay["rate_err"], t1["rate_err"] / 2))
        for key, fit in (("t1_us", t1), ("t2_echo_us", decay)):
            out[key], out[key + "_err"] = 1 / fit["rate"], fit["rate_err"] / fit["rate"] ** 2
        out.update(residual_per_s=1e6 * g_phi, residual_per_s_err=1e6 * g_phi_err)
        out["residual_seen"] = bool(g_phi > SEEN_SIGMA * g_phi_err)
        out["residual_limit_per_s"] = 1e6 * (max(g_phi, 0) + 1.645 * g_phi_err)
        if "relax_delay_us" in record:
            plain = (kind == "echo") & (np.asarray(record["seq_gain"]) == 0)

            def echo(v, err):
                """Of one program, without a tone: (total time, signal, error)."""
                c = np.array([np.sum((np.exp(1j * np.radians(phase)) * v)[plain & (which == i)])
                              for i in range(tau.size)])  # fmt: skip
                e = [np.sqrt(np.sum(err[plain & (which == i)] ** 2) / 2) for i in range(tau.size)]
                return 2 * tau, (c * np.exp(-1j * np.angle(np.sum(c)))).real, np.array(e)

            out["wait_t1"], text = short_wait(
                kind, np.asarray(record["seq_time_us"]), u, s, float(record["relax_delay_us"]), echo
            )
            warn += [text] if text else []
        if out["wait_t1"] < WAIT_NO_VERDICT:
            out.update(residual_seen=False, residual_limit_per_s=nan)
        warn += negative_rate(g_phi, g_phi_err)
        if decay["redchi2"] > 3:
            warn.append("the echo without a tone is not a single exponential")
    else:
        warn.append("T1 or the echo without a tone does not decay within the times used")

    if gains.shape[1] < 2 or not np.max(gains) > 0:
        return failed("no tone gain above zero")
    ratio = np.abs(coh[:, 1:] - coh[:, :1]) / np.hypot(err[:, 1:], err[:, :1])
    if not np.sum(ratio**2) > 2 * ratio.size + SEEN_SIGMA * np.sqrt(4 * ratio.size):
        return failed("the tone changes nothing: raise tone_gains (and check its frequency)")
    p, cov, chi2, dof, model, other = _fit_tone(
        freqs, tau, gains, coh, err, center_mhz, kappa_mhz, free_kappa
    )
    out["redchi2"] = chi2 / max(dof, 1)
    if out["redchi2"] > MISFIT:
        cov = cov * out["redchi2"]
    out.update(model_re=model.real, model_im=model.imag)
    p_err = np.sqrt(np.diag(cov))
    if not np.all(np.isfinite(p_err)) or p_err[1] > 0.5 * abs(p[1]) or p_err[3] > 0.5 * p[3]:
        return failed(
            "chi2 and the photon number are not separated by these data: add tone frequencies, "
            "or change tone_gains so that the longest echo loses about 1/2 to 2/3"
        )
    if other:
        return failed(
            f"2chi = {p[1]:.3f} and {other[0]:.3f} MHz fit alike: play three tone frequencies (the default)"
        )
    names = ("center_mhz", "chi2_mhz", "kappa_mhz", "photons_per_gain2")
    for name, value, e in zip(names, p, p_err):
        out[name], out[name + "_err"] = float(value), float(e)
    out["chi2_resolved"] = bool(abs(p[1]) > SEEN_SIGMA * p_err[1])

    draws = np.random.default_rng(seed).multivariate_normal(p, cov, 4000)
    draws = draws[(draws[:, 2] > 0) & (draws[:, 3] > 0) & (draws[:, 1] * p[1] > 0)]

    def read_photons(q):
        lines = [photons(read_freq_mhz, q[..., 0] + s * q[..., 1] / 2, q[..., 2]) for s in (-1, 1)]
        return q[..., 3] * read_gain**2 * np.mean(lines, axis=0)

    out["read_photons"] = float(read_photons(p))
    out["read_photons_err"] = float(np.std(read_photons(draws)))
    out["tone_photons"] = p[3] * gains**2 * photons(freqs, p[0] - p[1] / 2, p[2])[:, None]
    if np.isfinite(out["residual_limit_per_s"]):
        z = np.random.default_rng(seed + 1).normal(size=len(draws))
        n = thermal_photons(max(g_phi, 0) + g_phi_err * z, draws[:, 1], draws[:, 2])
        out["n_th_limit"] = float(np.quantile(np.nan_to_num(n), 0.95))
        out["n_residual"] = float(thermal_photons(g_phi, p[1], p[2]))
        out["n_residual_err"] = float(np.std(np.nan_to_num(n)))
    if out["redchi2"] > MISFIT:
        warn.append(
            f"the joint fit misses the data (chi^2 per degree of freedom {out['redchi2']:.1f}): "
            "a second mode, a gain that is not weak, or a line that changes with frequency; the "
            "errors are widened by its square root"
        )
    if out["kappa_fitted"] and abs(p[2] - kappa_mhz) > max(
        SEEN_SIGMA * p_err[2], KAPPA_OFF * kappa_mhz
    ):
        warn.append(
            f"the fitted kappa {p[2]:.3g} MHz is not the given {kappa_mhz:.3g} MHz: one of the two "
            "is wrong, or the line is not equally strong at all tone frequencies, and 2chi is then "
            "off as well"
        )
    if 2 * np.pi * p[2] * np.min(tau) < 4:
        warn.append("the shortest time is below 4 photon lifetimes: some are left at the readout")
    out.update(ok=True, warnings="; ".join(warn))
    return out
