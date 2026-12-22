"""Showcase telegraph trace: readout-dropout gate, point score, window and the figure.

Used by UndrivenSingleShot.display() and ModifiedRamsey.display() to save a `_trace.png` per
acquisition (docs/experiments/undriven_single_shot.md#outputs,
docs/experiments/modified_ramsey.md#outputs). Nothing here feeds the saved rates.

The gate removes a periodic readout-gain dropout (2026-11-04: a ~2 Hz square wave that scales
the IQ signal by ~0.53 for ~40% of each cycle while the noise stays put). It bins |IQ| in ~1 ms
bins, looks for a Welch line in `band_hz`, refines the frequency by the folded variance, splits
the phase bins in two by 2-means on their mean IQ, and keeps the half with the larger spread,
minus one edge bin on each side. Without a line every shot is kept.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager, patheffects
from matplotlib.colors import LinearSegmentedColormap
from scipy.signal import welch

from qicklab.analysis.mixture import fit_two_gaussians

N_PHASE = 40


def readout_dropout_gate(
    i_shots, q_shots, t_us, band_hz=(1.5, 2.5), line_ratio_min=30.0, n_phase=N_PHASE
):
    """Keep mask that drops the low-gain phase of a periodic readout dropout.

    Returns dict(keep, modulated, f0_hz, line_ratio, kept_fraction, dt_us). `keep` is all True
    when no line stands `line_ratio_min` above the 0.3-20 Hz median of the |IQ| spectrum or the
    record is too short (< 4 periods of the band's low edge).
    """
    i = np.asarray(i_shots, dtype=float).ravel()
    q = np.asarray(q_shots, dtype=float).ravel()
    t = np.asarray(t_us, dtype=float).ravel()
    n = i.size
    out = dict(
        keep=np.ones(n, bool),
        modulated=False,
        f0_hz=np.nan,
        line_ratio=np.nan,
        kept_fraction=1.0,
        dt_us=np.nan,
    )
    if n < 16:
        return out
    dt = float(np.median(np.diff(t[: min(n, 1000)])))
    out["dt_us"] = dt
    if not dt > 0:
        return out
    nb = max(1, int(round(1000.0 / dt)))  # ~1 ms bins
    nbin = n // nb
    fs = 1e6 / (dt * nb)
    if nbin * nb * dt * 1e-6 < 4.0 / band_hz[0] or nbin < 64:
        return out
    amp = np.hypot(i, q)[: nbin * nb].reshape(nbin, nb).mean(1)
    fr, p = welch(amp - amp.mean(), fs=fs, nperseg=min(nbin, int(fs * 16)))
    band = (fr > band_hz[0]) & (fr < band_hz[1])
    ref = (fr > 0.3) & (fr < 20)
    if not band.any() or not ref.any():
        return out
    f0 = float(fr[band][np.argmax(p[band])])
    floor = float(np.median(p[ref]))
    ratio = float(p[band].max() / floor) if floor > 0 else np.inf
    out["line_ratio"] = ratio

    # refine the line frequency on the binned series: maximise the folded variance
    tb = t[: nbin * nb].reshape(nbin, nb).mean(1)
    best_var, best_f = -1.0, f0
    df = 2 * (fr[1] - fr[0]) if fr.size > 1 else 0.04
    for ff in np.linspace(f0 - df, f0 + df, 161):
        bb = np.minimum(((tb * 1e-6 * ff) % 1.0 * n_phase).astype(int), n_phase - 1)
        mm = np.bincount(bb, amp, n_phase) / np.maximum(np.bincount(bb, None, n_phase), 1)
        if mm.var() > best_var:
            best_var, best_f = mm.var(), ff
    out["f0_hz"] = float(best_f)

    b = np.minimum(((t * 1e-6 * best_f) % 1.0 * n_phase).astype(int), n_phase - 1)
    cnt = np.maximum(np.bincount(b, None, n_phase), 1)
    pts = np.c_[np.bincount(b, i, n_phase) / cnt, np.bincount(b, q, n_phase) / cnt]
    # 2-means on the per-phase mean IQ (two gain levels)
    ca, cb = pts[np.argmin(pts[:, 0])], pts[np.argmax(pts[:, 0])]
    lab = np.zeros(n_phase, bool)
    for _ in range(20):
        lab = np.linalg.norm(pts - ca, axis=1) > np.linalg.norm(pts - cb, axis=1)
        if lab.all() or (~lab).all():
            break
        ca, cb = pts[~lab].mean(0), pts[lab].mean(0)
    if lab.all() or (~lab).all():
        return out
    step = float(np.linalg.norm(ca - cb))
    noise = float(np.sqrt(np.var(i) + np.var(q)))
    if not (ratio > line_ratio_min and step > 6 * noise / np.sqrt(cnt.min())):
        return out

    # full-gain half: the larger IQ spread (signal separation scales with gain, noise does not)
    def spread(bins):
        sel = np.isin(b, bins)
        return np.var(i[sel]) + np.var(q[sel])

    half_a, half_b = np.where(~lab)[0], np.where(lab)[0]
    good = half_b if spread(half_b) > spread(half_a) else half_a
    gs = set(good.tolist())
    core = [j for j in good if (j - 1) % n_phase in gs and (j + 1) % n_phase in gs]
    keep = np.isin(b, core)
    out.update(keep=keep, modulated=True, kept_fraction=float(keep.mean()))
    return out


def fit_two_blobs_1d(x):
    """Two-blob description of a projection: (means, sigmas, weights) sorted by mean, or None.

    When one Gaussian describes x (BIC, fit_two_gaussians) both blobs are that Gaussian and the
    weights are (1, 0), so the separation reads 0. None: too few samples or zero spread.
    """
    fit = fit_two_gaussians(x)
    if fit is None:
        return None
    if fit["two_blobs"]:
        return fit["means"], fit["sigmas"], fit["weights"]
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    return np.full(2, np.mean(x)), np.full(2, np.std(x)), np.array([1.0, 0.0])


def trace_point_quality(i_shots, q_shots, t_us, max_shots=1_000_000, **gate_kw):
    """Gate, re-fit the IQ axis on the kept shots and score the point for a showcase trace.

    Uses the first `max_shots` shots. score = separation_sigma * 4 * w0 * w1 (separation in
    units of the mean blob sigma, as analyze_undriven_cloud; weighted by population balance);
    both are 0 when one Gaussian describes the projection.
    Returns a dict with the arrays the figure needs (i, q, t_us, keep, center, axis, z) and the
    scalars (separation_sigma, weights, means_z, sigmas_z, score, gate diagnostics);
    z = (projection - proj_mid) / proj_sigma, the projection measured from `center` along `axis`.
    """
    i = np.asarray(i_shots, dtype=float).ravel()[:max_shots]
    q = np.asarray(q_shots, dtype=float).ravel()[:max_shots]
    t = np.asarray(t_us, dtype=float).ravel()[:max_shots]
    gate = readout_dropout_gate(i, q, t, **gate_kw)
    keep = gate["keep"]
    out = dict(
        gate,
        i=i,
        q=q,
        t_us=t,
        n_used=int(i.size),
        score=0.0,
        separation_sigma=np.nan,
        weights=np.array([np.nan, np.nan]),
        means_z=np.array([np.nan, np.nan]),
        sigmas_z=np.array([np.nan, np.nan]),
        center=np.array([np.nan, np.nan]),
        axis=np.array([np.nan, np.nan]),
        z=np.full(i.size, np.nan),
    )
    if keep.sum() < 20:
        return out
    ik, qk = i[keep], q[keep]
    center = np.array([np.median(ik), np.median(qk)])
    ev, evec = np.linalg.eigh(np.cov(np.vstack([ik, qk])))
    axis = evec[:, int(np.argmax(ev))]
    if axis[0] < 0:
        axis = -axis
    proj = (i - center[0]) * axis[0] + (q - center[1]) * axis[1]
    out.update(center=center, axis=axis)
    fit = fit_two_blobs_1d(proj[keep])
    if fit is None:
        return out
    mu, sd, w = fit
    sig = float(np.mean(sd))
    if not sig > 0:
        return out
    sep = float(abs(mu[1] - mu[0]) / sig)
    mid = 0.5 * (mu[0] + mu[1])
    out.update(
        z=(proj - mid) / sig,
        means_z=(mu - mid) / sig,
        sigmas_z=sd / sig,
        weights=w,
        separation_sigma=sep,
        score=float(sep * 4 * w[0] * w[1]),
        proj_mid=float(mid),
        proj_sigma=sig,
    )
    return out


def _hysteresis_states(x, thr):
    s = np.empty(x.size, np.int8)
    cur = 1 if x.size and x[0] > 0 else 0
    for j, v in enumerate(x):
        if cur == 0 and v > thr:
            cur = 1
        elif cur == 1 and v < -thr:
            cur = 0
        s[j] = cur
    return s


def pick_trace_window(
    t_us,
    z,
    keep,
    separation_sigma,
    window_ms=20.0,
    smooth_us=250.0,
    target_switches=8,
    fit_levels=False,
):
    """Choose a `window_ms` stretch of kept, gap-free shots that shows the telegraph well.

    z is the projection in units of the blob sigma with the blobs at +-separation/2. Windows step
    by ~1 ms; each is scored 4 f (1 - f) exp(-((n - target) / 4)^2), f the occupancy of the upper
    state and n the number of switches of a hysteresis-thresholded `smooth_us` moving average.
    The hysteresis is +-0.35 of the half gap between two levels, centred between them: the blob
    means, or with `fit_levels` the two-Gaussian means of the moving average itself (a Modified
    Ramsey record, whose average hops between two mixtures of g and e, not between the blobs).
    Returns dict(start, n_shots, smooth_shots, smoothed, levels, levels_separation) with start
    None if no window fits; levels_separation is the level gap over the mean level width (NaN
    when the levels are the blob means, which they stay when the average shows one level).
    """
    t = np.asarray(t_us, dtype=float)
    z = np.asarray(z, dtype=float)
    keep = np.asarray(keep, bool)
    dt = float(np.median(np.diff(t[: min(t.size, 1000)]))) if t.size > 1 else np.nan
    out = dict(
        start=None,
        n_shots=0,
        smooth_shots=1,
        smoothed=z,
        levels=(-separation_sigma / 2, separation_sigma / 2),
        levels_separation=np.nan,
    )
    if not dt > 0 or not np.isfinite(separation_sigma):
        return out
    w = int(round(window_ms * 1000.0 / dt))
    k = max(1, int(round(smooth_us / dt)))
    zf = np.where(np.isfinite(z), z, 0.0)
    zs = np.convolve(zf, np.ones(k) / k, mode="same")
    out.update(n_shots=w, smooth_shots=k, smoothed=zs)
    if fit_levels:
        # one sample per averaging length: neighbors share shots, and the one- vs two-level
        # test counts its samples as independent
        fit = fit_two_gaussians((zs[keep][k:-k] if keep.sum() > 2 * k + 20 else zs[keep])[::k])
        if fit is not None and fit["two_blobs"]:
            lo, hi = fit["means"]
            out.update(
                levels=(float(lo), float(hi)),
                levels_separation=float((hi - lo) / np.mean(fit["sigmas"])),
            )
    if w < 2 or z.size <= w:
        return out
    lo, hi = out["levels"]
    states = _hysteresis_states(zs - 0.5 * (lo + hi), 0.35 * (hi - lo) / 2)
    best, best_score = None, -1.0
    for s0 in range(0, z.size - w, max(1, int(round(1000.0 / dt)))):
        if not keep[s0 : s0 + w].all() or (t[s0 + w - 1] - t[s0]) > 1.05 * window_ms * 1000.0:
            continue
        seg = states[s0 : s0 + w]
        f = float(seg.mean())
        n_sw = int(np.count_nonzero(np.diff(seg)))
        score = 4 * f * (1 - f) * np.exp(-(((n_sw - target_switches) / 4.0) ** 2))
        if score > best_score:
            best, best_score = s0, score
    out["start"] = best
    return out


# ------------------------------------------------------------------ the figure (slide width)
_C_TEXT, _C_SEC, _C_LIGHT = "#3F3F3F", "#6E6E6E", "#9A9A9A"
_C_ORANGE, _C_BROWN, _C_SLATE, _C_PEACH = "#D78835", "#B05E37", "#3D6B9E", "#F8E6D0"


def _trace_rc():
    """rcParams of the trace figure; Libre Franklin when installed, matplotlib's default otherwise."""
    rc = {
        "text.color": _C_TEXT,
        "axes.labelcolor": _C_TEXT,
        "xtick.color": _C_TEXT,
        "ytick.color": _C_TEXT,
        "axes.edgecolor": _C_SEC,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
        "axes.labelsize": 16,
        "axes.formatter.useoffset": False,
    }
    if "Libre Franklin" in {f.name for f in font_manager.fontManager.ttflist}:
        rc.update(
            {
                "font.family": "Libre Franklin",
                "mathtext.fontset": "custom",
                "mathtext.rm": "Libre Franklin",
                "mathtext.it": "Libre Franklin:italic",
                "mathtext.bf": "Libre Franklin:semibold",
                "mathtext.fallback": "stixsans",
            }
        )
    return rc


def plot_trace_figure(quality, window, path, title, subtitle, footer, levels=None):
    """IQ histogram | `window` of the gated record | projection histogram, saved to `path`.

    `quality` is a trace_point_quality() result, `window` a pick_trace_window() result.
    `levels` (z values) are drawn as dotted orange lines on the record panel: the two levels
    of the moving average, for a record whose average does not sit on the blobs.
    """
    i, q, t, keep, z = quality["i"], quality["q"], quality["t_us"], quality["keep"], quality["z"]
    center, axis = quality["center"], quality["axis"]
    zlo, zhi = quality["means_z"]
    sd, w = quality["sigmas_z"], quality["weights"]
    s0, n_win, k = window["start"], window["n_shots"], window["smooth_shots"]
    sig_iq, mid_iq = quality["proj_sigma"], quality["proj_mid"]
    cmap = LinearSegmentedColormap.from_list(
        "trace", ["#FFFFFF", _C_PEACH, _C_ORANGE, _C_BROWN, "#4A2A14"]
    )
    ylim = (zlo - 3.6, zhi + 3.6)

    with plt.rc_context(_trace_rc()):
        fig = plt.figure(figsize=(13.333, 5.0))

        a1 = fig.add_axes([0.08, 0.2, 0.215, 0.575])
        ik, qk = i[keep] - center[0], q[keep] - center[1]
        half = max(
            np.percentile(np.abs(np.r_[ik, qk]), 99.7), abs(mid_iq) + (abs(zlo) + 3.6) * sig_iq
        )
        h, _, _ = np.histogram2d(ik, qk, bins=140, range=[[-half, half], [-half, half]])
        a1.imshow(
            h.T,
            origin="lower",
            extent=[-half, half, -half, half],
            cmap=cmap,
            vmin=0,
            vmax=max(np.percentile(h[h > 0], 99), 1) if np.any(h > 0) else 1,
            interpolation="nearest",
            rasterized=True,
        )
        for m_z, col in ((zlo, _C_SLATE), (zhi, _C_BROWN)):
            m = mid_iq + m_z * sig_iq  # blob mean on the axis, measured from center
            a1.plot(m * axis[0], m * axis[1], "o", ms=9, mfc=col, mec="white", mew=1.8)
        a1.set_xlabel(r"$I - I_0$ (a.u.)")
        a1.set_ylabel(r"$Q - Q_0$ (a.u.)", labelpad=2)
        a1.set_title("IQ, gated shots", fontsize=15, color=_C_SEC, pad=8)
        a1.set_aspect("equal")
        a1.locator_params(nbins=4)

        a2 = fig.add_axes([0.375, 0.2, 0.455, 0.575])
        sl = slice(s0, s0 + n_win)
        tt = (t[sl] - t[s0]) * 1e-3
        a2.axhline(zlo, color=_C_SLATE, ls=(0, (5, 4)), lw=1.4)
        a2.axhline(zhi, color=_C_BROWN, ls=(0, (5, 4)), lw=1.4)
        for lev in levels if levels is not None else ():
            a2.axhline(lev, color=_C_ORANGE, ls=(0, (1.5, 2.5)), lw=1.6, alpha=0.9)
        a2.plot(tt, z[sl], "o", ms=3.2, mfc=_C_LIGHT, mec="none", alpha=0.75, rasterized=True)
        a2.plot(
            tt,
            window["smoothed"][sl],
            color=_C_ORANGE,
            lw=2.2,
            path_effects=[
                patheffects.Stroke(linewidth=5, foreground="white"),
                patheffects.Normal(),
            ],
        )
        win_ms = float(n_win * np.median(np.diff(t[sl])) * 1e-3) if n_win > 1 else 1.0
        a2.set_xlim(0, round(win_ms))
        a2.set_xticks(np.arange(0, round(win_ms) + 0.1, 5 if round(win_ms) >= 10 else 1))
        a2.set_ylim(*ylim)
        a2.set_xlabel("time (ms)")
        a2.set_ylabel(r"projection ($\sigma$)")
        a2.set_title(
            f"{round(win_ms)} ms of the record",
            fontsize=15,
            color=_C_SEC,
            pad=8,
        )

        a3 = fig.add_axes([0.85, 0.2, 0.13, 0.575], sharey=a2)
        hb = np.linspace(*ylim, 121)
        hh, _ = np.histogram(z[keep], hb, density=True)
        a3.fill_betweenx(0.5 * (hb[1:] + hb[:-1]), 0, hh, color=_C_PEACH, step="mid", lw=0)
        yy = np.linspace(*ylim, 600)
        tot = np.zeros_like(yy)
        for m_z, s_z, w_, col in zip((zlo, zhi), sd, w, (_C_SLATE, _C_BROWN)):
            g = w_ * np.exp(-0.5 * ((yy - m_z) / s_z) ** 2) / (s_z * np.sqrt(2 * np.pi))
            tot += g
            a3.plot(g, yy, color=col, lw=2.0)
        a3.plot(tot, yy, color=_C_TEXT, lw=1.0, ls=(0, (2, 2)))
        xmax = max(hh.max(), tot.max()) * 1.15
        a3.set_xlim(0, xmax)
        for m_z, w_, off, col in ((zlo, w[0], -2.3, _C_SLATE), (zhi, w[1], 2.3, _C_BROWN)):
            a3.text(
                xmax * 0.5,
                m_z + off,
                f"P = {w_:.2f}",
                ha="center",
                va="center",
                fontsize=14,
                color=_C_TEXT,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=col, lw=1.4),
            )
        a3.set_xticks([])
        a3.set_xlabel("shots", labelpad=10)
        plt.setp(a3.get_yticklabels(), visible=False)
        a3.set_title("histogram", fontsize=15, color=_C_SEC, pad=8)

        footer = f"grey: single shots, orange: {k}-shot moving average  ·  " + footer
        texts = (
            fig.text(0.045, 0.945, title, fontsize=20, fontweight="semibold", va="center"),
            fig.text(0.045, 0.875, subtitle, fontsize=15, color=_C_SEC, va="center"),
            fig.text(0.045, 0.03, footer, fontsize=11, color=_C_LIGHT, va="center"),
        )
        # shrink a header line that would run off the right edge (wider fallback fonts)
        renderer = fig.canvas.get_renderer()
        for txt in texts:
            while txt.get_fontsize() > 9:
                right = txt.get_window_extent(renderer).x1 / (fig.dpi * fig.get_figwidth())
                if right <= 0.985:
                    break
                txt.set_fontsize(txt.get_fontsize() - 0.5)
        fig.savefig(path, dpi=300)
        plt.close(fig)
