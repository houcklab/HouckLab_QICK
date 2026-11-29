"""Burst trace of the live-rate monitor: the switching around a flagged burst.

docs/experiments/undriven_single_shot.md#burst-trace. When the live-rate monitor
(qicklab.analysis.live_rate_monitor) flags a burst it re-reads the raw undriven shots from
before to after it and draws one figure:

- the slow (parity) state decoded per rep across the burst: the Viterbi path of the parity x
  blob HMM of qicklab.analysis.live_rate, its rate set per rep to the local rate measured
  below, so the quiet stretch is decoded at the quiet rate and the burst at its own;
- the switching rate in a sliding window centred on each point (each window one HMM segment),
  with the calibrated rate and the burst threshold;
- two zooms of equal length, just before and inside the burst, with the single shots.

burst_trace() is numpy only; draw_burst_trace() draws on a figure it is given (the monitor
chooses the matplotlib backend before pyplot is imported). Nothing here feeds the saved rates.
"""

import numpy as np

from qicklab.analysis.live_link import clock
from qicklab.analysis.live_rate import _emission, bin_loglik, grid_matrices, ml_rate, stationary

# record around a burst: at least `pre_ms` before (and the burst's length, up to PRE_MAX_S),
# at least `post_ms` after (and half its length, up to POST_MAX_S), at most `max_s` in all
PRE_MAX_S, POST_MAX_S = 1.0, 0.5
_C_STATE, _C_AVG, _C_DOT = "#1f3a5f", "#e39b4f", "#a8a8a8"
_C_BURST, _C_RATE, _C_ZOOM = "#c0392b", "#0b4f9c", "#5b6770"


def project(rows, model):
    """Undriven reads (n, 2) on the model's axis, in units of its blob sigma (live_rate's z)."""
    rows = np.asarray(rows, dtype=float)
    c, ax = model["center"], model["axis"]
    proj = (rows[:, 0] - c[0]) * ax[0] + (rows[:, 1] - c[1]) * ax[1]
    return (proj - model["mid"]) / model["sigma"]


def state_levels(model):
    """Mean projection of each slow state: the blob means weighted by its blob occupancy."""
    mu = np.asarray(model["mu"], dtype=float)
    return np.array([float(stationary(np.asarray(Qs, dtype=float)) @ mu) for Qs in model["Q"]])


def trace_span(rep_a, rep_b, dt_s, pre_ms=300.0, post_ms=150.0, max_s=3.0):
    """(first rep, end rep) of the record to show around a burst [rep_a, rep_b)."""
    dur = (rep_b - rep_a) * dt_s
    pre = max(pre_ms * 1e-3, min(dur, PRE_MAX_S))
    post = max(post_ms * 1e-3, min(0.5 * dur, POST_MAX_S))
    a0 = rep_a - int(round(pre / dt_s))
    b0 = min(rep_b + int(round(post / dt_s)), a0 + int(round(max_s / dt_s)))
    return a0, b0


def viterbi_slow_state(z, model, P, gidx):
    """Slow state (n,) of the most likely joint path, with the per-rep matrix P[gidx[k]] for
    the step into rep k (P: (G, 4, 4) grid matrices, gidx: (n,) grid indices)."""
    n = z.size
    logB = np.log(_emission(z, model["mu"], model["sig"]))
    logP = np.log(np.asarray(P) + 1e-300)
    back = np.zeros((n, 4), np.int8)
    d = np.log(stationary(P[gidx[0]]) + 1e-300) + logB[0]
    cols = np.arange(4)
    for k in range(1, n):
        cand = d[:, None] + logP[gidx[k]]
        b = np.argmax(cand, 0)
        back[k] = b
        d = cand[b, cols] + logB[k]
        d -= d.max()
    path = np.empty(n, np.int8)
    path[-1] = int(np.argmax(d))
    for k in range(n - 1, 0, -1):
        path[k - 1] = back[k, path[k]]
    return path // 2


def _span_rate(z, model, P, p0, rates, nb):
    """ML rate (rate, lo, hi) of z cut into independent nb-rep bins; NaN when z < one bin."""
    k = z.size // nb
    if k < 1:
        return (np.nan, np.nan, np.nan)
    ll = bin_loglik(z[: k * nb].reshape(k, nb), model, P, p0).sum(0)
    return tuple(float(v) for v in ml_rate(ll, rates))


def sliding_rate(z, model, P, p0, rates_hz, w, step):
    """ML rate of every w-rep window of z, stepped by `step` reps, each window one HMM segment.

    Returns (centres (M,) in reps, rate (M, 3) as ml_rate's (rate, lo, hi), curves (M, G)).
    """
    starts = np.arange(0, z.size - w + 1, step)
    if starts.size == 0:
        return np.zeros(0), np.zeros((0, 3)), np.zeros((0, len(rates_hz)))
    ll = np.vstack(
        [
            bin_loglik(z[s[:, None] + np.arange(w)], model, P, p0)
            for s in np.array_split(starts, max(1, int(starts.size * w) // 400_000))
        ]
    )
    return starts + 0.5 * w, np.column_stack(ml_rate(ll, rates_hz)), ll


def burst_trace(
    rows,
    model,
    dt_s,
    rep0,
    rep_a,
    rep_b,
    *,
    rates_hz,
    P=None,
    p0=None,
    rate_windows_ms=(20.0, 100.0),
    rate_step_ms=4.0,
    zoom_ms=None,
    burst_factor=4.0,
    bin_ms=10.0,
):
    """The decoded switching of reps rep0 .. rep0 + len(rows) around a burst [rep_a, rep_b).

    rows: (n, 2) undriven I, Q; model: a live_rate model dict (center, axis, mid, sigma, Q, mu,
    sig, g01_hz, g10_hz, rate_hz); P / p0: its grid matrices on rates_hz (computed if None).
    The sliding rate is computed for each of rate_windows_ms (stepped by rate_step_ms, or a
    tenth of the window if longer); the shortest window sets the rate at which each rep is
    decoded. A longer one would decode a burst shorter than it at the quiet rate: a stretch
    switching faster than the shots resolve then shows as one quiet state. Times are ms from
    rep_a. Returns a dict (keys at the end).
    """
    rows = np.asarray(rows, dtype=float)
    rates = np.asarray(rates_hz, dtype=float)
    n = rows.shape[0]
    if P is None or p0 is None:
        P, p0 = grid_matrices(model, rates, dt_s)
    z = project(rows, model)
    a_rel, b_rel = int(rep_a - rep0), int(rep_b - rep0)
    a_rel, b_rel = min(max(a_rel, 0), n), min(max(b_rel, 0), n)
    to_ms = dt_s * 1e3

    # sliding rates, every window centred on its point
    rate_traces = []
    for k, win_ms in enumerate(sorted(rate_windows_ms)):
        w = int(min(max(8, round(win_ms * 1e-3 / dt_s)), n))
        if k and w >= n:
            continue  # a longer window than the record: nothing to slide
        step = max(1, int(round(max(rate_step_ms, 0.1 * win_ms) * 1e-3 / dt_s)))
        centers, rate, ll = sliding_rate(z, model, P, p0, rates, w, step)
        rate_traces.append(dict(window_ms=w * to_ms, t_ms=(centers - a_rel) * to_ms, rate=rate))
        if k == 0:
            fast_c, fast_r = centers, rate  # the zoom inside the burst sits at its peak
            decode = (w, step, centers, ll)
    # decode at the local rate: each rep takes the ML grid rate of the nearest shortest window
    w, step, centers, ll = decode
    nearest = np.clip(np.round((np.arange(n) - 0.5 * w) / step).astype(int), 0, centers.size - 1)
    state = viterbi_slow_state(z, model, P, np.argmax(ll, 1)[nearest])

    # zooms of equal length: just before the burst, and around its fastest window inside it
    g = float(model["g01_hz"]) + float(model["g10_hz"])
    if zoom_ms is None:
        zoom_ms = float(np.clip(20.0e3 / max(g, 1.0), 10.0, 50.0))  # ~10 switches when quiet
    zr = max(8, min(int(round(zoom_ms * 1e-3 / dt_s)), n // 2))
    inside = (fast_c >= a_rel) & (fast_c < max(b_rel, a_rel + 1))
    c = fast_c[inside][np.argmax(fast_r[inside, 0])] if inside.any() else 0.5 * (a_rel + b_rel)
    zd = int(round(c - 0.5 * zr))
    if b_rel - a_rel >= zr:  # a burst longer than the zoom holds all of it
        zd = min(max(zd, a_rel), b_rel - zr)
    spans = (
        ("before", max(0, a_rel - zr), max(zr, a_rel)),
        ("during", int(np.clip(zd, 0, n - zr)), 0),
    )
    zooms = []
    for name, za, zb in spans:
        zb = zb or za + zr
        zb = min(zb, n)
        seg = z[za:zb]
        r = ml_rate(bin_loglik(seg[None], model, P, p0)[0], rates) if seg.size > 8 else None
        zooms.append(
            dict(
                name=name,
                a=int(za),
                b=int(zb),
                n_switches=int(np.count_nonzero(np.diff(state[za:zb]))),
                rate=tuple(float(v) for v in r) if r is not None else (np.nan,) * 3,
            )
        )

    nb = max(4, int(round(bin_ms * 1e-3 / dt_s)))
    amp = np.hypot(rows[:, 0], rows[:, 1])
    amp_before = float(np.mean(amp[:a_rel])) if a_rel else np.nan
    k_avg = max(3, int(round(0.25 / max(g, 1.0) / dt_s)))  # a quarter of the correlation time
    smooth = np.convolve(z, np.ones(k_avg) / k_avg, mode="same")
    return dict(
        t_ms=(np.arange(n) - a_rel) * to_ms,
        z=z.astype(np.float32),
        smooth=smooth.astype(np.float32),
        smooth_reps=k_avg,
        state=state,
        levels=state_levels(model),
        mu=np.asarray(model["mu"], dtype=float),
        sig=np.asarray(model["sig"], dtype=float),
        rate_traces=rate_traces,
        decode_window_ms=w * to_ms,
        grid_hz=(float(rates[0]), float(rates[-1])),
        burst_ms=(0.0, (b_rel - a_rel) * to_ms),
        model_rate_hz=float(model["rate_hz"]),
        threshold_hz=burst_factor * float(model["rate_hz"]),
        burst_factor=float(burst_factor),
        zoom_ms=zr * to_ms,
        zooms=zooms,
        rate_before=_span_rate(z[:a_rel], model, P, p0, rates, nb),
        rate_during=_span_rate(z[a_rel:b_rel], model, P, p0, rates, nb),
        p_high=(
            float(np.mean(z[:a_rel] > 0)) if a_rel else np.nan,
            float(np.mean(z[a_rel:b_rel] > 0)) if b_rel > a_rel else np.nan,
        ),
        amp_ratio=(
            float(np.mean(amp[a_rel:b_rel]) / amp_before)
            if b_rel > a_rel and amp_before > 0
            else np.nan
        ),
        dt_s=float(dt_s),
        rep0=int(rep0),
        rep_a=int(rep_a),
        rep_b=int(rep_b),
    )


def trace_summary(tr):
    """JSON-able numbers of a burst_trace() result (for the log and the npz)."""
    (zb, zd) = tr["zooms"]
    rb, rd = tr["rate_before"][0], tr["rate_during"][0]
    return dict(
        rate_before_hz=rb,
        rate_during_hz=rd,
        rate_ratio=rd / rb if rb > 0 else np.nan,
        zoom_ms=tr["zoom_ms"],
        switches_before=zb["n_switches"],
        switches_during=zd["n_switches"],
        p_high_before=tr["p_high"][0],
        p_high_during=tr["p_high"][1],
        amp_ratio=tr["amp_ratio"],
    )


def fmt_hz(r):
    if not np.isfinite(r):
        return "-"
    return f"{r / 1e3:.1f} kHz" if r >= 1e3 else f"{r:.0f} Hz"


def fmt_rate(r, lo, hi, grid_hz):
    """'601 Hz (426-848 Hz)', or '>= 20.0 kHz (top of the rate grid)' at a grid edge."""
    if np.isfinite(lo) and np.isfinite(hi):
        return f"{fmt_hz(r)} ({fmt_hz(lo)} - {fmt_hz(hi)})"
    if np.isfinite(r) and r >= 0.999 * grid_hz[1]:
        return f">= {fmt_hz(r)} (top of the rate grid)"
    if np.isfinite(r) and r <= 1.001 * grid_hz[0]:
        return f"<= {fmt_hz(r)} (bottom of the rate grid)"
    return fmt_hz(r)


def describe(tr, burst, *, label="", qubit=None, wall=None, model_index=None, bin_ms=10.0):
    """(title, subtitle, footer) of a burst trace; burst: the monitor's burst dict."""
    dur = (tr["rep_b"] - tr["rep_a"]) * tr["dt_s"] * 1e3
    rb, rd = tr["rate_before"][0], tr["rate_during"][0]
    title = "Burst" + (f" at {clock(wall, ms=True)}" if wall is not None else "")
    title += (f"   Q{qubit}" if qubit is not None else "") + (f"   {label}" if label else "")
    win = int(burst.get("window_bins") or 0) * bin_ms
    sub = (
        f"flagged {dur:.0f} ms, LLR {burst.get('peak_llr', np.nan):.1f}"
        + (f" (rate >= {tr['burst_factor']:g}x over {win:.0f} ms)" if win else "")
        + f"   |   rate {fmt_hz(rb)} before -> {fmt_hz(rd)} during"
        + (f" ({rd / rb:.1f}x)" if rb > 0 and np.isfinite(rd) else "")
        + f"   |   calibrated {fmt_hz(tr['model_rate_hz'])}"
        + (f" (model {model_index})" if model_index is not None else "")
    )
    if burst.get("suspect"):
        sub += "   |   SUSPECT: overlaps a model mismatch"
    pb, pd = tr["p_high"]
    foot = (
        f"P(high blob) {pb:.2f} before, {pd:.2f} during   |IQ| during / before "
        f"{tr['amp_ratio']:.3f}   (a step in either points to a charge jump or a readout "
        "change, not a burst)   rep "
        f"{tr['rep_a']:,} - {tr['rep_b']:,}"
    )
    return title, sub, foot


# ---------------------------------------------------------------- figure
def _steps(t, state, levels):
    """Change points of a state path as (x, y) for a steps-post line."""
    idx = np.r_[0, np.flatnonzero(np.diff(state)) + 1]
    x = np.r_[t[idx], t[-1]]
    y = levels[np.r_[state[idx], state[-1]]]
    return x, y


def draw_burst_trace(fig, tr, title="", subtitle="", footer=""):
    """Draw a burst_trace() result on `fig` (cleared first): state and rate across the burst,
    then the before / during zooms."""
    fig.clf()
    outer = fig.add_gridspec(
        2, 1, height_ratios=[2.2, 1.35], left=0.065, right=0.96, top=0.875, bottom=0.075,
        hspace=0.2,
    )  # fmt: skip
    top = outer[0].subgridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.06)
    bottom = outer[1].subgridspec(1, 2, wspace=0.08)
    ax_s = fig.add_subplot(top[0])
    ax_r = fig.add_subplot(top[1], sharex=ax_s)
    ax_z = [fig.add_subplot(bottom[0])]
    ax_z.append(fig.add_subplot(bottom[1], sharey=ax_z[0]))
    t, lev = tr["t_ms"], tr["levels"]
    mu, sig = tr["mu"], tr["sig"]
    ylim = (float(mu[0] - 2.5 * sig[0]), float(mu[1] + 2.5 * sig[1]))
    b0, b1 = tr["burst_ms"]
    b1 = max(b1, b0 + 1e-3)
    labels = ("A", "B")

    # -- state across the burst
    stride = max(1, t.size // 20_000)
    ax_s.plot(t[::stride], tr["smooth"][::stride], color=_C_AVG, lw=0.6, alpha=0.8, rasterized=True)
    ax_s.plot(*_steps(t, tr["state"], lev), drawstyle="steps-post", color=_C_STATE, lw=0.9)
    for ax in (ax_s, ax_r):
        ax.axvspan(b0, b1, color=_C_BURST, alpha=0.12, lw=0)
    for zm, lab in zip(tr["zooms"], labels):
        za, zb = t[zm["a"]], t[zm["b"] - 1]
        ax_s.axvspan(za, zb, ymin=0.9, ymax=1.0, color=_C_ZOOM, alpha=0.6, lw=0)
        ax_s.text(
            0.5 * (za + zb),
            0.95,
            lab,
            transform=ax_s.get_xaxis_transform(),
            ha="center",
            va="center",
            fontsize=8.5,
            weight="bold",
            color="white",
        )
    for y, txt in zip(lev, ("low", "high")):
        ax_s.axhline(y, color=_C_STATE, lw=0.5, ls=(0, (2, 3)), alpha=0.6)
        ax_s.text(1.004, y, txt, transform=ax_s.get_yaxis_transform(), va="center", fontsize=8.5)
    ax_s.set_ylim(*ylim)
    ax_s.set_xlim(t[0], t[-1])
    ax_s.set_ylabel("projection (σ)")
    ax_s.set_title(
        "dark: slow state decoded per rep (HMM at the local "
        f"{tr['decode_window_ms']:.0f} ms rate)   orange: "
        f"{tr['smooth_reps']}-shot moving average   red: flagged burst   A, B: zooms below",
        fontsize=8.5,
        loc="left",
        color="0.3",
    )
    ax_s.tick_params(labelbottom=False)

    # -- rate across the burst
    for k, rt in enumerate(tr["rate_traces"]):
        x, rate = rt["t_ms"], rt["rate"]
        lab = f"{rt['window_ms']:.0f} ms window"
        if k == 0:
            ax_r.fill_between(x, rate[:, 1], rate[:, 2], color=_C_RATE, alpha=0.13, lw=0)
            ax_r.plot(x, rate[:, 0], color="#6f9fd8", lw=1.0, label=lab + " (+-1 sigma)")
        else:
            ax_r.plot(x, rate[:, 0], color=_C_RATE, lw=2.0, label=lab)
    ax_r.axhline(tr["model_rate_hz"], color="0.35", ls="--", lw=1.0, label="calibrated")
    ax_r.axhline(
        tr["threshold_hz"],
        color=_C_BURST,
        ls=":",
        lw=1.3,
        label=f"burst hypothesis ({tr['burst_factor']:g}x)",
    )
    ax_r.set_yscale("log")
    vals = np.concatenate([rt["rate"][:, 0] for rt in tr["rate_traces"]] or [np.zeros(0)])
    vals = vals[np.isfinite(vals) & (vals > 0)]
    lo = min(tr["model_rate_hz"] / 2, np.min(vals) if vals.size else np.inf)
    hi = max(tr["threshold_hz"] * 2, np.max(vals) if vals.size else 0.0)
    ax_r.set_ylim(max(lo * 0.8, 5.0), min(hi * 1.6, 1e5))
    ax_r.set_ylabel("switching rate (Hz)")
    ax_r.set_xlabel("time from the burst start (ms)")
    ax_r.grid(True, which="both", alpha=0.25)
    ax_r.legend(loc="upper left", fontsize=8, ncol=4, framealpha=0.85)

    # -- zooms, same length, in the same time frame as above
    for ax, zm, lab in zip(ax_z, tr["zooms"], labels):
        sl = slice(zm["a"], zm["b"])
        tz = t[sl]
        ax.plot(tz, tr["z"][sl], "o", ms=2.0, mfc=_C_DOT, mec="none", alpha=0.7, rasterized=True)
        ax.plot(tz, tr["smooth"][sl], color=_C_AVG, lw=1.1)
        ax.plot(*_steps(tz, tr["state"][sl], lev), drawstyle="steps-post", color=_C_STATE, lw=1.6)
        for y in lev:
            ax.axhline(y, color=_C_STATE, lw=0.5, ls=(0, (2, 3)), alpha=0.6)
        if b1 > tz[0] and b0 < tz[-1]:  # the part of the burst inside this zoom
            ax.axvspan(max(b0, tz[0]), min(b1, tz[-1]), color=_C_BURST, alpha=0.1, lw=0)
        ax.set_xlim(tz[0], tz[0] + tr["zoom_ms"])
        ax.set_ylim(*ylim)
        ax.set_xlabel("time from the burst start (ms)")
        where = "just before the burst" if zm["name"] == "before" else "inside the burst"
        nsw = zm["n_switches"]
        ax.set_title(
            f"{lab}  {where}: {nsw} switch{'' if nsw == 1 else 'es'} in {tr['zoom_ms']:.0f} ms, rate "
            + fmt_rate(*zm["rate"], tr["grid_hz"]),
            fontsize=9.5,
            loc="left",
        )
    ax_z[0].set_ylabel("projection (σ)")
    ax_z[1].tick_params(labelleft=False)

    fig.text(0.065, 0.958, title, fontsize=12.5, weight="bold", va="center")
    fig.text(0.065, 0.922, subtitle, fontsize=9.5, va="center", color="0.25")
    fig.text(0.065, 0.018, footer, fontsize=8, va="center", color="0.4")
    return fig
