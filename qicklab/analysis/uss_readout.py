"""Readout quality of one undriven single-shot record: the parity-blob separation and its parts.

`score_uss_point` is the number the undriven readout optimizer maximizes
(qicklab.experiments.undriven_readout_optimize, docs/experiments/undriven_readout_optimize.md):
the two-blob separation in units of the mean blob sigma after the readout-dropout gate, the same
number the charge tracking and the trace figure use (telegraph_trace.trace_point_quality). Next
to it come the pieces that tell a signal loss from a noise gain (blob spacing and blob width in
IQ units, the across-axis noise floor), a block standard error, and `slow_fraction`, which tells
a parity split (ms dwell) from a qubit |g>/|e> split (T1 ~0.2 ms) without a pi pulse.
`backaction_ok` screens a readout setting against the reference readout: same occupation, same
slow correlation, resolved blobs. `parity_rate` and `rate_change` compare the switching rates
themselves, for the longer records that confirm a recommendation.
"""

import numpy as np

from qicklab.analysis.live_rate import fit_parity_blob_hmm
from qicklab.analysis.mixture import RESOLVED_SIGMA
from qicklab.analysis.telegraph_trace import fit_two_blobs_1d, trace_point_quality

# slow_fraction lag: long against the qubit's thermal |e> excursions (T1 ~0.2 ms on nucell, so
# their correlation is ~e^-2.5 here) and short against the parity dwell (~3 ms at ~350 Hz).
PARITY_LAG_US = 500.0
# Below this slow_fraction the blob split is mostly qubit-like (a parity split at <= ~1 kHz
# gives >= 0.4 at the 500 us lag, a pure |g>/|e> split ~0.1).
PARITY_LIKE_MIN = 0.35
# Below this slow_signal a charge sweep shows no slow process to park by: white noise alone gives
# ~1 / sqrt(shots), a balanced parity pair 1 sigma apart ~0.2.
SLOW_SIGNAL_MIN = 0.05
# A parity-like reference whose slow_fraction falls below this fraction of its best since the park has
# lost its parity split (the offset charge moved), whatever its separation reads (parity_split_lost).
PARITY_LOST_RATIO = 0.5
# Contiguous blocks of the record fitted on their own for the separation's standard error.
N_BLOCKS = 4
# Back-action screen of a readout setting against the reference readout at the same charge park
# (backaction_ok; docs/experiments/undriven_readout_optimize.md#back-action-screen). A setting
# that moves the minority-blob weight (the parity occupation) by more than BACKACTION_W_MINOR_TOL,
# or whose slow fraction falls below BACKACTION_SLOW_RATIO_MIN of the reference's (faster
# switching, or more readout-induced |e>), measures a different process than the reference does.
# Statistical scatter of w_minor is ~0.03 at 20k shots and ~0.015 at 100k (350 Hz telegraph).
BACKACTION_W_MINOR_TOL = 0.10
BACKACTION_SLOW_RATIO_MIN = 2.0 / 3.0
# The blob weights mean something only for resolved blobs: below ~2 sigma the fitted weight and
# separation trade off against each other, so such a point cannot pass the screen.
BACKACTION_MIN_SEP_SIGMA = RESOLVED_SIGMA
# The screen above passes any rate increase below ~400 Hz. The confirmation therefore compares the
# fitted switching rates (parity_rate): new / reference must lie within 1/RATE_RATIO_MAX to
# RATE_RATIO_MAX, and be known to RATE_RATIO_ERR_MAX (half of that margin). 1.3 is a choice, not a
# fitted level; the ratio's standard error is 1 to 8 % at 1M shots (recorded and simulated). A
# reference above RATE_MAX_HZ shows the fast blob flips of thermal |e> (T1 ~0.2 ms), not parity:
# Qcage Q2 of 2026-11-24 read 2.6 kHz at a slow fraction of 0.05.
RATE_RATIO_MAX = 1.3
RATE_RATIO_ERR_MAX = 0.15
RATE_MAX_HZ = 1000.0
# parity_rate fits N_BLOCKS blocks spread over the record, each of a tenth of it and at least this
# many shots (or all there are): 40 % of a record of 1M shots or more, so a longer one gives a
# smaller error
RATE_BLOCK_SHOTS = 100_000
_RATE_SEGMENT = 500  # shots per independent HMM segment

# the float entries of score_uss_point's dict, in a fixed order (the optimizer's map names)
POINT_SCALARS = (
    "sep_sigma",
    "sep_err",
    "balance",
    "score",
    "w_minor",
    "spacing_iq",
    "blob_sigma_iq",
    "across_sigma_iq",
    "center_i",
    "center_q",
    "slow_fraction",
    "kept_fraction",
)
# the entries of parity_rate's dict
RATE_SCALARS = ("rate_hz", "rate_err_hz", "rate_lo_hz", "rate_hi_hz")


def slow_fraction(z, keep, dt_us, lag_us=PARITY_LAG_US):
    """Autocovariance of the projection at `lag_us` over that at one shot, kept shot pairs only.

    White readout noise drops out of both (it is uncorrelated from shot to shot), so this is the
    share of the blob split that survives `lag_us`: ~exp(-2 Gamma lag) for a parity telegraph
    (~0.7 at Gamma 350 Hz and 500 us), ~exp(-lag / T1) for a qubit |g>/|e> split. NaN when the
    record shows no correlated variance (C(1 shot) below 2 % of the variance) or is too short.
    """
    z = np.asarray(z, dtype=float)
    keep = np.asarray(keep, dtype=bool) & np.isfinite(z)
    if not (dt_us > 0) or keep.sum() < 100:
        return np.nan
    lag = max(2, int(round(lag_us / dt_us)))
    if z.size <= 4 * lag:
        return np.nan
    x = np.where(keep, z - z[keep].mean(), 0.0)
    var = float(np.mean(x[keep] ** 2))

    def autocov(k):
        both = keep[:-k] & keep[k:]
        return float(np.sum(x[:-k] * x[k:]) / both.sum()) if both.any() else np.nan

    c1 = autocov(1)
    if not (var > 0 and c1 > 0.02 * var):
        return np.nan
    return autocov(lag) / c1


def slow_signal(i, q, keep, dt_us, lag_us=PARITY_LAG_US):
    """Covariance of the IQ point with itself `lag_us` later (I and Q added, kept shot pairs only), over
    its variance from shot to shot, which is mostly readout noise. NaN for a short record.

    Every process that lasts longer than the lag adds to it on its own, whatever direction it moves the
    point in: a parity pair d blob sigma apart about d^2 w0 w1 exp(-2 Gamma lag), the thermal |e> cloud
    the same amount at every charge bias. slow_fraction is a ratio of the two and cannot tell them apart.
    """
    keep = np.asarray(keep, dtype=bool)
    if not (dt_us > 0) or keep.sum() < 100:
        return np.nan
    lag = max(2, int(round(lag_us / dt_us)))
    if keep.size <= 4 * lag:
        return np.nan
    slow = noise = 0.0
    for x in (np.asarray(i, dtype=float), np.asarray(q, dtype=float)):
        x = np.where(keep, x - x[keep].mean(), 0.0)

        def autocov(k, x=x):
            return np.sum(x[:-k] * x[k:]) / max(np.count_nonzero(keep[:-k] & keep[k:]), 1)

        slow += autocov(lag)
        noise += np.mean(x[keep] ** 2) - autocov(1)
    return float(slow / noise) if noise > 0 else np.nan


def park_index(scores, slow_signals):
    """Index of the charge bias to park at, from each bias's score (separation x balance, nan: 0) and
    slow_signal: the largest slow signal among the biases that show two blobs (score > 0). A score of 0
    at that index means that no bias does.

    Every bias has the qubit's thermal |e> cloud, and where the parity splitting vanishes it is the only
    second blob: a few percent several sigma out can outscore the parity pair, and with a T1 near the
    lag its slow_fraction is as large. But it adds the same slow signal at every bias, so the bias with
    the largest one has the largest parity splitting. Where no bias has any (SLOW_SIGNAL_MIN: switching
    much faster than the lag) the score alone decides.
    """
    score = np.nan_to_num(np.asarray(scores, dtype=float))
    slow = np.where(score > 0, np.nan_to_num(np.asarray(slow_signals, dtype=float)), 0.0)
    return int(np.argmax(slow if slow.max() > SLOW_SIGNAL_MIN else score))


def block_separation_error(z, keep, n_blocks=N_BLOCKS):
    """Standard error of the two-blob separation from `n_blocks` contiguous blocks of the kept
    shots (each fitted on its own); NaN when fewer than two blocks resolve two blobs (a block reads
    0 when one Gaussian describes it, which is no estimate of the separation). It includes the drift
    of the separation within the record, which a per-fit error would not."""
    zk = np.asarray(z, dtype=float)[np.asarray(keep, dtype=bool)]
    seps = []
    for block in np.array_split(zk, n_blocks):
        fit = fit_two_blobs_1d(block)
        if fit is None:
            continue
        mu, sd, _ = fit
        sig = float(np.mean(sd))
        if sig > 0 and mu[1] > mu[0]:
            seps.append((mu[1] - mu[0]) / sig)
    if len(seps) < 2:
        return np.nan
    return float(np.std(seps, ddof=1) / np.sqrt(len(seps)))


def score_uss_point(i_shots, q_shots, t_us, n_blocks=N_BLOCKS, lag_us=PARITY_LAG_US):
    """Readout quality of one undriven record (all shots used); never raises.

    Returns a dict of floats (NaN where undefined): sep_sigma (gated two-blob separation in mean
    blob sigma, trace_point_quality's; 0 when one Gaussian describes the cloud), sep_err (block standard error), balance (4 w0 w1), score
    (sep_sigma x balance, the charge-tracking score), w_minor (smaller blob weight), spacing_iq
    and blob_sigma_iq (blob spacing and mean blob width along the blob axis, IQ units),
    across_sigma_iq (spread across the axis: the noise floor), center_i / center_q (median IQ of
    the kept shots), slow_fraction (see slow_fraction), kept_fraction (readout-dropout gate),
    modulated (bool: the gate found the dropout line) and, outside POINT_SCALARS, slow_signal (what a
    charge scan parks by).
    """
    out = {k: np.nan for k in (*POINT_SCALARS, "slow_signal")}
    out["modulated"] = False
    try:
        i = np.asarray(i_shots, dtype=float).ravel()
        q = np.asarray(q_shots, dtype=float).ravel()
        t = np.asarray(t_us, dtype=float).ravel()
        qual = trace_point_quality(i, q, t, max_shots=max(i.size, 1))
        keep = qual["keep"]
        out["kept_fraction"] = float(qual["kept_fraction"])
        out["modulated"] = bool(qual["modulated"])
        if np.all(np.isfinite(qual["center"])):
            out["center_i"], out["center_q"] = (float(v) for v in qual["center"])
            axis = qual["axis"]
            across = (i[keep] - qual["center"][0]) * -axis[1] + (
                q[keep] - qual["center"][1]
            ) * axis[0]
            out["across_sigma_iq"] = float(np.std(across))
        sep = float(qual["separation_sigma"])
        if not np.isfinite(sep):
            return out
        w = np.asarray(qual["weights"], dtype=float)
        out.update(
            sep_sigma=sep,
            balance=float(4 * w[0] * w[1]),
            score=float(qual["score"]),
            w_minor=float(w.min()),
            blob_sigma_iq=float(qual["proj_sigma"]),
            spacing_iq=float(sep * qual["proj_sigma"]),
        )
        dt = float(np.median(np.diff(t[: min(t.size, 1000)]))) if t.size > 1 else np.nan
        out["slow_fraction"] = slow_fraction(qual["z"], keep, dt, lag_us)
        out["slow_signal"] = slow_signal(i, q, keep, dt, lag_us)
        out["sep_err"] = block_separation_error(qual["z"], keep, n_blocks)
    except Exception as err:  # one bad point must not end a long scan
        print(f"[score_uss_point] scoring failed ({err!r}); point left NaN")
    return out


def backaction_ok(
    w_minor,
    slow_frac,
    ref_w_minor,
    ref_slow_frac,
    sep_sigma=None,
    w_tol=BACKACTION_W_MINOR_TOL,
    slow_ratio_min=BACKACTION_SLOW_RATIO_MIN,
    min_sep_sigma=BACKACTION_MIN_SEP_SIGMA,
):
    """True where a readout setting leaves the parity statistics as the reference readout sees
    them: |w_minor - ref_w_minor| <= w_tol and slow_frac >= slow_ratio_min x ref_slow_frac, and
    (with sep_sigma) the point's blobs resolved, sep_sigma >= min_sep_sigma.

    All arguments broadcast (the reference values interpolated to each point's time within its
    park). False where any of them is NaN: a point that cannot be compared does not pass.
    The reference is the readout the USS runs use now, so this asks "does the new setting change
    what the rate measurement sees", not "is the reference itself free of back-action".
    """
    w = np.asarray(w_minor, dtype=float)
    s = np.asarray(slow_frac, dtype=float)
    rw = np.asarray(ref_w_minor, dtype=float)
    rs = np.asarray(ref_slow_frac, dtype=float)
    with np.errstate(invalid="ignore"):
        ok = (np.abs(w - rw) <= w_tol) & (s >= slow_ratio_min * rs)
        if sep_sigma is not None:
            ok &= np.asarray(sep_sigma, dtype=float) >= min_sep_sigma
    return ok


def parity_rate(i_shots, q_shots, dt_us, n_blocks=N_BLOCKS, block_shots=None):
    """Parity switching rate of one undriven record, for comparing two readouts; never raises.

    The parity x blob HMM of the live-rate monitor (live_rate.fit_parity_blob_hmm): a slow parity
    state and, within each, fast blob flips (thermal |e>), so |e> excursions are not counted as
    parity switches as a plain two-state HMM would. Fitted on its own in each of `n_blocks` equal
    stretches of the record (at most `block_shots` shots of each; None: a tenth of the record, at
    least RATE_BLOCK_SHOTS), on segments without a readout dropout. Returns floats, NaN when the record shows one blob, is too short or a block's fit
    fails: rate_hz (mean over the blocks of (gamma01 + gamma10) / 2), rate_err_hz (its standard
    error, from the scatter of the blocks) and rate_lo_hz / rate_hi_hz (the slower and the faster
    direction; which parity state is which is not known across readouts).
    """
    out = dict.fromkeys(RATE_SCALARS, np.nan)
    try:
        i = np.asarray(i_shots, dtype=float).ravel()
        q = np.asarray(q_shots, dtype=float).ravel()
        if block_shots is None:
            block_shots = max(RATE_BLOCK_SHOTS, i.size // 10)
        qual = trace_point_quality(i, q, np.arange(i.size) * dt_us, max_shots=max(i.size, 1))
        if not qual["separation_sigma"] > 0:
            return out
        n_seg = i.size // _RATE_SEGMENT
        cut = n_seg * _RATE_SEGMENT
        z = qual["z"][:cut].reshape(n_seg, _RATE_SEGMENT)
        kept = qual["keep"][:cut].reshape(n_seg, _RATE_SEGMENT).all(axis=1)
        rates = []
        for block in np.array_split(np.arange(n_seg), n_blocks):
            segments = block[kept[block]][: max(1, int(block_shots) // _RATE_SEGMENT)]
            with np.errstate(over="ignore", divide="ignore", invalid="ignore"):  # HMMFit.step
                fit = fit_parity_blob_hmm(  # drops an extrapolation that overshoots
                    z[segments],
                    dt_us * 1e-6,
                    mu=qual["means_z"],
                    sig=qual["sigmas_z"],
                    seg=_RATE_SEGMENT,
                )
            rates.append(sorted((fit["g01_hz"], fit["g10_hz"])))
        lo, hi = np.mean(rates, axis=0)
        mean = np.mean(rates, axis=1)
        out.update(
            rate_hz=float(np.mean(mean)),
            rate_err_hz=float(np.std(mean, ddof=1) / np.sqrt(len(mean))),
            rate_lo_hz=float(lo),
            rate_hi_hz=float(hi),
        )
    except Exception as err:  # the confirmation's records must be saved whatever the fit does
        print(f"[parity_rate] no switching rate ({err!r})")
    return out


def rate_change(new, ref, ratio_max=RATE_RATIO_MAX, err_max=RATE_RATIO_ERR_MAX):
    """Compare the switching rate of a readout with the reference's: (ratio, its error, verdict).

    `new`: the parity_rate dicts of the records at the new readout (averaged: around a reference
    record a linear drift cancels; their error is at least what their difference implies), `ref`: the
    reference's. verdict: "same" (1 / ratio_max <= ratio
    <= ratio_max), "changed", or "unknown" when a rate is missing, the reference's is no parity
    rate (> RATE_MAX_HZ) or the ratio is not known to err_max: a rate that cannot be compared does
    not pass.
    """
    rates = [r["rate_hz"] for r in new]
    rate = np.mean(rates)
    err = np.sqrt(np.sum(np.square([r["rate_err_hz"] for r in new]))) / len(new)
    if len(new) > 1:
        err = max(err, np.std(rates, ddof=1) / np.sqrt(len(new)))
    if not (np.isfinite(rate) and ref["rate_hz"] > 0 and rate > 0):
        return np.nan, np.nan, "unknown"
    ratio = float(rate / ref["rate_hz"])
    ratio_err = float(ratio * np.hypot(err / rate, ref["rate_err_hz"] / ref["rate_hz"]))
    if ref["rate_hz"] > RATE_MAX_HZ or not ratio_err <= err_max * ratio:
        return ratio, ratio_err, "unknown"
    return ratio, ratio_err, "same" if 1 / ratio_max <= ratio <= ratio_max else "changed"


def interpolate_reference(t, segment, ref_t, ref_value, ref_segment):
    """The reference value at each point's time, linear between the references of the point's
    own segment (held flat outside them); NaN for a point whose segment has no finite reference.

    A segment is the stretch between two charge parks: the reference jumps at a re-park, so it
    must not be interpolated across one.
    """
    t = np.asarray(t, dtype=float)
    segment = np.asarray(segment)
    ref_t = np.asarray(ref_t, dtype=float)
    ref_value = np.asarray(ref_value, dtype=float)
    ref_segment = np.asarray(ref_segment)
    out = np.full(t.shape, np.nan)
    for s in np.unique(segment):
        sel = (ref_segment == s) & np.isfinite(ref_value) & np.isfinite(ref_t)
        if not sel.any():
            continue
        order = np.argsort(ref_t[sel])
        pts = segment == s
        out[pts] = np.interp(t[pts], ref_t[sel][order], ref_value[sel][order])
    return out


def parity_split_lost(slow_frac, best_slow_frac):
    """True where a reference that was parity-like (best_slow_frac >= PARITY_LIKE_MIN) no longer is:
    its slow_fraction is nan or below PARITY_LOST_RATIO of that best.

    The separation does not show it when the thermal |e> cloud lies further out than the parity
    pair: at a parity node the fit reads the |e> cloud, a larger separation than before.
    """
    slow, best = np.asarray(slow_frac, dtype=float), np.asarray(best_slow_frac, dtype=float)
    with np.errstate(invalid="ignore"):
        return (best >= PARITY_LIKE_MIN) & ~(slow >= PARITY_LOST_RATIO * best)


def interpolate_reference_separation(t, segment, ref_t, ref_sep, ref_segment, ref_slow_frac):
    """interpolate_reference of the reference separations, NaN for a point next to a reference that
    showed one blob (separation 0) or lost its parity split (parity_split_lost, against the best of
    its segment): the offset charge may have moved between them, so a ratio to an interpolated value
    would be arbitrary."""
    ref_sep, slow = np.asarray(ref_sep, dtype=float), np.asarray(ref_slow_frac, dtype=float)
    ref_segment = np.asarray(ref_segment)
    ref = interpolate_reference(t, segment, ref_t, ref_sep, ref_segment)
    bad = ref_sep == 0
    for s in np.unique(ref_segment):
        sel = ref_segment == s
        bad[sel] |= parity_split_lost(slow[sel], np.max(np.nan_to_num(slow[sel])))
    lost = np.where(np.isfinite(ref_sep), bad.astype(float), np.nan)
    near = interpolate_reference(t, segment, ref_t, lost, ref_segment)
    return np.where(near > 0, np.nan, ref)
