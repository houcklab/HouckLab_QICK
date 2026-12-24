"""Undriven readout optimizer: the parity-blob separation over readout frequency x readout gain.

One short undriven single-shot acquisition per (frequency, gain) point, scored by
qicklab.analysis.uss_readout.score_uss_point (gated two-blob separation in blob sigma). The map is
taken at the best-separated charge bias (a charge scan first). The offset charge drifts while the
map is taken and that scales every point's separation alike, so a reference point (the working
readout frequency and gain) is re-measured every `ref_every` points and the map is divided by it,
interpolated in time; when the reference falls below `repark_below` of its best since the last
park, the charge scan runs again. The recommendation is the argmax of the 3x3-smoothed relative
map over the points that are parity-like (slow_fraction) and pass the back-action screen (minority
weight and slow fraction as the reference sees them, uss_readout.backaction_ok); with none, there
is no recommendation, and the unscreened contrast optimum is reported beside it for information.
A charge scan at the recommendation and an A/B/A comparison with the reference close the run; the
comparison repeats the screen and also compares the fitted switching rates (uss_readout.parity_rate,
rate_change); unless both pass, no device-file line is printed. Nothing is written back.
docs/experiments/undriven_readout_optimize.md
"""

import time
import traceback

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.uss_readout import (
    BACKACTION_MIN_SEP_SIGMA,
    BACKACTION_SLOW_RATIO_MIN,
    BACKACTION_W_MINOR_TOL,
    PARITY_LIKE_MIN,
    POINT_SCALARS,
    RATE_MAX_HZ,
    RATE_RATIO_MAX,
    RATE_SCALARS,
    backaction_ok,
    interpolate_reference,
    interpolate_reference_separation,
    parity_rate,
    parity_split_lost,
    park_rank,
    rate_change,
    score_uss_point,
)
from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.experiment import ExperimentClass, h5_array, write_h5_provenance
from qicklab.experiments.readout_optimize import (
    SMOOTH_SIZE,
    contrast_optimum_edges,
    summarize_contrast_map,
)
from qicklab.experiments.undriven_single_shot import UndrivenSingleShotProgram
from qicklab.hardware.yoko import ramp_to

PLAN_KEYS = (
    "freqs",
    "gains",
    "ref_freq",
    "ref_gain",
    "voltages",
    "shots",
    "charge_shots",
    "settle_s",
    "ref_every",
    "repark_below",
    "confirm_shots",
    "shuffle",
    "save_shots",
)
# per-point bookkeeping saved next to the POINT_SCALARS
_POINT_EXTRA = ("t_s", "voltage", "segment", "period_us")
_SCAN_KEYS = ("sep_sigma", "sep_err", "score", "w_minor", "slow_fraction", "spacing_iq",
              "blob_sigma_iq", "t_s")  # fmt: skip
_LOG = "[UndrivenReadoutOptimize]"


class UndrivenReadoutOptimizeProgram(UndrivenSingleShotProgram):
    """UndrivenSingleShotProgram under its own name: one optimizer point, the readout tone at the
    cfg's pulse_freq / pulse_gain, no qubit pulse."""


def check_plan(plan):
    """The optimizer plan with its arrays as numpy arrays; ValueError on a missing key or an
    empty grid. Built by qicklab.runs.single_shot.run_undriven_readout_optimize."""
    missing = [k for k in PLAN_KEYS if k not in (plan or {})]
    if missing:
        raise ValueError(f"UndrivenReadoutOptimize plan misses {missing}")
    out = dict(plan)
    out["freqs"] = np.atleast_1d(np.asarray(plan["freqs"], dtype=float))
    out["gains"] = np.atleast_1d(np.asarray(plan["gains"], dtype=int))
    if out["freqs"].size == 0 or out["gains"].size == 0:
        raise ValueError("UndrivenReadoutOptimize needs at least one frequency and one gain")
    if plan["voltages"] is not None:
        out["voltages"] = np.atleast_1d(np.asarray(plan["voltages"], dtype=float))
        if out["voltages"].size == 0:
            raise ValueError("UndrivenReadoutOptimize: empty charge grid (voltages)")
    if int(plan["ref_every"]) < 1:
        raise ValueError(f"ref_every must be >= 1 point, got {plan['ref_every']}")
    return out


class UndrivenReadoutOptimize(ExperimentClass):
    """Readout frequency x gain map of the undriven parity-blob separation (see the module doc).

    `plan` (check_plan): freqs [MHz], gains [DAC], the reference ref_freq / ref_gain, voltages
    [V] of the charge scans (None: no scan, the bias stays put), shots per point, charge_shots per
    bias, settle_s after each ramp, ref_every, repark_below, confirm_shots (0: no A/B/A), shuffle
    (random point order), save_shots (raw shots of every acquisition, float32). The cfg is the
    regime-B working config; every acquisition is a copy with its own pulse_freq / pulse_gain /
    shots, and the saved cfg keeps the reference's. `yoko` is needed with voltages.
    """

    def __init__(
        self,
        soc=None,
        soccfg=None,
        path="",
        outerFolder="",
        prefix="data",
        cfg=None,
        config_file=None,
        progress=None,
        yoko=None,
        plan=None,
    ):
        super().__init__(
            soc=soc,
            soccfg=soccfg,
            path=path,
            outerFolder=outerFolder,
            prefix=prefix,
            cfg=cfg,
            config_file=config_file,
            progress=progress,
        )
        self.plan = check_plan(plan)
        if self.plan["voltages"] is not None and yoko is None:
            raise ValueError("UndrivenReadoutOptimize: a charge scan (voltages) needs the yoko")
        self.yoko = yoko
        self._shots = {}

    # -- acquisition ------------------------------------------------------------------------

    def _acquire_point(self, freq, gain, shots, tag):
        """One undriven acquisition at (freq, gain) and the current bias, scored; the shots go to
        self._shots[tag] when save_shots."""
        cfg = dict(self.cfg)
        cfg["pulse_freq"] = float(freq)
        cfg["pulse_gain"] = int(gain)
        cfg["shots"] = int(shots)
        progs = []

        def make_prog():  # fresh program per attempt (stale-shot-counter retry)
            progs.append(UndrivenReadoutOptimizeProgram(self.soccfg, dict(cfg)))
            return progs[-1]

        t_a = time.time()
        shots_i, shots_q = acquire_with_retry(
            make_prog, self.soc, label="UndrivenReadoutOptimize", load_pulses=True
        )
        t_b = time.time()
        i = np.asarray(shots_i[0][0], dtype=float)
        q = np.asarray(shots_q[0][0], dtype=float)
        period = float(progs[-1].scheduled_rep_period_us())
        res = score_uss_point(i, q, np.arange(i.size) * period)
        res.update(
            t_s=0.5 * (t_a + t_b) - self._t0,
            voltage=np.nan if self._v is None else float(self._v),
            segment=self._segment,
            period_us=period,
            freq=float(freq),
            gain=int(gain),
        )
        if self.plan["save_shots"]:
            self._shots[tag] = (i.astype(np.float32), q.astype(np.float32))
        self._last_iq = (i, q)
        return res

    def _charge_scan(self, freq, gain, label):
        """Acquire at every bias of the charge grid at (freq, gain), then park the yoko at the bias
        with the best separation x balance among the parity-like ones (park_rank, as the charge
        tracking); no two-blob bias keeps the previous park. Returns the scan record."""
        p = self.plan
        volts = p["voltages"]
        n = len(self._scans)
        print(
            f"\n{_LOG} charge scan {n} ({label}) at {freq:.4f} MHz, gain {int(gain)}: "
            f"{volts.size} biases {volts[0] * 1e3:.3f} to {volts[-1] * 1e3:.3f} mV"
        )
        rows = []
        for k, v in enumerate(volts):
            ramp_to(self.yoko, float(v))
            if p["settle_s"]:
                time.sleep(p["settle_s"])
            self._v = float(v)
            r = self._acquire_point(freq, gain, p["charge_shots"], f"chg{n}_v{k}")
            rows.append(r)
            print(
                f"    {v * 1e3:8.3f} mV: separation {r['sep_sigma']:5.2f} sigma, minority "
                f"{r['w_minor']:.2f}, slow fraction {r['slow_fraction']:.2f}"
            )
        ranks = [park_rank(r["score"], r["slow_fraction"]) for r in rows]
        best = max(range(len(rows)), key=ranks.__getitem__)
        if ranks[best][1] > 0:
            v_best = float(volts[best])
            print(
                f"{_LOG} parked at {v_best * 1e3:.3f} mV (separation "
                f"{rows[best]['sep_sigma']:.2f} sigma)"
            )
        else:
            best = -1
            v_best = self._v_park if self._v_park is not None else self._v_home
            print(f"{_LOG} no bias shows two blobs; staying at {v_best * 1e3:.3f} mV")
        ramp_to(self.yoko, v_best)
        if p["settle_s"]:
            time.sleep(p["settle_s"])
        self._v = self._v_park = v_best
        scan = {"label": label, "freq": float(freq), "gain": int(gain), "voltages": volts}
        scan.update({key: np.array([r[key] for r in rows], dtype=float) for key in _SCAN_KEYS})
        scan.update(best_index=best, best_v=v_best)
        self._scans.append(scan)
        return scan

    def _reference(self):
        p = self.plan
        r = self._acquire_point(p["ref_freq"], p["ref_gain"], p["shots"], f"ref{len(self._refs)}")
        self._refs.append(r)
        print(
            f"    reference {p['ref_freq']:.4f} MHz / gain {p['ref_gain']}: separation "
            f"{r['sep_sigma']:.2f} +/- {r['sep_err']:.2f} sigma (park {self._segment})"
        )
        return r

    def _needs_repark(self, ref):
        """The reference fell below repark_below of the best reference since the last park, or its
        split is no longer the slow one it was (parity_split_lost): the reason, "" for neither."""
        refs = [r for r in self._refs if r["segment"] == self._segment]
        seg = [r["sep_sigma"] for r in refs]
        best = np.nanmax(seg) if np.any(np.isfinite(seg)) else np.nan
        floor = self.plan["repark_below"] * best
        if not (np.isfinite(ref["sep_sigma"]) and ref["sep_sigma"] >= floor):
            return f"reference below {self.plan['repark_below']:.2f} of its best"
        slow = max(np.nan_to_num(r["slow_fraction"]) for r in refs)
        if parity_split_lost(ref["slow_fraction"], slow):
            return f"reference slow fraction {ref['slow_fraction']:.2f}, was {slow:.2f}: parity split lost"
        return ""

    def acquire(self, progress=False):
        p = self.plan
        freqs, gains = p["freqs"], p["gains"]
        shape = (gains.size, freqs.size)
        self._t0 = time.time()
        self._v = self._v_park = None
        self._v_home = float(self.yoko.query(":SOUR:LEV?")) if self.yoko is not None else None
        self._segment = 0
        self._refs, self._scans, self._confirm = [], [], {}
        self._grid = {k: np.full(shape, np.nan) for k in (*POINT_SCALARS, *_POINT_EXTRA)}
        order = [(r, c) for r in range(shape[0]) for c in range(shape[1])]
        if p["shuffle"]:
            order = [order[k] for k in np.random.default_rng(0).permutation(len(order))]
        self._order = np.array([r * shape[1] + c for r, c in order], dtype=int)
        self._n_done = 0
        self.data = {"config": self.cfg, "data": {}}
        try:
            if p["voltages"] is not None:
                self._charge_scan(p["ref_freq"], p["ref_gain"], "start")
            print(f"\n{_LOG} map: {len(order)} points ({shape[0]} gains x {shape[1]} freqs)")
            t_map = time.time()
            self._reference()
            for n, (r, c) in enumerate(order):
                if n and n % p["ref_every"] == 0:
                    ref = self._reference()
                    why = self._needs_repark(ref)
                    if why:
                        if p["voltages"] is not None:
                            print(f"{_LOG} {why}")
                            self._charge_scan(p["ref_freq"], p["ref_gain"], f"re-park at {n}")
                            self._segment += 1
                            self._reference()
                        else:
                            print(f"{_LOG} WARNING: {why} (no charge scan set)")
                pt = self._acquire_point(freqs[c], gains[r], p["shots"], f"g{r}_f{c}")
                for key in self._grid:
                    self._grid[key][r, c] = pt[key]
                self._n_done = n + 1
                print(
                    f"  [{n + 1}/{len(order)}] {freqs[c]:.4f} MHz, gain {gains[r]}: "
                    f"separation {pt['sep_sigma']:5.2f} +/- {pt['sep_err']:.2f} sigma, minority "
                    f"{pt['w_minor']:.2f}, slow fraction {pt['slow_fraction']:.2f}"
                )
                if n == 0:
                    per = (time.time() - t_map) / 2  # reference + first point
                    eta = per * len(order) * (1 + 1 / p["ref_every"])
                    print(
                        f"{_LOG} ~{per:.1f} s per acquisition: map done in ~{eta / 60:.0f} min "
                        f"({time.strftime('%H:%M', time.localtime(time.time() + eta))})"
                    )
            self._reference()  # closing reference: every point is bracketed
            self._confirm_stage(self._payload())
            payload = self._payload() | self._confirm_payload()  # + the confirm charge scan
        except BaseException as err:
            self._save_partial(err)
            raise
        finally:
            if self._v_home is not None:
                ramp_to(self.yoko, self._v_home)
        self.cfg["pulse_freq"], self.cfg["pulse_gain"] = float(p["ref_freq"]), int(p["ref_gain"])
        self.data = {"config": self.cfg, "data": payload}
        self._report(payload)
        return self.data

    def _confirm_stage(self, payload):
        """Charge scan at the recommendation, then new / reference / new with confirm_shots; the
        switching rates are fitted after the third record, so the three stay back to back."""
        p = self.plan
        f_best, g_best = payload["best_freq"], payload["best_gain"]
        if not (p["confirm_shots"] > 0 and np.isfinite(f_best) and np.isfinite(g_best)):
            return
        g_best = int(g_best)
        if p["voltages"] is not None:
            self._charge_scan(f_best, g_best, "confirm")
        cs = p["confirm_shots"]
        print(f"\n{_LOG} confirm: recommendation, reference, recommendation ({cs} shots each)")
        best, reference = (f_best, g_best), (p["ref_freq"], p["ref_gain"])
        records, iq = {}, {}
        for name, point in (("new_1", best), ("ref", reference), ("new_2", best)):
            records[name] = self._acquire_point(*point, cs, f"confirm_{name}")
            iq[name] = self._last_iq
        print(
            f"{_LOG} confirm: fitting the switching rates of the three records "
            f"(1-2 min per 1M shots of each)"
        )
        for name, (i, q) in iq.items():
            records[name].update(parity_rate(i, q, records[name]["period_us"]))
        self._confirm = records

    # -- results ----------------------------------------------------------------------------

    def _payload(self):
        """Every result array of the map so far (also on a partial save)."""
        p = self.plan
        d = {
            "freqs": p["freqs"],
            "gains": p["gains"],
            "ref_freq": float(p["ref_freq"]),
            "ref_gain": int(p["ref_gain"]),
            "voltages": np.zeros(0) if p["voltages"] is None else p["voltages"],
            "point_order": self._order,
            "n_points_done": self._n_done,
        }
        for key, mat in self._grid.items():
            d[key + "_mat"] = mat
        for key in (*POINT_SCALARS, *_POINT_EXTRA):
            d["ref_" + key] = np.array([r[key] for r in self._refs], dtype=float)
        for n, scan in enumerate(self._scans):
            d[f"chg{n}_label"] = scan["label"]
            for key in ("freq", "gain", "voltages", "best_index", "best_v", *_SCAN_KEYS):
                d[f"chg{n}_{key}"] = scan[key]
        d["n_charge_scans"] = len(self._scans)

        g = self._grid
        ref = interpolate_reference_separation(
            g["t_s"],
            g["segment"],
            d["ref_t_s"],
            d["ref_sep_sigma"],
            d["ref_segment"],
            d["ref_slow_fraction"],
        )
        ref_err = interpolate_reference(
            g["t_s"], g["segment"], d["ref_t_s"], d["ref_sep_err"], d["ref_segment"]
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = g["sep_sigma"] / ref
            rel = np.hypot(
                np.nan_to_num(g["sep_err"] / g["sep_sigma"], posinf=0.0),
                np.nan_to_num(ref_err / ref),
            )
        relative = bool(np.any(np.isfinite(ratio)))
        objective = ratio if relative else g["sep_sigma"]
        objective_err = np.abs(ratio) * rel if relative else g["sep_err"]
        parity_like = np.nan_to_num(g["slow_fraction"], nan=-1.0) >= PARITY_LIKE_MIN
        # back-action screen: the point's parity statistics vs the reference's at the same park
        ref_w = interpolate_reference(
            g["t_s"], g["segment"], d["ref_t_s"], d["ref_w_minor"], d["ref_segment"]
        )
        ref_slow = interpolate_reference(
            g["t_s"], g["segment"], d["ref_t_s"], d["ref_slow_fraction"], d["ref_segment"]
        )
        screen = backaction_ok(g["w_minor"], g["slow_fraction"], ref_w, ref_slow, g["sep_sigma"])
        qualified = parity_like & screen
        # the contrast optimum (parity-like points) and the recommendation (also back-action
        # screened): argmax of the map smoothed over every point, taken over the eligible ones;
        # neither falls back to unqualified points
        contrast = summarize_contrast_map(
            objective, objective_err, p["gains"], p["freqs"], eligible=parity_like
        )
        summary = summarize_contrast_map(
            objective, objective_err, p["gains"], p["freqs"], eligible=qualified
        )
        self._edges = contrast_optimum_edges(summary, p["gains"], p["freqs"])
        d.update(
            ref_interp_mat=ref,
            ratio_mat=ratio,
            objective=("separation relative to the reference" if relative else "separation"),
            objective_mat=objective,
            objective_err_mat=objective_err,
            parity_like_mat=parity_like,
            ref_w_minor_interp_mat=ref_w,
            ref_slow_fraction_interp_mat=ref_slow,
            backaction_ok_mat=screen,
            qualified_mat=qualified,
            objective_smooth_mat=summary["fid_smooth_mat"],
            tied_mask=summary["tied_mask"],
            best_freq=summary["best_freq"],
            best_gain=summary["best_gain"],
            best_objective=summary["best_fid"],
            best_objective_err=summary["best_fid_err"],
            best_objective_smooth=summary["best_fid_smooth"],
            median_objective_err=summary["median_fid_err"],
            contrast_best_freq=contrast["best_freq"],
            contrast_best_gain=contrast["best_gain"],
            contrast_best_objective=contrast["best_fid"],
            contrast_best_objective_err=contrast["best_fid_err"],
        )
        d["best_sep_sigma"] = self._at(g["sep_sigma"], summary)
        d["contrast_best_sep_sigma"] = self._at(g["sep_sigma"], contrast)
        return d

    def _at(self, mat, summary):
        """mat at a summary's best (gain, freq) grid point; NaN without one."""
        p = self.plan
        if not np.isfinite(summary["best_freq"]):
            return np.nan
        r = int(np.flatnonzero(p["gains"] == int(summary["best_gain"]))[0])
        c = int(np.flatnonzero(p["freqs"] == summary["best_freq"])[0])
        return mat[r, c]

    def _confirm_payload(self):
        c = self._confirm
        if not c:
            return {"confirm_done": False}
        out = {"confirm_done": True}
        for key in ("sep_sigma", "sep_err", "spacing_iq", "blob_sigma_iq", "across_sigma_iq",
                    "voltage", "w_minor", "slow_fraction", *RATE_SCALARS):  # fmt: skip
            out[f"confirm_new_{key}"] = np.array([c["new_1"][key], c["new_2"][key]])
            out[f"confirm_ref_{key}"] = c["ref"][key]
        out["confirm_gain_factor"] = float(
            np.nanmean(out["confirm_new_sep_sigma"]) / out["confirm_ref_sep_sigma"]
        )
        ratio, err, verdict = rate_change([c["new_1"], c["new_2"]], c["ref"])
        out.update(
            confirm_rate_ratio=ratio,
            confirm_rate_ratio_err=err,
            confirm_rate_ratio_max=RATE_RATIO_MAX,
            confirm_rate_verdict=verdict,
        )
        return out

    def _report(self, d):
        p = self.plan
        print(f"\n{_LOG} summary")
        refs = d["ref_sep_sigma"]
        print(
            f"  reference {p['ref_freq']:.4f} MHz / gain {p['ref_gain']}: separation "
            f"{np.nanmin(refs):.2f} to {np.nanmax(refs):.2f} sigma over {refs.size} checks, "
            f"{d['n_charge_scans']} charge scans"
        )
        measured = np.isfinite(d["sep_sigma_mat"])
        parity_like = np.asarray(d["parity_like_mat"], bool)
        n_qubit = int(np.sum(measured & ~parity_like))
        n_backaction = int(np.sum(measured & parity_like & ~np.asarray(d["backaction_ok_mat"])))
        if n_qubit:
            print(
                f"  {n_qubit} point(s) left out as not parity-like (slow fraction < "
                f"{PARITY_LIKE_MIN}: the split is mostly qubit |g>/|e>; or NaN: no telegraph at "
                "all); marked x on the relative map"
            )
        if n_backaction:
            print(
                f"  {n_backaction} parity-like point(s) left out by the back-action screen "
                f"(minority weight more than {BACKACTION_W_MINOR_TOL:.2f} from the reference's, "
                f"or slow fraction below {BACKACTION_SLOW_RATIO_MIN:.2f} of it: that readout "
                "changes the parity statistics the reference sees; or blobs not resolved, "
                f"separation < {BACKACTION_MIN_SEP_SIGMA:.1f} sigma, so they cannot show it); "
                "marked + on the relative map"
            )
        if np.isfinite(d["contrast_best_freq"]) and (
            d["contrast_best_freq"] != d["best_freq"] or d["contrast_best_gain"] != d["best_gain"]
        ):
            print(
                f"  contrast optimum (parity-like points, NOT back-action screened; not for rate "
                f"measurements): {d['contrast_best_freq']:.4f} MHz, gain "
                f"{int(d['contrast_best_gain'])}: {d['contrast_best_objective']:.2f} +/- "
                f"{d['contrast_best_objective_err']:.2f} (separation "
                f"{d['contrast_best_sep_sigma']:.2f} sigma)"
            )
        if not np.isfinite(d["best_freq"]):
            print(
                "  no recommendation: no point is both parity-like and passes the back-action "
                "screen (and nothing falls back to the unqualified points)"
            )
            return
        print(
            f"  recommended (argmax of the {SMOOTH_SIZE}x{SMOOTH_SIZE}-smoothed {d['objective']} "
            f"over the parity-like, back-action-screened points; NOT written back): "
            f"{d['best_freq']:.4f} MHz, gain {int(d['best_gain'])}: "
            f"{d['best_objective']:.2f} +/- {d['best_objective_err']:.2f} "
            f"(separation {d['best_sep_sigma']:.2f} sigma); {int(np.sum(d['tied_mask']))} "
            "point(s) tied within one standard error"
        )
        if self._edges:
            print(
                f"  WARNING: on the edge of the {' and '.join(self._edges)} range: extend the "
                "sweep if the map still rises toward it"
            )
        rejected = False
        if d["confirm_done"]:
            new, ref = d["confirm_new_sep_sigma"], d["confirm_ref_sep_sigma"]
            v = d["confirm_ref_voltage"]
            where = f" at {v * 1e3:.3f} mV" if np.isfinite(v) else ""
            print(
                f"  confirm{where}: recommendation "
                f"{new[0]:.2f} / {new[1]:.2f} sigma vs reference {ref:.2f} sigma "
                f"(x{d['confirm_gain_factor']:.2f}); blob spacing x"
                f"{np.nanmean(d['confirm_new_spacing_iq']) / d['confirm_ref_spacing_iq']:.2f}, "
                f"blob width x"
                f"{np.nanmean(d['confirm_new_blob_sigma_iq']) / d['confirm_ref_blob_sigma_iq']:.2f}"
            )
            w_new, w_ref = d["confirm_new_w_minor"], d["confirm_ref_w_minor"]
            s_new, s_ref = d["confirm_new_slow_fraction"], d["confirm_ref_slow_fraction"]
            same = bool(np.all(backaction_ok(w_new, s_new, w_ref, s_ref, new)))
            print(
                f"  confirm back-action: minority weight {w_new[0]:.2f} / {w_new[1]:.2f} vs "
                f"reference {w_ref:.2f}, slow fraction {s_new[0]:.2f} / {s_new[1]:.2f} vs "
                f"{s_ref:.2f}: {'passes' if same else 'FAILS'} the screen"
                + ("" if same else " (do not use this readout for rate measurements)")
            )
            rate_ok = self._report_rates(d)
            rejected = not (same and rate_ok)
            if not rejected and d["confirm_gain_factor"] <= 1.0:
                # the recommendation is the maximum of a noisy map, so it reads high there
                print(
                    f"  NOT CONFIRMED: back to back the recommendation separates the blobs no "
                    f"better than the reference (x{d['confirm_gain_factor']:.2f}): keep the "
                    f"reference readout, no device-file line. The measured sweep optimum "
                    f"({d['best_freq']:.4f} MHz, gain {int(d['best_gain'])}) stays in the saved data"
                )
                return
        if rejected:
            print(
                f"  REJECTED for rate measurements: no device-file line. The measured sweep "
                f"optimum ({d['best_freq']:.4f} MHz, gain {int(d['best_gain'])}) stays in the "
                "saved data for analysis only"
            )
            return
        print(
            f"  device file: readout=Readout(freq={d['best_freq']:.4f}, gain={int(d['best_gain'])})"
        )

    @staticmethod
    def _report_rates(d):
        """Print the confirm records' switching rates; True when they are the reference's."""
        new, new_err = d["confirm_new_rate_hz"], d["confirm_new_rate_err_hz"]
        verdict = d["confirm_rate_verdict"]
        text = {
            "same": f"passes (within x{RATE_RATIO_MAX:g} either way)",
            "changed": f"FAILS: more than x{RATE_RATIO_MAX:g} apart, this readout changes the rate "
            "it is meant to measure",
            "unknown": "FAILS: the rates cannot be compared (one blob, a reference that shows only "
            f"fast |e> flips, > {RATE_MAX_HZ:.0f} Hz, or too few shots: raise confirm_shots)",
        }[verdict]
        print(
            f"  confirm switching rate (parity x blob HMM): {new[0]:.0f} +/- {new_err[0]:.0f} / "
            f"{new[1]:.0f} +/- {new_err[1]:.0f} Hz vs reference {d['confirm_ref_rate_hz']:.0f} +/- "
            f"{d['confirm_ref_rate_err_hz']:.0f} Hz (x{d['confirm_rate_ratio']:.2f} +/- "
            f"{d['confirm_rate_ratio_err']:.2f}): {text}"
        )
        return verdict == "same"

    def _save_partial(self, err):
        """Save what was measured before `err` (h5 + json, no png), marked aborted; never raises."""
        try:
            print(f"{_LOG} aborted after {self._n_done} points ({err!r}); saving them")
            self.cfg["aborted"] = repr(err)
            self.data = {"config": self.cfg, "data": self._payload()}
            self.save_data()
            self.save_config()
        except Exception:
            traceback.print_exc()
            print(f"{_LOG} partial save failed; re-raising the original error")

    def save_data(self, data=None):
        """The result arrays via h5_array, the raw shots (save_shots) as float32 shots_<tag>_i/q."""
        if data is None:
            data = self.data
        print(f"Saving {self.fname}")
        arrays = {k: h5_array(k, v) for k, v in data["data"].items()}
        with self.datafile() as f:
            for key, value in arrays.items():
                f.add(key, value)
            for tag, pair in getattr(self, "_shots", {}).items():
                for part, arr in zip(("i", "q"), pair, strict=True):
                    key = f"shots_{tag}_{part}"
                    if key in f:
                        del f[key]
                    f.create_dataset(key, data=arr)
            write_h5_provenance(f, self)

    # -- figure -----------------------------------------------------------------------------

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (data or self.data)["data"]
        freqs, gains = np.asarray(d["freqs"], float), np.asarray(d["gains"], float)
        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axs = plt.subplots(2, 3, figsize=(18, 10), num=figNum)
        df = freqs[1] - freqs[0] if freqs.size > 1 else 0.05
        dg = gains[1] - gains[0] if gains.size > 1 else 100.0
        extent = [freqs[0] - df / 2, freqs[-1] + df / 2, gains[0] - dg / 2, gains[-1] + dg / 2]
        best = (float(d["best_freq"]), float(d["best_gain"]))

        def show(ax, z, title, label):
            im = ax.imshow(z, origin="lower", aspect="auto", extent=extent, interpolation="none")
            fig.colorbar(im, ax=ax).set_label(label)
            ax.plot(d["ref_freq"], d["ref_gain"], "o", mfc="none", mec="w", ms=11, mew=2)
            if np.isfinite(best[0]):
                ax.plot(*best, "*", color="tab:red", mec="k", ms=15)
            ax.set_xlabel("readout frequency (MHz)")
            ax.set_ylabel("readout gain (DAC)")
            ax.set_title(title, fontsize=10)

        show(axs[0, 0], d["sep_sigma_mat"], "two-blob separation (raw)", "separation (blob sigma)")
        show(
            axs[0, 1],
            d["objective_mat"],
            f"{d['objective']}\n(star: recommendation, open star: contrast optimum, circle: "
            "reference, x: qubit-like, +: back-action)",
            "relative separation" if "relative" in d["objective"] else "separation (blob sigma)",
        )
        tied = np.asarray(d["tied_mask"], dtype=float)
        if tied.shape[0] > 1 and tied.shape[1] > 1 and 0 < tied.sum() < tied.size:
            axs[0, 1].contour(freqs, gains, tied, levels=[0.5], colors="w", linewidths=1)
        parity_like = np.asarray(d["parity_like_mat"], bool)
        measured = np.isfinite(d["sep_sigma_mat"])
        qubit = measured & ~parity_like
        perturbing = measured & parity_like & ~np.asarray(d["backaction_ok_mat"], bool)
        ff, gg = np.meshgrid(freqs, gains)
        if qubit.any():
            axs[0, 1].plot(ff[qubit], gg[qubit], "x", color="0.2", ms=7)
        if perturbing.any():
            axs[0, 1].plot(ff[perturbing], gg[perturbing], "+", color="0.2", ms=8)
        contrast = (float(d["contrast_best_freq"]), float(d["contrast_best_gain"]))
        if np.isfinite(contrast[0]) and contrast != best:
            axs[0, 1].plot(*contrast, "*", mfc="none", mec="tab:red", ms=15)
        show(axs[1, 0], d["spacing_iq_mat"], "blob spacing (signal)", "IQ units")
        show(axs[1, 1], d["blob_sigma_iq_mat"], "blob width along the axis (noise)", "IQ units")

        ax = axs[0, 2]
        for n in range(int(d["n_charge_scans"])):
            v = np.asarray(d[f"chg{n}_voltages"]) * 1e3
            ax.plot(
                v,
                d[f"chg{n}_sep_sigma"],
                "o-",
                ms=4,
                label=f"{d[f'chg{n}_label']}: {float(d[f'chg{n}_freq']):.3f} MHz, "
                f"gain {int(d[f'chg{n}_gain'])}",
            )
        if int(d["n_charge_scans"]):
            ax.legend(fontsize=8)
        ax.set_xlabel("charge bias (mV)")
        ax.set_ylabel("separation (blob sigma)")
        ax.set_title("charge scans (the park is the best separation x balance)", fontsize=10)

        ax = axs[1, 2]
        t = np.asarray(d["ref_t_s"]) / 60
        ax.errorbar(t, d["ref_sep_sigma"], yerr=d["ref_sep_err"], fmt="o-", ms=4, label="reference")
        t_map = np.asarray(d["t_s_mat"]).ravel() / 60
        ax.plot(t_map, np.asarray(d["sep_sigma_mat"]).ravel(), ".", color="0.6", ms=3,
                label="map points")  # fmt: skip
        for n in range(1, int(d["n_charge_scans"])):
            ax.axvline(float(np.nanmin(d[f"chg{n}_t_s"])) / 60, color="k", ls=":", lw=1)
        ax.set_xlabel("time since start (min); dotted: charge scans")
        ax.set_ylabel("separation (blob sigma)")
        title = "reference drift"
        if d.get("confirm_done"):
            new = np.asarray(d["confirm_new_sep_sigma"])
            title += (
                f"\nconfirm: recommendation {new[0]:.2f} / {new[1]:.2f} vs reference "
                f"{float(d['confirm_ref_sep_sigma']):.2f} sigma "
                f"(x{float(d['confirm_gain_factor']):.2f})\nswitching rate "
                f"x{float(d['confirm_rate_ratio']):.2f} +/- {float(d['confirm_rate_ratio_err']):.2f}: "
                f"{d['confirm_rate_verdict']}"
            )
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=8)
        for a in axs.ravel():
            a.grid(alpha=0.25)

        rec = (
            f"recommended {best[0]:.4f} MHz, gain {int(best[1])}"
            if np.isfinite(best[0])
            else "no recommendation"
        )
        fig.suptitle(
            f"{self.titlename}: undriven readout optimizer\nreference {float(d['ref_freq']):.4f} "
            f"MHz / gain {int(d['ref_gain'])}; {rec}"
        )
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        plt.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
            plt.pause(0.1)
        else:
            plt.close(fig)
