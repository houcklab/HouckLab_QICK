"""Live switching-rate monitor: a window beside a running undriven single-shot acquisition.

docs/experiments/undriven_single_shot.md#live-rate-monitor. The estimator is
qicklab.analysis.live_rate; nothing here feeds the saved rates.

Acquisition side: LiveRateLink starts this module as its own process
(``python -m qicklab.analysis.live_rate_monitor --stdin``) and pickles messages to its stdin
from a writer thread, so a slow or closed window never stalls the acquisition:

    {"kind": "start", "label", "fname", "part", "qubit", "bias_v", "rep_period_us", "shots",
     "wall"}                                      part: V<k> of a charge sweep, else ""
    {"kind": "chunk", "n0", "iu", "qu", "wall"}   undriven reads of reps n0.., float32 a.u.
    {"kind": "stop", "n", "wall", "reason"}
    {"kind": "mark", "label", "wall"[, "rep"]}    a marker from code (keys m / space by hand);
                                                  with rep: at that rep (the event trigger)

Monitor side: MonitorCore (one estimator per acquisition, the session history, events, log,
per-acquisition ``*_live.npz``) and MonitorWindow (the figure). Replay a saved file through the
same code: ``python -m qicklab.analysis.live_rate_monitor --replay <..._data.h5>`` (--help).
"""

import argparse
import datetime
import json
import os
import queue
import re
import time

import h5py
import numpy as np

from qicklab.analysis import live_burst
from qicklab.analysis.live_link import LiveLink, clock, free_single_keys, shared_link, stdin_reader
from qicklab.analysis.live_rate import LiveRateEstimator, _Grow

DEFAULTS = dict(
    window_ms=100.0,  # fast rate window
    slow_window_ms=1000.0,  # smooth rate window
    history_s=120.0,  # strip-chart span
    burst_llr=15.0,  # burst flag threshold [nats]
    burst_factor=4.0,  # burst hypothesis: rate >= burst_factor x calibrated rate
    bin_ms=10.0,
    cal_s=10.0,
    recal_every_s=30.0,
    refresh_s=0.5,  # redraw period of the window
    overview_bin_s=5.0,  # session-overview resolution
    snapshot_delay_s=5.0,  # a marker / burst saves the window this much later
    log_dir=None,  # None: the data folder of the first acquisition
    burst_trace=True,  # each burst: decoded switching before / during it (own window + png)
    trace_pre_ms=300.0,  # record before the burst (at least its length, up to 1 s)
    trace_post_ms=150.0,  # after it (at least half its length, up to 0.5 s)
    trace_max_s=3.0,  # longest record decoded
    trace_rate_window_ms=20.0,  # short sliding-rate window (the long one is window_ms)
    trace_zoom_ms=None,  # before / during zooms; None: ~10 switches at the calibrated rate
)
_TZ_S = datetime.datetime.now().astimezone().utcoffset().total_seconds()


# ---------------------------------------------------------------- acquisition side
class LiveRateLink(LiveLink):
    """Handle of the monitor process, owned by the acquisition (UndrivenSingleShot(live=...));
    qicklab.analysis.live_link.LiveLink. Headless: log, npz and snapshots only."""

    module = "qicklab.analysis.live_rate_monitor"
    title = "live-rate monitor"


def live_link(options=None):
    """The session's LiveRateLink (one monitor window per Python process), started if needed.

    New options replace the old ones only when the monitor has to be (re)launched.
    """
    return shared_link(LiveRateLink, options)


# ---------------------------------------------------------------- monitor core
class _Acq:
    """One streamed acquisition: its estimator and the wall clock of its reps."""

    def __init__(self, meta, opts, warm):
        self.meta = meta
        self.T_us = float(meta["rep_period_us"])
        self.opts = opts
        self.warm = warm
        self.segments = []  # finished estimators (after a gap in the stream), with rep offsets
        self.offset = 0
        self.est = self._new_est(warm)
        self.t0 = None  # wall time of rep 0 (earliest chunk arrival minus its reps)
        self.chunks = 0
        self.n_exported = 0
        self.n_models_seen = 0
        self.n_bursts_seen = 0
        self.stopped = False
        self.stop_reason = None
        self.finalized = False
        self.series = {k: _Grow() for k in ("wall", "llr", "p_high", "amp", "model_rate")}
        self.series["rep"] = _Grow(None, np.int64)
        self.series["rate_fast"] = _Grow(3)
        self.series["rate_slow"] = _Grow(3)
        self.series["model_index"] = _Grow(None, np.int64)
        self.models, self.bursts, self.markers = [], [], []

    def _new_est(self, warm):
        o = self.opts
        return LiveRateEstimator(
            self.T_us,
            bin_ms=o["bin_ms"],
            fast_window_ms=o["window_ms"],
            slow_window_ms=o["slow_window_ms"],
            cal_s=o["cal_s"],
            recal_every_s=o["recal_every_s"],
            burst_factor=o["burst_factor"],
            burst_llr=o["burst_llr"],
            warm=warm,
        )

    def rep_wall(self, rep):
        t0 = self.t0 if self.t0 is not None else self.meta.get("wall", time.time())
        return t0 + np.asarray(rep, dtype=float) * self.T_us * 1e-6

    def wall_rep(self, wall):
        t0 = self.t0 if self.t0 is not None else self.meta.get("wall", wall)
        return int(round((wall - t0) / (self.T_us * 1e-6)))

    def restart_after_gap(self, n0):
        """Dropped messages: a new estimator from rep n0 (warm-started from the current model)."""
        print(
            f"[live] gap in the stream at rep {self.offset + self.est.n_received} "
            f"(next chunk starts at {n0}); restarting the estimator"
        )
        self.est.close_burst()
        self.est._iq = _Grow(2, np.float32)  # keep the outputs, free the raw shots
        self.segments.append((self.offset, self.est))
        self.est = self._new_est(self.est.model or self.warm)
        self.offset = int(n0)
        self.n_exported = self.n_models_seen = self.n_bursts_seen = 0

    def feed(self, msg):
        n0, iu, qu = int(msg["n0"]), msg["iu"], msg["qu"]
        self.est.feed(iu, qu)
        self.chunks += 1
        t0 = float(msg["wall"]) - (n0 + len(iu)) * self.T_us * 1e-6
        self.t0 = t0 if self.t0 is None else min(self.t0, t0)


class MonitorCore:
    """Everything but the drawing: messages in, estimator work, session series, events, log."""

    def __init__(self, options=None, echo=True):
        self.opts = dict(DEFAULTS, **{k: v for k, v in (options or {}).items() if v is not None})
        self.echo = echo
        self.acq = None
        self.n_done = 0  # finished acquisitions (their data are in the _live.npz files)
        self.events = []  # dicts: kind, wall, text (+ details)
        self.mismatch_spans = {}  # key -> (wall_from, wall_to or None while recalibrating)
        self.session_start = None
        self.last_data_wall = None
        self.last_data_real = None
        self.eof = False
        self.status = "waiting for an acquisition"
        self.snapshots_due = []  # (real time due, reason)
        self.log_dir = self.opts["log_dir"]
        self._log_path = None
        self._warm = None
        self.n_markers = 0
        H = max(1.0, float(self.opts["history_s"]))
        self.keep_s = 2.0 * H
        self.fine = {k: _Grow() for k in ("wall", "llr", "p_high", "amp", "model_rate")}
        self.fine["rate_fast"] = _Grow(3)
        self.fine["rate_slow"] = _Grow(3)
        self.over = {k: _Grow() for k in ("wall", "rate", "rate_hi", "llr_max", "p_high")}
        self._over_acc = None
        # burst traces not yet drawn, then the last drawn one (dict: trace, burst, title, ..., png)
        self.traces = []
        self.trace_seq = 0  # traces computed so far (the window draws the new ones)
        self._pending_traces = []  # bursts waiting for the data after them

    # -------------------------------------------------------------- clock
    def now(self):
        """Data time: the latest chunk's wall clock plus the real time since it arrived (equal
        to the real clock live; the file's clock in a replay)."""
        if self.last_data_wall is None:
            return time.time()
        return self.last_data_wall + (time.time() - self.last_data_real)

    # -------------------------------------------------------------- messages
    def handle(self, msg):
        kind = msg.get("kind")
        if kind == "chunk":
            acq = self.acq
            if acq is not None and not acq.stopped:
                if int(msg["n0"]) != acq.offset + acq.est.n_received:
                    acq.est.close_burst()  # export it before the estimator is replaced
                    self._export(acq)
                    self._service_traces(force=True)  # while the raw shots are still there
                    acq.restart_after_gap(msg["n0"])
                acq.feed(msg)
                self.last_data_wall = float(msg["wall"])
                self.last_data_real = time.time()
        elif kind == "start":
            self._start(msg)
        elif kind == "stop":
            if self.acq is not None:
                self.acq.stopped = True
                self.acq.stop_reason = msg.get("reason")
                self.status = f"acquisition ended ({msg.get('reason')}): analysing / next step"
                self._event(
                    "stop",
                    float(msg.get("wall", time.time())),
                    f"stop {self.acq.meta.get('label', '')}: {msg.get('reason')}",
                    n=msg.get("n"),
                )
        elif kind == "mark":
            self.mark(msg.get("label", ""), wall=msg.get("wall"), rep=msg.get("rep"))
        elif kind == "eof":
            self.eof = True
            self.status = "session ended (the acquisition process closed the link)"

    def _start(self, meta):
        if self.acq is not None:
            self._finalize(self.acq, drain_s=5.0)
        meta = dict(meta)
        self.acq = _Acq(meta, self.opts, self._warm)
        wall = float(meta.get("wall", time.time()))
        if self.session_start is None:
            self.session_start = wall
        if self.log_dir is None and meta.get("fname"):
            self.log_dir = os.path.dirname(str(meta["fname"]))
        self.last_data_wall, self.last_data_real = wall, time.time()
        bias = meta.get("bias_v")
        self.status = (
            f"Q{meta.get('qubit', '?')} {meta.get('label', '')}: acquiring "
            f"{meta.get('shots', 0):,} reps at {float(meta['rep_period_us']):.2f} us"
            + (f", bias {1e3 * float(bias):.3f} mV" if bias is not None else "")
        )
        self._event(
            "start",
            wall,
            f"start {meta.get('label', '')}",
            fname=meta.get("fname"),
            qubit=meta.get("qubit"),
            bias_v=bias,
            rep_period_us=meta["rep_period_us"],
            shots=meta.get("shots"),
        )

    def mark(self, label="", wall=None, rep=None):
        """A marker at `wall` (None: now), or at rep `rep` of the current acquisition when given
        (the event trigger knows its shot; the wall is then that rep's)."""
        wall = self.now() if wall is None else float(wall)
        self.n_markers += 1
        name = f"M{self.n_markers}" + (f" {label}" if label else "")
        if self.acq is None:
            rep = None
        elif rep is None:
            rep = self.acq.wall_rep(wall)
        else:
            rep = int(rep)
            wall = float(self.acq.rep_wall(rep))
        if self.acq is not None:
            self.acq.markers.append(dict(name=name, wall=wall, rep=rep))
        self._event("marker", wall, name, rep=rep)
        self.snapshot_later(f"marker_{self.n_markers}")
        return name

    def snapshot_later(self, reason):
        self.snapshots_due.append((time.time() + float(self.opts["snapshot_delay_s"]), reason))

    def force_recal(self):
        if self.acq is not None and self.acq.est.model is not None:
            self.acq.est._next_cal_rep = self.acq.est.n_received
            self.status = "recalibration requested"

    # -------------------------------------------------------------- work
    def work(self, budget_s=0.15):
        acq = self.acq
        if acq is None or acq.finalized:
            return 0
        n = acq.est.work(budget_s)
        self._export(acq)
        self._service_traces()
        if acq.stopped and acq.est.idle():
            self._finalize(acq)
        return n

    def _export(self, acq):
        est = acq.est
        k0, k1 = acq.n_exported, est.llr.n
        if k1 > k0:
            rep = acq.offset + est.rep_start.a[k0:k1]
            wall = acq.rep_wall(rep + 0.5 * est.nb)
            cols = dict(
                wall=wall,
                llr=est.llr.a[k0:k1],
                p_high=est.p_high.a[k0:k1],
                amp=est.amp.a[k0:k1],
                model_rate=est.model_rate.a[k0:k1],
                rate_fast=est.rate_fast.a[k0:k1],
                rate_slow=est.rate_slow.a[k0:k1],
            )
            for k, v in cols.items():
                acq.series[k].extend(v)
                self.fine[k].extend(v)
            acq.series["rep"].extend(rep)
            acq.series["model_index"].extend(est.model_index.a[k0:k1])
            acq.n_exported = k1
            self._overview(wall, est.rate_slow.a[k0:k1, 0], est.llr.a[k0:k1], est.p_high.a[k0:k1])
            self._trim_fine()
        for m in est.models[acq.n_models_seen :]:
            acq.models.append(m)
            self._warm = m
            self._event(
                "model",
                acq.rep_wall(acq.offset + m["rep_installed"]),
                f"model {m['index']} ({m['reason']}): {m['rate_hz']:.0f} Hz",
                rate_hz=m["rate_hz"],
                g01_hz=m["g01_hz"],
                g10_hz=m["g10_hz"],
                reason=m["reason"],
                iters=m["iters"],
                rep_from=m["rep_from"] + acq.offset,
                rep_to=m["rep_to"] + acq.offset,
            )
        acq.n_models_seen = len(est.models)
        for b in est.bursts[acq.n_bursts_seen :]:
            self._burst(acq, b)
        acq.n_bursts_seen = len(est.bursts)
        # data that did not fit the model (offset-charge jump?): shaded, rates unreliable there
        for j, (a, b) in enumerate(est.mismatches):
            key = (id(acq), acq.offset, j)
            wall_b = None if b is None else float(acq.rep_wall(acq.offset + b))
            if key not in self.mismatch_spans:
                wall_a = float(acq.rep_wall(acq.offset + a))
                self._event(
                    "mismatch", wall_a, "model mismatch (offset-charge jump?)", rep=acq.offset + a
                )
            self.mismatch_spans[key] = (float(acq.rep_wall(acq.offset + a)), wall_b)

    def _burst(self, acq, b):
        b = dict(b, rep_start=b["rep_start"] + acq.offset, rep_end=b["rep_end"] + acq.offset)
        b["wall_start"] = float(acq.rep_wall(b["rep_start"]))
        b["wall_end"] = float(acq.rep_wall(b["rep_end"]))
        acq.bursts.append(b)
        dur_ms = (b["wall_end"] - b["wall_start"]) * 1e3
        tag = " (SUSPECT: model mismatch nearby)" if b.get("suspect") else ""
        self._event(
            "burst",
            b["wall_start"],
            f"burst {dur_ms:.0f} ms, LLR {b['peak_llr']:.1f}, {b['peak_rate_hz']:.0f} Hz{tag}",
            **b,
        )
        self.snapshot_later("burst")
        if self.opts["burst_trace"]:
            o, est = self.opts, acq.est
            a0, b0 = live_burst.trace_span(
                b["rep_start"],
                b["rep_end"],
                est.dt_s,
                o["trace_pre_ms"],
                o["trace_post_ms"],
                o["trace_max_s"],
            )
            self._pending_traces.append(
                dict(acq=acq, est=est, offset=acq.offset, burst=b, span=(a0, b0))
            )

    # -------------------------------------------------------------- burst traces
    def _service_traces(self, force=False):
        """Compute the trace of every pending burst whose record after it has arrived (all of
        them with force, or when their acquisition stopped or their estimator was replaced)."""
        keep = []
        for p in self._pending_traces:
            acq, est = p["acq"], p["est"]
            if (
                force
                or acq.stopped
                or est is not acq.est
                or p["offset"] + est.n_received >= p["span"][1]
            ):
                self._make_trace(p)
            else:
                keep.append(p)
        self._pending_traces = keep

    def _make_trace(self, p):
        """burst_trace() of one burst from the estimator's raw shots; its numbers go into the
        burst (npz) and the log, the figure is the window's (core.traces)."""
        acq, est, off, b = p["acq"], p["est"], p["offset"], p["burst"]
        o = self.opts
        a0 = max(p["span"][0], off + est._base)
        b0 = min(p["span"][1], off + est.n_received)
        if b0 - a0 < 4 * est.nb or not est.models:
            return
        try:
            j = int(np.searchsorted(est.rep_start.a, b["rep_start"] - off, side="right")) - 1
            m = est.models[int(est.model_index.a[max(j, 0)])]
            tr = live_burst.burst_trace(
                est._rows(a0 - off, b0 - off),
                m,
                est.dt_s,
                a0,
                b["rep_start"],
                b["rep_end"],
                rates_hz=est.rates,
                P=m["P"],
                p0=m["p0"],
                rate_windows_ms=(o["trace_rate_window_ms"], o["window_ms"]),
                zoom_ms=o["trace_zoom_ms"],
                burst_factor=o["burst_factor"],
                bin_ms=o["bin_ms"],
            )
        except Exception as err:  # a trace must never stop the monitor
            print(f"[live] burst trace failed: {err!r}")
            return
        meta = acq.meta
        title, sub, foot = live_burst.describe(
            tr,
            b,
            label=meta.get("label", ""),
            qubit=meta.get("qubit"),
            wall=b["wall_start"],
            model_index=m["index"],
            bin_ms=o["bin_ms"],
        )
        summary = live_burst.trace_summary(tr)
        png = None
        if self.log_dir:
            stamp = time.strftime("%Y_%m_%d_%H_%M_%S", time.localtime(b["wall_start"]))
            png = os.path.join(
                self.log_dir, f"live_burst_{stamp}_{int((b['wall_start'] % 1) * 1000):03d}.png"
            )
        b["trace"] = dict(summary, png=png)
        self.traces.append(dict(trace=tr, burst=b, title=title, subtitle=sub, footer=foot, png=png))
        del self.traces[:-20]  # bounded if nothing draws them (~1 MB each)
        self.trace_seq += 1
        zb, zd = tr["zooms"]
        self._event(
            "trace",
            b["wall_start"],
            f"burst trace: {live_burst.fmt_hz(summary['rate_before_hz'])} before -> "
            f"{live_burst.fmt_hz(summary['rate_during_hz'])} during; {zb['n_switches']} -> "
            f"{zd['n_switches']} switches in {tr['zoom_ms']:.0f} ms",
            png=png,
            rep_start=b["rep_start"],
            rep_end=b["rep_end"],
            **summary,
        )

    def _overview(self, wall, rate, llr, p_high):
        """Session overview per overview_bin_s: median rate, 90th percentile, max LLR."""
        width = float(self.opts["overview_bin_s"])
        keys = np.floor(np.asarray(wall) / width)
        for key in np.unique(keys):
            sel = keys == key
            acc = self._over_acc
            if acc is not None and acc["key"] != key:
                self._over_flush()
                acc = None
            if acc is None:
                acc = self._over_acc = dict(key=key, rate=[], llr=[], p=[])
            acc["rate"].append(rate[sel])
            acc["llr"].append(llr[sel])
            acc["p"].append(p_high[sel])

    def _over_flush(self):
        acc = self._over_acc
        if acc is None:
            return
        r = np.concatenate(acc["rate"])
        self.over["wall"].extend([(acc["key"] + 0.5) * float(self.opts["overview_bin_s"])])
        self.over["rate"].extend([np.median(r)])
        self.over["rate_hi"].extend([np.percentile(r, 90)])
        self.over["llr_max"].extend([np.max(np.concatenate(acc["llr"]))])
        self.over["p_high"].extend([np.mean(np.concatenate(acc["p"]))])
        self._over_acc = None

    def _trim_fine(self):
        w = self.fine["wall"]
        if w.n < 2048:
            return
        cut = int(np.searchsorted(w.a, w.a[-1] - self.keep_s))
        if cut > w.n // 2:
            for k, g in self.fine.items():
                rest = g.a[cut:].copy()
                self.fine[k] = _Grow(None if rest.ndim == 1 else rest.shape[1], rest.dtype)
                self.fine[k].extend(rest)

    def _finalize(self, acq, drain_s=0.0):
        """Close the acquisition: drain what is left (up to drain_s), close an open burst, write
        its _live.npz and the log line."""
        if acq.finalized:
            return
        t_end = time.perf_counter() + drain_s
        while not acq.est.idle() and time.perf_counter() < t_end:
            acq.est.work(0.5)
        acq.est.close_burst()
        self._export(acq)
        self._service_traces(force=True)  # before the raw shots are freed below
        self._over_flush()
        acq.finalized = True
        self.n_done += 1
        if acq is self.acq:
            self.status = (
                f"idle since {clock(self.now())} (last: {acq.meta.get('label', '')}, "
                f"{acq.stop_reason})"
            )
        path = self._npz_path(acq)
        if path:
            try:
                self._save_npz(acq, path)
                if self.echo:
                    print(f"[live] {path}")
            except Exception as err:
                print(f"[live] could not save {path}: {err!r}")
        # the raw shots and likelihood curves are no longer needed (~25 MB per 1e7-rep pass);
        # older acquisitions are dropped entirely when the next one starts
        acq.est._iq = _Grow(2, np.float32)
        acq.est._ll = _Grow(acq.est.rates.size, np.float64)

    def _npz_path(self, acq):
        fname = acq.meta.get("fname")
        if fname:
            f = str(fname)
            # a charge sweep acquires every bias into one file: one npz per bias (part V<k>)
            part = acq.meta.get("part")
            return (
                (f[: -len("_data.h5")] if f.endswith("_data.h5") else os.path.splitext(f)[0])
                + (f"_{part}" if part else "")
                + "_live.npz"
            )
        if self.log_dir:
            return os.path.join(self.log_dir, f"{acq.meta.get('label', 'acquisition')}_live.npz")
        return None

    def _save_npz(self, acq, path):
        s = acq.series
        models = [
            {
                k: (v.tolist() if isinstance(v, np.ndarray) else v)
                for k, v in m.items()
                if k not in ("P", "p0")
            }
            for m in acq.models
        ]
        np.savez(
            path,
            rep=s["rep"].a,
            wall=s["wall"].a,
            rate_fast_hz=s["rate_fast"].a,
            rate_slow_hz=s["rate_slow"].a,
            llr=s["llr"].a,
            p_high=s["p_high"].a,
            amp=s["amp"].a,
            model_rate_hz=s["model_rate"].a,
            model_index=s["model_index"].a,
            t0_wall=np.float64(acq.t0 if acq.t0 is not None else np.nan),
            rep_period_us=np.float64(acq.T_us),
            bin_reps=np.int64(acq.est.nb),
            options=json.dumps(self.opts, default=str),
            meta=json.dumps(acq.meta, default=str),
            models=json.dumps(models, default=float),
            bursts=json.dumps(acq.bursts, default=float),
            markers=json.dumps(acq.markers, default=float),
        )

    # -------------------------------------------------------------- events and log
    def _event(self, kind, wall, text, **details):
        ev = dict(kind=kind, wall=float(wall), text=text, **details)
        if self.acq is not None:
            ev.setdefault("file", self.acq.meta.get("fname"))
        self.events.append(ev)
        if self.echo and kind in ("burst", "marker", "model", "mismatch", "trace"):
            print(f"[live] {clock(wall, ms=True)} {text}")
        self._log(ev)

    def _log(self, ev):
        if not self.log_dir:
            return
        try:
            if self._log_path is None:
                os.makedirs(self.log_dir, exist_ok=True)
                day = time.strftime("%Y_%m_%d", time.localtime(ev["wall"]))
                self._log_path = os.path.join(self.log_dir, f"live_rate_log_{day}.jsonl")
            rec = dict(ev, time=clock(ev["wall"], ms=True))
            with open(self._log_path, "a", encoding="utf-8") as f:
                f.write(
                    json.dumps(
                        rec, default=lambda x: x.tolist() if isinstance(x, np.ndarray) else str(x)
                    )
                    + "\n"
                )
        except Exception as err:
            print(f"[live] log write failed: {err!r}")
            self.log_dir = None


# ---------------------------------------------------------------- window
class MonitorWindow:
    """The figure: rate strip chart, burst evidence, populations, session overview, events."""

    MAX_POINTS = 3000  # per strip-chart line; more bins are drawn as group medians (LLR: max)

    def __init__(self, core, plt):
        import matplotlib.dates as mdates  # after the backend choice in _make_window

        self.core, self.plt, self.mdates = core, plt, mdates
        self.paused = False
        self.closed = False
        self._epoch0 = mdates.date2num(datetime.datetime(1970, 1, 1))
        fig = self.fig = plt.figure(figsize=(14.5, 9.2))
        try:
            fig.canvas.manager.set_window_title("live switching rate")
        except Exception:
            pass
        gs = fig.add_gridspec(
            4,
            2,
            width_ratios=[4.3, 1.35],
            height_ratios=[2.3, 1.2, 1.1, 1.3],
            left=0.06,
            right=0.985,
            top=0.93,
            bottom=0.06,
            hspace=0.32,
            wspace=0.06,
        )
        self.ax_rate = fig.add_subplot(gs[0, 0])
        self.ax_llr = fig.add_subplot(gs[1, 0], sharex=self.ax_rate)
        self.ax_pop = fig.add_subplot(gs[2, 0], sharex=self.ax_rate)
        self.ax_amp = self.ax_pop.twinx()
        self.ax_over = fig.add_subplot(gs[3, 0])
        self.ax_text = fig.add_subplot(gs[:, 1])
        self.ax_text.axis("off")
        o = core.opts
        a = self.ax_rate
        (self.l_fast,) = a.plot(
            [], [], color="#7fb2e5", lw=0.7, label=f"{o['window_ms']:.0f} ms window"
        )
        (self.l_slow,) = a.plot(
            [], [], color="#0b4f9c", lw=2.0, label=f"{o['slow_window_ms'] / 1e3:.0f} s window"
        )
        (self.l_model,) = a.plot(
            [], [], color="0.35", lw=1.0, ls="--", label="calibrated (HMM on the last 10 s)"
        )
        self.band = None
        a.set_yscale("log")
        a.set_ylabel("switching rate [Hz]")
        a.grid(True, which="both", alpha=0.25)
        a.legend(loc="upper left", fontsize=8, ncol=3)
        (self.l_llr,) = self.ax_llr.plot([], [], color="k", lw=0.7)
        self.ax_llr.axhline(o["burst_llr"], color="#c0392b", ls="--", lw=1.0)
        self.ax_llr.set_ylabel(f"burst LLR [nats]\n(rate >= {o['burst_factor']:g}x)")
        self.ax_llr.grid(True, alpha=0.25)
        (self.l_p,) = self.ax_pop.plot([], [], color="#c39bd3", lw=0.5, alpha=0.6)
        (self.l_p1,) = self.ax_pop.plot([], [], color="#5b2c6f", lw=1.6)
        (self.l_amp,) = self.ax_amp.plot([], [], color="#d68910", lw=1.2)
        self.ax_pop.set_ylabel("P(high blob)\n(per bin, 1 s)", color="#5b2c6f")
        self.ax_amp.set_ylabel("|IQ| / median (1 s)", color="#d68910")
        self.ax_pop.set_ylim(-0.02, 1.02)
        self.ax_pop.grid(True, alpha=0.25)
        (self.l_over,) = self.ax_over.plot(
            [],
            [],
            color="#0b4f9c",
            lw=1.2,
            label=f"median of the 1 s rate per {o['overview_bin_s']:g} s",
        )
        (self.l_over_hi,) = self.ax_over.plot(
            [], [], color="#7fb2e5", lw=0.7, label="90th percentile"
        )
        self.ax_over.set_yscale("log")
        self.ax_over.set_ylabel("whole session\nrate [Hz]")
        self.ax_over.legend(loc="upper left", fontsize=7.5, ncol=2)
        self.ax_over.grid(True, which="both", alpha=0.25)
        fmt = mdates.DateFormatter("%H:%M:%S")
        for ax in (self.ax_rate, self.ax_llr, self.ax_pop, self.ax_over):
            ax.xaxis.set_major_formatter(fmt)
        for ax in (self.ax_rate, self.ax_llr):
            ax.tick_params(labelbottom=False)
        self.title = fig.text(0.06, 0.965, "", fontsize=11, weight="bold", va="center")
        self.sub = fig.text(0.06, 0.943, "", fontsize=9, va="center", color="0.25")
        self.side = self.ax_text.text(
            0.0,
            1.0,
            "",
            va="top",
            ha="left",
            fontsize=8.2,
            family="monospace",
            transform=self.ax_text.transAxes,
        )
        self._spans = {}  # id -> artists
        self.burst_fig = None  # the burst-trace window, opened at the first burst
        self._trace_seen = 0
        fig.canvas.mpl_connect("key_press_event", self._key)
        fig.canvas.mpl_connect("close_event", self._close)

    def _mt(self, wall):
        return self._epoch0 + (np.asarray(wall, dtype=float) + _TZ_S) / 86400.0

    def _key(self, event):
        k = (event.key or "").lower()
        if k in ("m", " "):
            self.core.mark()
        elif k == "p":
            self.paused = not self.paused
        elif k == "r":
            self.core.force_recal()
        elif k == "s":
            self.snapshot("manual")
        elif k == "b":
            self.show_traces(again=True)

    def _close(self, _event):
        self.closed = True

    # -------------------------------------------------------------- burst traces
    def _burst_figure(self):
        if self.burst_fig is None:
            fig = self.burst_fig = self.plt.figure(figsize=(13.5, 8.6))
            try:
                fig.canvas.manager.set_window_title("live burst trace")
            except Exception:
                pass
            fig.canvas.mpl_connect("key_press_event", self._key)
            fig.canvas.mpl_connect("close_event", self._burst_closed)
        return self.burst_fig

    def _burst_closed(self, event):
        if event.canvas.figure is self.burst_fig:
            self.burst_fig = None  # reopened at the next burst (or by key b)

    def show_traces(self, again=False):
        """Draw the burst traces computed since the last call in the burst-trace window and
        save each as png; again: redraw the latest (reopening a closed window)."""
        core = self.core
        new = core.trace_seq - self._trace_seen
        self._trace_seen = core.trace_seq
        todo = core.traces[-new:] if new > 0 else (core.traces[-1:] if again else [])
        del core.traces[:-1]  # only the newest stays (key b)
        for entry in todo:
            fig = self._burst_figure()
            try:
                live_burst.draw_burst_trace(
                    fig, entry["trace"], entry["title"], entry["subtitle"], entry["footer"]
                )
                if entry["png"] and not entry.get("saved"):
                    fig.savefig(entry["png"], dpi=100)
                    entry["saved"] = True
                    print(f"[live] burst trace {entry['png']}")
            except Exception as err:  # a trace must never stop the monitor
                print(f"[live] burst trace drawing failed: {err!r}")
            fig.canvas.draw_idle()

    def snapshot(self, reason):
        d = self.core.log_dir
        if not d:
            return None
        path = os.path.join(d, f"live_rate_{time.strftime('%Y_%m_%d_%H_%M_%S')}_{reason}.png")
        try:
            self.fig.savefig(path, dpi=110)
            print(f"[live] snapshot {path}")
        except Exception as err:
            print(f"[live] snapshot failed: {err!r}")
        return path

    def refresh(self):
        core = self.core
        now = core.now()
        acq = core.acq
        self.title.set_text(
            "LIVE switching rate"
            + (f"  Q{acq.meta.get('qubit', '?')}  {acq.meta.get('label', '')}" if acq else "")
            + ("   [PAUSED: p resumes]" if self.paused else "")
        )
        est = acq.est if acq is not None else None
        sub = core.status
        if est is not None and not acq.stopped:
            sub += f"  |  {est.status}"
            lag = est.backlog_reps * est.dt_s
            if lag > 2.0:
                sub += f"  |  analysis {lag:.0f} s behind"
        self.sub.set_text(sub)
        self.side.set_text(self._side_text(now))
        if not self.paused:
            self._draw_fine(now)
            self._draw_overview(now)
        self.fig.canvas.draw_idle()

    def _draw_fine(self, now):
        core, f = self.core, self.core.fine
        H = float(core.opts["history_s"])
        x0, x1 = now - H, now + 0.02 * H
        if f["wall"].n:
            w = f["wall"].a
            sel = slice(int(np.searchsorted(w, x0)), None)
            ws = w[sel]
            # at most ~MAX_POINTS per line: groups of g bins, median (max for the LLR, so a
            # one-bin spike survives); NaN between acquisitions so the lines break at gaps
            g = max(1, int(np.ceil(ws.size / self.MAX_POINTS)))
            m = (ws.size // g) * g
            off = ws.size - m  # drop the oldest few bins so the newest are always drawn

            def red(y, how=np.median):
                y = np.asarray(y, dtype=float)[off:]
                return y if g == 1 else how(y.reshape(-1, g), axis=1)

            wr = red(ws, np.mean)
            # as long as wr, also when no bin is in the window (np.r_[False, ...] would be 1)
            gap = np.zeros(wr.size, dtype=bool)
            gap[1:] = np.diff(wr) > 1.0 + g * core.opts["bin_ms"] * 1e-3
            x = self._mt(wr)

            def brk(y):
                y = np.array(y, dtype=float)
                y[gap] = np.nan
                return y

            rf, rs = f["rate_fast"].a[sel], f["rate_slow"].a[sel]
            self.l_fast.set_data(x, brk(red(rf[:, 0])))
            self.l_slow.set_data(x, brk(red(rs[:, 0])))
            self.l_model.set_data(x, brk(red(f["model_rate"].a[sel])))
            if self.band is not None:
                self.band.remove()
            lo, hi = brk(red(rs[:, 1])), brk(red(rs[:, 2]))
            self.band = self.ax_rate.fill_between(x, lo, hi, color="#0b4f9c", alpha=0.15, lw=0)
            self.l_llr.set_data(x, brk(red(f["llr"].a[sel], np.max)))
            k = max(1, int(round(core.opts["slow_window_ms"] / core.opts["bin_ms"])))

            def smooth(y):  # running mean over the slow window, normalised at the edges
                if y.size < 2:
                    return y
                kern = np.ones(min(k, y.size))
                return np.convolve(y, kern, "same") / np.convolve(np.ones_like(y), kern, "same")

            p = f["p_high"].a[sel]
            self.l_p.set_data(x, brk(red(p)))
            self.l_p1.set_data(x, brk(red(smooth(p))))
            amp = f["amp"].a[sel]
            med = np.median(amp) if amp.size else 1.0
            self.l_amp.set_data(x, brk(red(smooth(amp)) / (med if med else 1.0)))
            vals = np.r_[rf[:, 0], rs[:, 0]]
            vals = vals[np.isfinite(vals)]
            if vals.size:
                lo_y = max(10.0, 10 ** np.floor(np.log10(max(np.min(vals), 10.0))))
                hi_y = min(3e4, 10 ** np.ceil(np.log10(max(np.max(vals), 100.0))))
                self.ax_rate.set_ylim(lo_y, hi_y)
            llr = f["llr"].a[sel]
            llr = llr[np.isfinite(llr)]
            top = max(core.opts["burst_llr"] * 1.4, float(llr.max()) * 1.1 if llr.size else 0)
            self.ax_llr.set_ylim(-5, top)
            if amp.size:
                a = smooth(amp) / (med if med else 1.0)
                self.ax_amp.set_ylim(
                    min(0.7, float(np.min(a)) - 0.05), max(1.3, float(np.max(a)) + 0.05)
                )
        self.ax_rate.set_xlim(self._mt(x0), self._mt(x1))
        self._draw_events(x0, x1)
        for art in getattr(self, "_mismatch_arts", []):
            art.remove()
        self._mismatch_arts = []
        for wa, wb in core.mismatch_spans.values():
            wb = now if wb is None else wb
            if wb >= x0 and wa <= x1:
                self._mismatch_arts.append(
                    self.ax_rate.axvspan(
                        self._mt(wa),
                        self._mt(wb),
                        facecolor="none",
                        edgecolor="#e67e22",
                        hatch="///",
                        lw=0,
                        alpha=0.6,
                    )
                )

    def _draw_events(self, x0, x1):
        """Burst spans (red; orange when suspect; drawn at least history_s / 250 wide so a
        10 ms burst stays visible) and markers (green) inside the strip chart."""
        min_w = float(self.core.opts["history_s"]) / 250.0
        live = set()
        for i, ev in enumerate(self.core.events):
            if ev["kind"] not in ("burst", "marker"):
                continue
            t_a = ev.get("wall_start", ev["wall"])
            t_b = ev.get("wall_end", ev["wall"])
            if t_b < x0 or t_a > x1:
                continue
            live.add(i)
            if i in self._spans:
                continue
            arts = []
            for ax in (self.ax_rate, self.ax_llr, self.ax_pop):
                if ev["kind"] == "burst":
                    color = "#e67e22" if ev.get("suspect") else "#c0392b"
                    width = max(t_b - t_a, min_w)
                    arts.append(
                        ax.axvspan(
                            self._mt(t_a), self._mt(t_a + width), color=color, alpha=0.3, lw=0
                        )
                    )
                else:
                    arts.append(ax.axvline(self._mt(ev["wall"]), color="#1e8449", lw=1.4))
            if ev["kind"] == "marker":
                arts.append(
                    self.ax_rate.text(
                        self._mt(ev["wall"]),
                        0.98,
                        ev["text"] + " ",
                        transform=self.ax_rate.get_xaxis_transform(),
                        color="#1e8449",
                        fontsize=8.5,
                        va="top",
                        ha="right",
                        rotation=90,
                        weight="bold",
                    )
                )
            self._spans[i] = arts
        for i in list(self._spans):
            if i not in live:
                for art in self._spans.pop(i):
                    art.remove()

    def _draw_overview(self, now):
        o = self.core.over
        start = self.core.session_start or now
        if o["wall"].n:
            x = self._mt(o["wall"].a)
            self.l_over.set_data(x, o["rate"].a)
            self.l_over_hi.set_data(x, o["rate_hi"].a)
            vals = np.r_[o["rate"].a, o["rate_hi"].a]
            vals = vals[np.isfinite(vals) & (vals > 0)]
            if vals.size:
                self.ax_over.set_ylim(max(10.0, 0.7 * vals.min()), min(3e4, 1.5 * vals.max()))
        self.ax_over.set_xlim(self._mt(start), self._mt(max(now, start + 60.0)))
        for coll in getattr(self, "_over_marks", []):
            coll.remove()
        self._over_marks = []
        evs = [e for e in self.core.events if e["kind"] in ("burst", "marker")]
        for kind, color in (("burst", "#c0392b"), ("marker", "#1e8449")):
            ts = [e.get("wall_start", e["wall"]) for e in evs if e["kind"] == kind]
            if ts:
                self._over_marks.append(
                    self.ax_over.vlines(
                        self._mt(ts),
                        0,
                        1,
                        transform=self.ax_over.get_xaxis_transform(),
                        color=color,
                        lw=1.2,
                        alpha=0.8,
                    )
                )

    def _side_text(self, now):
        core = self.core
        lines = [f"now {clock(now)}", ""]
        acq = core.acq
        if acq is not None:
            est = acq.est
            m = est.model
            n = acq.offset + est.n_received
            lines += [
                f"file  {acq.meta.get('label', '')[-26:]}",
                f"reps  {n:,} / {int(acq.meta.get('shots') or 0):,}",
                f"bin   {est.nb} reps = {est.bin_s * 1e3:.1f} ms",
            ]
            if m is not None:
                lines += [
                    f"model {m['index']}: {m['rate_hz']:.0f} Hz",
                    f"  g01 {m['g01_hz']:.0f} / g10 {m['g10_hz']:.0f} Hz",
                ]
            if est.rate_slow.n:
                r, lo, hi = est.rate_slow.a[-1]
                lines.append(f"1 s rate {r:.0f} Hz ({lo:.0f}-{hi:.0f})")
            if est.rate_fast.n:
                lines.append(f"fast rate {est.rate_fast.a[-1, 0]:.0f} Hz")
        lines += ["", "events (newest first):"]
        syms = {"burst": "!!", "marker": ">>", "model": "  ", "start": "--", "mismatch": " ~"}
        evs = [e for e in core.events if e["kind"] in syms]
        for e in evs[::-1][:16]:
            sym = syms[e["kind"]]
            lines.append(f"{sym} {clock(e['wall'])} {e['text'][:30]}")
        lines += [
            "",
            "keys: m/space marker",
            "      p pause  r recal",
            "      s snapshot",
            "      b last burst trace" if core.opts["burst_trace"] else "  (burst traces off)",
        ]
        if core.log_dir:
            lines += ["", "log + snapshots in", f" {str(core.log_dir)[-34:]}"]
        return "\n".join(lines)


# ---------------------------------------------------------------- loops
def _pump(plt, window, seconds):
    if window is not None and not window.closed:
        plt.pause(seconds)
    else:
        time.sleep(seconds)


def _service(core, window, last_draw, budget_s=0.3):
    """One round: estimator work, new burst traces, due snapshots, a redraw every refresh_s."""
    core.work(budget_s)
    window.show_traces()
    now = time.time()
    due = [s for s in core.snapshots_due if s[0] <= now]
    if due:
        core.snapshots_due = [s for s in core.snapshots_due if s[0] > now]
        window.refresh()
        window.snapshot(due[-1][1])
    if not window.closed and now - last_draw >= core.opts["refresh_s"]:
        window.refresh()
        return now
    return last_draw


def _make_window(core, headless):
    """(pyplot, MonitorWindow); headless draws on Agg (snapshots only, no screen)."""
    import matplotlib  # the backend must be chosen before pyplot is imported

    if headless:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    free_single_keys(matplotlib)  # s, p, r, q, l, ... are the monitor's keys
    window = MonitorWindow(core, plt)
    if not headless:
        plt.show(block=False)
    return plt, window


def serve_stdin(options, headless=False):
    """Monitor-process main: read pickled messages from stdin until EOF, then keep the window
    open until it is closed by hand (headless: exit at EOF)."""
    core = MonitorCore(options)
    plt, window = _make_window(core, headless)
    q = queue.Queue()
    stdin_reader(q)
    last_draw = 0.0
    while True:
        t_end = time.perf_counter() + 0.05
        while time.perf_counter() < t_end:
            try:
                core.handle(q.get_nowait())
            except queue.Empty:
                break
        last_draw = _service(core, window, last_draw)
        if core.eof:
            if core.acq is not None and not core.acq.finalized:
                core._finalize(core.acq, drain_s=30.0)
                window.refresh()
                window.show_traces()
            if headless or window.closed:
                break  # interactive: the window stays up after the session until closed
        elif window.closed and not headless:
            break  # closed by hand: the link reopens it at the next acquisition
        _pump(plt, None if headless else window, 0.02)
    if core.acq is not None and not core.acq.finalized:
        core._finalize(core.acq, drain_s=5.0)


def _file_wall(path):
    """Unix time of a data file from its name stamp (..._YYYY_MM_DD_HH_MM_SS_data.h5)."""
    m = re.search(r"(\d{4})_(\d{2})_(\d{2})_(\d{2})_(\d{2})_(\d{2})", os.path.basename(path))
    if not m:
        return time.time()
    return time.mktime(time.strptime("_".join(m.groups()), "%Y_%m_%d_%H_%M_%S"))


def load_replay(path, start_s=0.0, duration_s=None):
    """(iu, qu, rep_period_us, read tag) of a saved UndrivenSingleShot file's first read."""
    with h5py.File(path, "r") as f:
        T = float(np.asarray(f["scheduled_rep_period_us"]))
        tag = str(int(np.atleast_1d(np.asarray(f["read_indices"]))[0]))
        key_i = next(k for k in (f"i_raw{tag}", f"V0_i_raw{tag}", "shots_i") if k in f)
        key_q = key_i.replace("i_raw", "q_raw").replace("shots_i", "shots_q")
        a = int(start_s / (T * 1e-6))
        b = None if duration_s is None else a + int(duration_s / (T * 1e-6))
        return np.asarray(f[key_i][a:b], np.float32), np.asarray(f[key_q][a:b], np.float32), T, tag


def replay(
    path, options=None, speed=1.0, start_s=0.0, duration_s=None, bursts=(), headless=False, out=None
):
    """Feed a saved file through the monitor at `speed` x real time (0: as fast as possible).

    bursts: (t_s, dur_ms) windows whose reps are shuffled (switching made infinitely fast,
    populations kept), each with a marker at its start, to see what a burst looks like.
    """
    iu, qu, T, tag = load_replay(path, start_s, duration_s)
    dt = T * 1e-6
    rng = np.random.default_rng(0)
    for t_s, dur_ms in bursts:
        a, b = int(t_s / dt), int((t_s + dur_ms * 1e-3) / dt)
        perm = a + rng.permutation(b - a)
        iu[a:b], qu[a:b] = iu[perm], qu[perm]
    out = out or os.path.join(os.environ.get("TEMP", "/tmp"), "live_rate_replay")
    os.makedirs(out, exist_ok=True)
    core = MonitorCore(dict(options or {}, log_dir=out))
    plt, window = _make_window(core, headless)
    wall0 = _file_wall(path) + start_s
    label = os.path.basename(path).replace("_data.h5", "") + "_replay"
    core.handle(
        dict(
            kind="start",
            label=label,
            fname=None,
            qubit=tag,
            bias_v=None,
            rep_period_us=T,
            shots=iu.size,
            wall=wall0,
        )
    )
    marks = sorted((t_s, f"injected {dur_ms:g} ms") for t_s, dur_ms in bursts)
    chunk = max(1, int(0.1 / dt))
    real0 = time.time()
    n, last_draw = 0, 0.0
    while n < iu.size:
        due = iu.size if speed <= 0 else min(iu.size, int((time.time() - real0) * speed / dt))
        while n < due:
            k = min(chunk, due - n)
            core.handle(
                dict(
                    kind="chunk",
                    n0=n,
                    iu=iu[n : n + k],
                    qu=qu[n : n + k],
                    wall=wall0 + (n + k) * dt,
                )
            )
            n += k
            while marks and marks[0][0] <= n * dt:
                t_s, text = marks.pop(0)
                core.mark(text, wall=wall0 + t_s)
            if speed <= 0:
                core.work(1.0)
        last_draw = _service(core, window, last_draw)
        if window.closed:
            break
        _pump(plt, None if headless else window, 0.01)
    core.handle(dict(kind="stop", n=n, wall=wall0 + n * dt, reason="end of file"))
    while not core.acq.finalized:
        core.work(1.0)
    core.last_data_wall, core.last_data_real = wall0 + n * dt, time.time()
    window.refresh()
    window.show_traces()
    window.snapshot("replay_end")
    if not headless and not window.closed:
        plt.show(block=True)
    return core


def _parse_burst(text):
    t_s, dur_ms = text.split(":")
    return float(t_s), float(dur_ms)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--stdin", action="store_true", help="monitor process of a LiveRateLink")
    p.add_argument("--options", default="{}", help="JSON options (see DEFAULTS)")
    p.add_argument("--replay", metavar="DATA_H5", help="replay a saved UndrivenSingleShot file")
    p.add_argument("--speed", type=float, default=1.0, help="replay speed (0: as fast as possible)")
    p.add_argument("--start-s", type=float, default=0.0, help="replay from this time in the file")
    p.add_argument("--duration-s", type=float, default=None, help="replay this many seconds")
    p.add_argument(
        "--burst",
        action="append",
        default=[],
        type=_parse_burst,
        metavar="T_S:DUR_MS",
        help="inject a burst (reps shuffled) at T_S for DUR_MS",
    )
    p.add_argument("--out", default=None, help="replay output folder (log, snapshots, npz)")
    p.add_argument("--headless", action="store_true", help="no window (Agg); snapshots only")
    args = p.parse_args(argv)
    options = json.loads(args.options)
    if args.stdin:
        serve_stdin(options, headless=args.headless)
    elif args.replay:
        core = replay(
            args.replay,
            options,
            args.speed,
            args.start_s,
            args.duration_s,
            args.burst,
            args.headless,
            args.out,
        )
        for e in core.events:
            if e["kind"] in ("burst", "marker", "model"):
                print(f"{clock(e['wall'], ms=True)} {e['kind']:6s} {e['text']}")
    else:
        p.print_help()


if __name__ == "__main__":
    main()
