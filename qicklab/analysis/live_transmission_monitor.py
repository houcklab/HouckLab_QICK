"""Live transmission window: |S21| of a CavitySpecFF sweep as its points come in, beside the
sweeps before it (waterfall and dip drift).

docs/experiments/transmission_fit.md#live-plot. The acquisition side is LiveTransmissionLink
(qicklab.analysis.live_link.LiveLink), started by the transmission steps' ``live_plot=True``.
Messages (pickled dicts):

    {"kind": "start", "label", "fname", "fpts_mhz", "lo_mhz", "bias_v", "reps", "rounds",
     "gain", "wall"}                                one sweep (fpts_mhz: its grid, IF axis)
    {"kind": "point", "i", "I", "Q", "wall"}        one frequency point, first ADC
    {"kind": "stop", "reason", "wall"}
    {"kind": "fit", "failed", "f_min_mhz", "f0_mhz", "kappa_mhz", "qint", "qext", "wall"}
    {"kind": "note", "text", "wall"}                e.g. the carry-over verdict

Only what the window shows; the measurement files are written by the experiment as always.
Replay saved files through the same window:
``python -m qicklab.analysis.live_transmission_monitor --replay <..._data.h5> [more ...]``.
"""

import argparse
import glob
import json
import os
import queue
import re
import tempfile
import time

import h5py
import numpy as np

from qicklab.analysis.live_link import LiveLink, clock, free_single_keys, shared_link, stdin_reader

DEFAULTS = dict(
    previous=3,  # earlier sweeps of the same resonator drawn faded under the current one
    max_rows=80,  # sweeps kept per resonator (waterfall rows, dip drift)
    refresh_s=0.25,  # redraw period while points arrive
    snapshot_dir=None,  # None: the folder of the latest sweep's data file
)


# ---------------------------------------------------------------- acquisition side
class LiveTransmissionLink(LiveLink):
    """Handle of the live transmission window, owned by CavitySpecFF(live=...)."""

    module = "qicklab.analysis.live_transmission_monitor"
    title = "live transmission window"


def transmission_link(options=None):
    """The session's LiveTransmissionLink (one window per Python process), started if needed."""
    return shared_link(LiveTransmissionLink, options)


# ---------------------------------------------------------------- window side
class Sweep:
    """One CavitySpecFF sweep: its grid (absolute MHz), the points so far, its fit and notes."""

    def __init__(self, meta, number):
        self.meta = meta
        self.number = number  # 1, 2, ... in this window
        self.lo_mhz = float(meta.get("lo_mhz") or 0.0)
        self.f_mhz = np.asarray(meta["fpts_mhz"], dtype=float) + self.lo_mhz
        n = self.f_mhz.size
        self.i = np.full(n, np.nan)
        self.q = np.full(n, np.nan)
        self.n = 0  # points received
        self.wall0 = float(meta.get("wall", time.time()))
        self.wall_last = self.wall0
        self.fit = None
        self.notes = []
        self.reason = None  # None while acquiring
        self.group = None  # its Resonator, set by TransmissionCore
        self.visit = None  # 1, 2, ... among that resonator's sweeps

    @property
    def center(self):
        return float(self.f_mhz.mean()) if self.f_mhz.size else 0.0

    @property
    def half_span(self):
        return float(np.ptp(self.f_mhz)) / 2 if self.f_mhz.size else 0.0

    def add(self, msg):
        k = int(msg["i"])
        if 0 <= k < self.f_mhz.size:
            self.i[k], self.q[k] = float(msg["I"]), float(msg["Q"])
            self.n += 1
            self.wall_last = float(msg.get("wall", time.time()))

    @property
    def db(self):
        with np.errstate(divide="ignore", invalid="ignore"):
            y = 20 * np.log10(np.hypot(self.i, self.q))
        y[~np.isfinite(y)] = np.nan
        return y

    def raw_dip(self):
        """(MHz, dB) of the lowest point so far, or None."""
        y = self.db
        if not np.isfinite(y).any():
            return None
        k = int(np.nanargmin(y))
        return float(self.f_mhz[k]), float(y[k])

    def fit_min(self):
        """Absolute MHz of the fitted dip, or None."""
        if self.fit is None or self.fit.get("failed"):
            return None
        return float(self.fit["f_min_mhz"]) + self.lo_mhz

    def dip(self):
        """(MHz, "fit" | "raw") of the dip to track, or None."""
        f = self.fit_min()
        if f is not None:
            return f, "fit"
        raw = self.raw_dip()
        return None if raw is None else (raw[0], "raw")

    def s_per_point(self):
        return (self.wall_last - self.wall0) / self.n if self.n else float("nan")

    def qubit(self):
        m = re.search(r"[\\/]Q(\d+)[\\/]", str(self.meta.get("fname") or ""))
        return int(m.group(1)) if m else None


class Resonator:
    """The sweeps of one resonator: a qubit loop interleaves several, each with its own grid,
    waterfall and drift reference."""

    def __init__(self, key, label, index, center, half_span):
        self.key, self.label = key, label
        self.index = index  # 0, 1, ... in order of first appearance (its colour)
        self.center, self.half_span = center, half_span
        self.visits = 0


class TransmissionCore:
    """The window's state, fed message by message (no drawing)."""

    def __init__(self, options=None):
        self.opts = dict(DEFAULTS)
        self.opts.update({k: v for k, v in (options or {}).items() if v is not None})
        self.sweeps = []
        self.groups = {}  # key -> Resonator, in order of first appearance
        self.n_started = 0
        self.eof = False
        self.version = 0  # bumped on every change: the window redraws only then

    @property
    def current(self):
        return self.sweeps[-1] if self.sweeps else None

    def _resonator_of(self, sweep):
        """The sweep's Resonator: by qubit (Q<n> in the data path), else by a grid that overlaps
        an earlier unlabelled one."""
        q = sweep.qubit()
        if q is not None:
            key, label = f"Q{q}", f"Q{q}"
        else:
            key = label = None
            for g in self.groups.values():
                near = abs(g.center - sweep.center) <= max(g.half_span, sweep.half_span)
                if g.key.startswith("@") and near:
                    key, label = g.key, g.label
                    break
            if key is None:
                key, label = f"@{sweep.center:.3f}", f"{sweep.center:.0f}"
        if key not in self.groups:
            self.groups[key] = Resonator(
                key, label, len(self.groups), sweep.center, sweep.half_span
            )
        return self.groups[key]

    def resonator_sweeps(self, group):
        return [s for s in self.sweeps if s.group is group]

    def handle(self, msg):
        kind = msg.get("kind")
        cur = self.current
        if kind == "start":
            self.n_started += 1
            s = Sweep(dict(msg), self.n_started)
            g = s.group = self._resonator_of(s)
            g.visits += 1
            s.visit = g.visits
            self.sweeps.append(s)
            mine = self.resonator_sweeps(g)
            old = mine[: max(0, len(mine) - int(self.opts["max_rows"]))]
            if old:
                self.sweeps = [x for x in self.sweeps if not any(x is o for o in old)]
        elif kind == "point" and cur is not None and cur.reason is None:
            cur.add(msg)
        elif kind == "stop" and cur is not None:
            cur.reason = str(msg.get("reason", "done"))
        elif kind == "fit" and cur is not None:
            cur.fit = dict(msg)
        elif kind == "note" and cur is not None:
            cur.notes.append(str(msg.get("text", "")))
        elif kind == "eof":
            self.eof = True
        else:
            return
        self.version += 1

    def drift(self, group):
        """[(visit, dip MHz, "fit" | "raw", kHz from the first kept dip)] of one resonator."""
        rows = [(s.visit, *s.dip()) for s in self.resonator_sweeps(group) if s.dip() is not None]
        if not rows:
            return []
        ref = rows[0][1]
        return [(v, f, how, (f - ref) * 1e3) for v, f, how in rows]

    def status(self):
        cur = self.current
        if cur is None:
            return "waiting for the first sweep"
        n_all = cur.f_mhz.size
        name = f"sweep {cur.number} ({cur.group.label} visit {cur.visit})"
        if cur.reason is None:
            left = (n_all - cur.n) * cur.s_per_point()
            eta = f", about {left:.0f} s left" if np.isfinite(left) else ""
            return f"{name}: point {cur.n}/{n_all}{eta}"
        if self.eof:
            return f"session ended; last {name} {cur.reason}"
        return f"{name} {cur.reason}; waiting for the next one"


def _edges(f):
    """Cell edges around grid points f (for the waterfall rows)."""
    if f.size == 1:
        return np.array([f[0] - 0.001, f[0] + 0.001])
    mid = (f[:-1] + f[1:]) / 2
    return np.r_[f[0] - (mid[0] - f[0]), mid, f[-1] + (f[-1] - mid[-1])]


class TransmissionWindow:
    """The figure: current trace (+ faded earlier ones of the same resonator), waterfall of that
    resonator's sweeps, dip drift of every resonator (each from its own first dip, one colour
    each), and a text column. Keys: p pause the drawing, s snapshot."""

    def __init__(self, core, plt):
        import matplotlib

        self.core, self.plt = core, plt
        self.paused = False
        self.closed = False
        self.drawn_version = -1
        self.meshes = {}  # sweep number -> QuadMesh (the current resonator's rows only)
        self.dr_lines = {}  # resonator key -> (path, fit markers, raw markers)
        self.colors = matplotlib.colormaps["tab10"].colors
        self.Line2D = matplotlib.lines.Line2D
        fig = self.fig = plt.figure(figsize=(13.5, 8.5))
        try:
            fig.canvas.manager.set_window_title("Live transmission")
        except Exception:
            pass
        gs = fig.add_gridspec(
            2, 2, width_ratios=[3.3, 1], height_ratios=[1.1, 1], hspace=0.28, wspace=0.08
        )
        self.ax_tr = fig.add_subplot(gs[0, 0])
        self.ax_wf = fig.add_subplot(gs[1, 0])
        self.ax_dr = fig.add_subplot(gs[1, 1], sharey=self.ax_wf)
        self.ax_tx = fig.add_subplot(gs[0, 1])
        self.ax_tx.axis("off")
        fig.subplots_adjust(left=0.07, right=0.97, top=0.93, bottom=0.07)

        a = self.ax_tr
        self.l_prev = [
            a.plot([], [], color=str(0.55 + 0.12 * k), lw=1.0, zorder=1)[0]
            for k in range(int(core.opts["previous"]))
        ]
        (self.l_cur,) = a.plot([], [], ".-", color="#0b4f9c", lw=1.3, ms=3.5, zorder=3)
        (self.l_now,) = a.plot([], [], "o", color="#e67e22", ms=7, zorder=4)
        self.v_raw = a.axvline(np.nan, color="#2e86c1", ls=":", lw=1.4, label="lowest point")
        self.v_fit = a.axvline(np.nan, color="#c0392b", ls="--", lw=1.4, label="fit minimum")
        a.set_ylabel("|S21| [dB]")
        a.set_xlabel("probe frequency [MHz]")
        a.grid(alpha=0.3)
        a.legend(loc="lower right", fontsize=8)

        self.cmap = matplotlib.colormaps["viridis"]
        self.norm = matplotlib.colors.Normalize(-10, 1)
        self.sm = matplotlib.cm.ScalarMappable(norm=self.norm, cmap=self.cmap)
        self.cbar = fig.colorbar(self.sm, ax=self.ax_wf, pad=0.01, fraction=0.04)
        self.cbar.set_label("|S21| - sweep median [dB]")
        (self.l_wf_dip,) = self.ax_wf.plot([], [], "x", color="w", ms=5, mew=1.2)
        self.ax_wf.set_xlabel("probe frequency [MHz]")
        self.ax_wf.set_ylabel("visit # (per resonator)")
        self.ax_wf.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))

        self.ax_dr.axvline(0, color="0.6", lw=0.8)
        self.ax_dr.set_xlabel("dip - its first [kHz]")
        self.ax_dr.set_title("filled: fit   open: lowest point", fontsize=7, color="0.35")
        self.ax_dr.tick_params(labelleft=False)
        self.ax_dr.grid(alpha=0.3)

        self.title = fig.text(0.07, 0.965, "", fontsize=11, weight="bold", va="center")
        self.sub = fig.text(0.07, 0.943, "", fontsize=9, va="center", color="0.25")
        self.side = self.ax_tx.text(
            0.02, 1.0, "", va="top", ha="left", family="monospace", fontsize=8.2
        )
        fig.canvas.mpl_connect("key_press_event", self._on_key)
        fig.canvas.mpl_connect("close_event", self._on_close)

    # ------------------------------------------------------------ events
    def _on_key(self, event):
        if event.key == "p":
            self.paused = not self.paused
            self.refresh(force=True)
        elif event.key == "s":
            self.snapshot("key")

    def _on_close(self, _event):
        self.closed = True

    def snapshot(self, reason):
        cur = self.core.current
        folder = self.core.opts.get("snapshot_dir")
        if not folder and cur is not None and cur.meta.get("fname"):
            folder = os.path.dirname(str(cur.meta["fname"]))
        folder = folder or os.getcwd()
        path = os.path.join(folder, f"live_transmission_{time.strftime('%H_%M_%S')}_{reason}.png")
        try:
            os.makedirs(folder, exist_ok=True)
            self.fig.savefig(path, dpi=110)
            print(f"[live] snapshot {path}")
        except Exception as err:
            print(f"[live] snapshot failed: {err!r}")
        return path

    # ------------------------------------------------------------ drawing
    def refresh(self, force=False):
        core = self.core
        cur = core.current
        self.title.set_text(
            "LIVE transmission"
            + (f"  {cur.group.label}  {cur.meta.get('label', '')}" if cur is not None else "")
            + ("   [PAUSED: p resumes]" if self.paused else "")
        )
        self.sub.set_text(core.status())
        self.side.set_text(self._side_text())
        if not self.paused and (force or core.version != self.drawn_version):
            self._draw_trace()
            self._draw_waterfall()
            self.drawn_version = core.version
        self.fig.canvas.draw_idle()

    def _draw_trace(self):
        cur = self.core.current
        if cur is None:
            return
        mine = self.core.resonator_sweeps(cur.group)
        earlier = mine[-1 - len(self.l_prev) : -1][::-1]
        ys = [cur.db]
        for k, line in enumerate(self.l_prev):
            if k < len(earlier):
                line.set_data(earlier[k].f_mhz, earlier[k].db)
                ys.append(earlier[k].db)
            else:
                line.set_data([], [])
        self.l_cur.set_data(cur.f_mhz, cur.db)
        got = np.flatnonzero(np.isfinite(cur.db))
        if got.size:
            k = got[-1] if cur.reason is None else got[0]
            self.l_now.set_data([cur.f_mhz[k]] if cur.reason is None else [], [cur.db[k]][:1])
        raw = cur.raw_dip()
        self.v_raw.set_xdata([raw[0], raw[0]] if raw else [np.nan, np.nan])
        f_fit = cur.fit_min()
        self.v_fit.set_xdata([f_fit, f_fit] if f_fit is not None else [np.nan, np.nan])
        y = np.concatenate([v[np.isfinite(v)] for v in ys]) if ys else np.zeros(0)
        if y.size:
            pad = max(0.5, 0.06 * (y.max() - y.min()))
            self.ax_tr.set_ylim(y.min() - pad, y.max() + pad)
        self.ax_tr.set_xlim(cur.f_mhz.min(), cur.f_mhz.max())

    def color(self, group):
        return self.colors[group.index % len(self.colors)]

    def _draw_waterfall(self):
        core = self.core
        cur = core.current
        if cur is None:
            return  # the window opens before the first sweep starts
        # the current resonator's sweeps only: the others sit on other grids
        sweeps = core.resonator_sweeps(cur.group)
        live = {s.number for s in sweeps}
        for num in [n for n in self.meshes if n not in live]:
            self.meshes.pop(num).remove()
        values = []
        for s in sweeps:
            c = s.db - (np.nanmedian(s.db) if np.isfinite(s.db).any() else 0.0)
            values.append(c[np.isfinite(c)])
            if s.number in self.meshes and s.reason is not None and s is not cur:
                continue  # a finished row never changes
            if s.number in self.meshes:
                self.meshes.pop(s.number).remove()
            self.meshes[s.number] = self.ax_wf.pcolormesh(
                _edges(s.f_mhz),
                [s.visit - 0.5, s.visit + 0.5],
                np.ma.masked_invalid(c[None, :]),
                cmap=self.cmap,
                norm=self.norm,
                shading="flat",
            )
        v = np.concatenate(values) if values else np.zeros(0)
        if v.size:
            lo, hi = np.percentile(v, [1, 99])
            self.norm.vmin, self.norm.vmax = min(lo, -1.0), max(hi, 0.5)
            self.cbar.update_normal(self.sm)
        self.ax_wf.set_xlim(min(s.f_mhz.min() for s in sweeps), max(s.f_mhz.max() for s in sweeps))
        self.ax_wf.set_title(
            f"{cur.group.label} waterfall", fontsize=8, color=self.color(cur.group), loc="left"
        )
        visits = [s.visit for s in core.sweeps]  # shared with the drift panel: every resonator
        self.ax_wf.set_ylim(min(visits) - 0.5, max(visits) + 0.5)
        rows = [(s.visit, s.dip()) for s in sweeps if s.dip() is not None]
        self.l_wf_dip.set_data([d[0] for _, d in rows], [n for n, _ in rows])
        self._draw_drift()

    def _draw_drift(self):
        """Every resonator's dip against its own first kept dip [kHz], one colour each."""
        core, cur = self.core, self.core.current
        xs, new = [], False
        for g in core.groups.values():
            rows = core.drift(g)
            if g.key not in self.dr_lines:
                if not rows:
                    continue
                c = self.color(g)
                self.dr_lines[g.key] = (
                    self.ax_dr.plot([], [], "-", color=c, lw=0.8, alpha=0.6)[0],
                    self.ax_dr.plot([], [], "o", color=c, ms=4)[0],
                    self.ax_dr.plot([], [], "o", mfc="none", color=c, ms=4)[0],
                )
                new = True
            path, fit, raw = self.dr_lines[g.key]
            path.set_data([r[3] for r in rows], [r[0] for r in rows])
            path.set_linewidth(1.6 if g is cur.group else 0.8)
            fit.set_data(
                [r[3] for r in rows if r[2] == "fit"], [r[0] for r in rows if r[2] == "fit"]
            )
            raw.set_data(
                [r[3] for r in rows if r[2] == "raw"], [r[0] for r in rows if r[2] == "raw"]
            )
            xs += [r[3] for r in rows]
        if new:
            keys = [g.key for g in core.groups.values() if g.key in self.dr_lines]
            handles = [
                self.Line2D([], [], marker="o", lw=0, color=self.color(core.groups[k]))
                for k in keys
            ]
            labels = [core.groups[k].label for k in keys]
            self.ax_dr.legend(handles, labels, loc="upper right", fontsize=7)
        if xs:
            span = max(10.0, 1.15 * np.abs(xs).max())
            self.ax_dr.set_xlim(-span, span)

    def _side_text(self):
        core = self.core
        cur = core.current
        lines = [f"now {clock(time.time())}", ""]
        if cur is not None:
            m = cur.meta
            stamp = re.search(r"\d{4}(_\d{2}){5}", str(m.get("label", "")))
            lines.append(f"sweep {cur.number}" + (f"  ({stamp.group(0)})" if stamp else ""))
            if m.get("bias_v") is not None:
                lines.append(f"bias  {1e3 * float(m['bias_v']):.3f} mV")
            lines.append(f"reps {m.get('reps')} x rounds {m.get('rounds')}, gain {m.get('gain')}")
            lines.append(f"points {cur.n}/{cur.f_mhz.size}, {cur.s_per_point():.2f} s each")
            raw = cur.raw_dip()
            if raw:
                lines.append(f"lowest {raw[0]:.4f} MHz, {raw[1]:.1f} dB")
            if cur.fit is not None:
                if cur.fit.get("failed"):
                    lines.append("hanger fit failed")
                else:
                    ft = cur.fit
                    k = ft["kappa_mhz"]
                    lines += [
                        f"fit min {cur.fit_min():.4f} MHz",
                        f"kappa {k:.2f} MHz" if k >= 1 else f"kappa {1e3 * k:.0f} kHz",
                        f"Qi {ft['qint']:.3g}  Qc {ft['qext']:.3g}",
                    ]
            lines += [f"> {t[:34]}" for t in cur.notes[-2:]]
        if len(core.groups) > 1:
            lines += ["", "drift from each first dip:"]
            for g in core.groups.values():
                rows = core.drift(g)
                if rows:
                    _, f, how, dk = rows[-1]
                    lines.append(f"{g.label:<4}{f:.4f} {dk:+7.0f} kHz n={len(rows)}")
        lines += ["", "sweeps (newest first):"]
        for s in core.sweeps[::-1][: 14 if len(core.groups) < 2 else 10]:
            d = s.dip()
            dip = f"{d[0]:.4f} {d[1]}" if d else "-"
            lines.append(f"#{s.number:<3d}{s.group.label:<4}{clock(s.wall0)} {dip}")
        lines += ["", "keys: p pause  s snapshot"]
        return "\n".join(lines)


def _make_window(core, headless):
    """(pyplot, TransmissionWindow); headless draws on Agg (snapshots only, no screen)."""
    import matplotlib  # the backend must be chosen before pyplot is imported

    if headless:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    free_single_keys(matplotlib)
    window = TransmissionWindow(core, plt)
    if not headless:
        plt.show(block=False)
    return plt, window


def _pump(plt, window, seconds):
    if window is not None and not window.closed:
        plt.pause(seconds)
    else:
        time.sleep(seconds)


def serve_stdin(options, headless=False):
    """Window-process main: read messages from stdin until EOF, then keep the window open
    until it is closed by hand (headless: one snapshot into snapshot_dir, if set, and exit)."""
    core = TransmissionCore(options)
    plt, window = _make_window(core, headless)
    q = queue.Queue()
    stdin_reader(q)
    last = 0.0
    while True:
        while True:
            try:
                core.handle(q.get_nowait())
            except queue.Empty:
                break
        now = time.time()
        if not window.closed and now - last >= core.opts["refresh_s"]:
            window.refresh()
            last = now
        if core.eof:
            if headless:
                window.refresh(force=True)
                if core.opts.get("snapshot_dir"):
                    window.snapshot("end")
                break
            if window.closed:
                break
        elif window.closed:
            break  # closed by hand: the link reopens it at the next sweep
        _pump(plt, None if headless else window, 0.05)


# ---------------------------------------------------------------- replay
def replay_messages(path, point_s=0.0):
    """The messages a saved TransmissionFF / ChargeTransmissionFF file would have sent.

    point_s: the wall-clock spacing given to the points (the files keep no per-point times).
    """
    with h5py.File(path, "r") as f:
        fpts = np.asarray(f["fpts"], dtype=float)
        res = np.asarray(f["results"], dtype=float)
        keys = set(f.keys())
        ends = np.asarray(f["point_wall_end"], dtype=float) if "point_wall_end" in keys else None
        fit = {
            k: float(np.asarray(f[k]))
            for k in (
                "hanger_fit_min_freq_mhz",
                "hanger_fit_f0_mhz",
                "hanger_fit_kappa_tot_mhz",
                "hanger_fit_Qint",
                "hanger_fit_Qext",
            )
            if k in keys
        }
        cfg = {}
        try:
            cfg = json.loads(f.attrs["config"])
        except Exception:
            pass
    stamp = re.search(r"(\d{4})_(\d{2})_(\d{2})_(\d{2})_(\d{2})_(\d{2})", os.path.basename(path))
    wall = (
        time.mktime(time.strptime("_".join(stamp.groups()), "%Y_%m_%d_%H_%M_%S"))
        if stamp
        else time.time()
    )  # the file's own start time, so the sweep list reads as the session did
    point_walls = wall + (np.arange(fpts.size) + 1) * point_s
    if ends is not None and ends.size == fpts.size:  # saved with live_plot: the real times
        point_walls = ends
    msgs = [
        dict(
            kind="start",
            label=os.path.basename(path).replace("_data.h5", ""),
            fname=os.path.abspath(path),
            fpts_mhz=fpts,
            lo_mhz=float(cfg.get("cavity_LO", 0.0)) / 1e6,
            bias_v=cfg.get("current_voltage"),
            reps=cfg.get("reps"),
            rounds=cfg.get("rounds"),
            gain=cfg.get("pulse_gain"),
            wall=wall,
        )
    ]
    for k in range(fpts.size):
        msgs.append(
            dict(
                kind="point",
                i=k,
                I=float(res[0][0][0][k]),
                Q=float(res[0][0][1][k]),
                wall=float(point_walls[k]),
            )
        )
    msgs.append(dict(kind="stop", reason="done (replay)", wall=float(point_walls[-1])))
    if len(fit) == 5:
        msgs.append(
            dict(
                kind="fit",
                failed=False,
                f_min_mhz=fit["hanger_fit_min_freq_mhz"],
                f0_mhz=fit["hanger_fit_f0_mhz"],
                kappa_mhz=fit["hanger_fit_kappa_tot_mhz"],
                qint=fit["hanger_fit_Qint"],
                qext=fit["hanger_fit_Qext"],
                wall=wall,
            )
        )
    return msgs


def replay(paths, options=None, point_s=0.02, headless=False):
    """Play saved transmission files through the window, one after the other. Snapshots go to
    snapshot_dir, by default a temp folder: never next to the replayed raw data."""
    options = dict(options or {})
    if not options.get("snapshot_dir"):
        options["snapshot_dir"] = os.path.join(tempfile.gettempdir(), "live_transmission_replay")
    core = TransmissionCore(options)
    plt, window = _make_window(core, headless)
    for path in paths:
        for msg in replay_messages(path, point_s):
            core.handle(msg)
            if msg["kind"] == "point" and point_s > 0 and not headless:
                window.refresh()
                _pump(plt, window, point_s)
                if window.closed:
                    return core
    window.refresh(force=True)
    if headless:
        window.snapshot("replay")
    else:
        while not window.closed:
            _pump(plt, window, 0.1)
    return core


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--stdin", action="store_true", help="window process of a LiveTransmissionLink")
    p.add_argument("--options", default="{}", help="JSON options (see DEFAULTS)")
    p.add_argument("--replay", nargs="+", metavar="DATA_H5", help="saved files (globs allowed)")
    p.add_argument("--point-s", type=float, default=0.02, help="replay: seconds per point")
    p.add_argument(
        "--out",
        default=None,
        help="snapshot folder (default: next to a live sweep's data, a temp folder for a replay)",
    )
    p.add_argument("--headless", action="store_true", help="no window (Agg); snapshots only")
    args = p.parse_args(argv)
    options = json.loads(args.options)
    if args.out:
        options["snapshot_dir"] = args.out
    if args.stdin:
        serve_stdin(options, headless=args.headless)
    elif args.replay:
        paths = sorted(q for pat in args.replay for q in (glob.glob(pat) or [pat]))
        replay(paths, options, point_s=args.point_s, headless=args.headless)
    else:
        p.print_help()


if __name__ == "__main__":
    main()
