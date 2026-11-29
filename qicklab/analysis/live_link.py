"""Pipe to a live-view window that runs as its own process (live-rate and live-transmission).

The acquisition owns a LiveLink: it starts ``python -m <module> --stdin`` and pickles messages
(dicts with a "kind") to the window's stdin from a writer thread, so a slow or closed window
never stalls the measurement. The window side reads them with `stdin_reader`.
docs/experiments/undriven_single_shot.md#live-rate-monitor,
docs/experiments/transmission_fit.md#live-plot.
"""

import json
import os
import pickle
import queue
import subprocess
import sys
import threading
import time
from pathlib import Path

_REPO = Path(__file__).resolve().parents[2]


def clock(wall, ms=False):
    """Local HH:MM:SS(.mmm) of a unix time."""
    s = time.strftime("%H:%M:%S", time.localtime(wall))
    return s + f".{int((wall % 1) * 1000):03d}" if ms else s


class LiveLink:
    """Handle of one window process, owned by the acquisition.

    send() never blocks: messages go to a bounded queue drained by a writer thread; when the
    window is slow or closed they are dropped (counted in `dropped`). ensure_started()
    (re)launches a closed window; call it before each acquisition.
    """

    module = None  # python -m <module> --stdin [--options JSON] [--headless]
    title = "live view"

    def __init__(self, options=None, max_queue=4000, headless=False):
        self.options = {k: v for k, v in (options or {}).items() if v is not None}
        self.max_queue = int(max_queue)
        self.headless = bool(headless)  # no window: what the module saves without a screen
        self.dropped = 0
        self._proc = None
        self._queue = None
        self._broken = True

    @property
    def alive(self):
        return self._proc is not None and self._proc.poll() is None and not self._broken

    def ensure_started(self):
        if self.alive:
            return True
        env = dict(os.environ)
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(_REPO), env.get("PYTHONPATH")]))
        kw = {}
        if os.name == "nt":  # Ctrl-C in the session console must not close the window
            kw["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
        cmd = [sys.executable, "-m", self.module, "--stdin", "--options", json.dumps(self.options)]
        cmd += ["--headless"] if self.headless else []
        try:
            self._proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, cwd=str(_REPO), env=env, **kw)
        except Exception as err:
            print(f"[live] could not start the {self.title}: {err!r}")
            self._proc = None
            return False
        self._queue = queue.Queue(maxsize=self.max_queue)
        self._broken = False
        threading.Thread(target=self._writer, args=(self._proc, self._queue), daemon=True).start()
        print(f"[live] {self.title} started (pid {self._proc.pid})")
        return True

    def _writer(self, proc, q):
        while True:
            msg = q.get()
            if msg is None:  # close(): end of stream, the window shows "session ended"
                try:
                    proc.stdin.close()
                except OSError:
                    pass
                break
            try:
                pickle.dump(msg, proc.stdin, protocol=pickle.HIGHEST_PROTOCOL)
                proc.stdin.flush()
            except (BrokenPipeError, OSError, ValueError):
                if q is self._queue:
                    self._broken = True
                    print(f"[live] {self.title} closed; it reopens at the next acquisition")
                break

    def send(self, msg):
        q = self._queue
        if q is None or self._broken:
            self.dropped += 1
            return
        try:
            q.put_nowait(msg)
        except queue.Full:
            self.dropped += 1

    def mark(self, label=""):
        """A marker at this moment (e.g. right after triggering an external event)."""
        self.send({"kind": "mark", "label": str(label), "wall": time.time()})

    def close(self):
        if self._queue is not None:
            try:
                self._queue.put_nowait(None)
            except queue.Full:
                pass


_SHARED = {}


def shared_link(cls, options=None):
    """The process-wide `cls` link (one window per kind and Python process), started if needed.

    New options replace the old ones only when the window has to be (re)launched.
    """
    link = _SHARED.get(cls)
    if link is None:
        link = _SHARED[cls] = cls(options)
    elif not link.alive and options is not None:
        link.options = {k: v for k, v in options.items() if v is not None}
    link.ensure_started()
    return link


def stdin_reader(q):
    """Start a thread that unpickles messages from stdin into `q`, then {"kind": "eof"}."""

    def reader():
        stream = sys.stdin.buffer
        while True:
            try:
                q.put(pickle.load(stream))
            except EOFError:
                break
            except Exception as err:
                print(f"[live] bad message: {err!r}")
                break
        q.put({"kind": "eof"})

    threading.Thread(target=reader, daemon=True).start()


def free_single_keys(matplotlib):
    """Drop matplotlib's single-letter key bindings (s = save dialog, p = pan, q = close, ...),
    which would shadow a window's own keys or close it by accident."""
    for name in [k for k in matplotlib.rcParams if k.startswith("keymap.")]:
        keys = matplotlib.rcParams[name]
        matplotlib.rcParams[name] = [
            k for k in keys if not isinstance(k, str) or (len(k) > 1 and k != "space")
        ]
