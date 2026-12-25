"""Pulse response of the drive chain in a cable loop: tails, echoes, compression, phase shift.

Complex envelopes follow the generator: pulse = I + iQ of the envelope memory. Times in ns, a part of
size eps is what the chain adds after the direct signal,
    tail: eps exp(-s/T) / T        echo: eps delta(s - D),
the convention of `find_tail` and `tail_K` of the one-qubit study "gates-1q" (commit 0a1f97d).
Formulas and assumptions: docs/experiments/line_response.md#analysis.
"""

from fractions import Fraction

import numpy as np
from scipy.optimize import least_squares

from qicklab.analysis.phase_noise import ADC_FULL_SCALE, db

BAND_MHZ = 125.0  # the decimation filter passes a quarter of the amplitude there
SETTLED = (5.0, 50.0)  # ns after the falling edge: the window the study asks about
SMALLEST = 10 ** (-70 / 20)  # parts below are not fitted: the method is not trusted there
MAX_PARTS = 3
SIGNIFICANT = 30.0  # chi-square of a part (2 degrees of freedom, about 130 places searched)
TAIL_NS = np.geomspace(3, 100, 16)
ECHO_NS = np.arange(3.0, 151.0, 1.5)
LONGEST_NS = 200.0  # a longer tail reaches into the next pulse and is reported as this one
LEAK_NS = np.arange(-40.0, -2.9, 1.5)  # copies that arrive before the pulse
CIRCLE95 = 2.45  # 95 % of a complex error lie within this many standard errors per quadrature
Z95 = 1.645
SAME_LEVEL_DB = 3.0  # two files closer than this in ADC level cannot tell output from ADC
ADC_MOST_DB = 0.05  # an ADC compresses by about 0.01 dB (DS926): more is something else
LATEST_ECHO_NS = ECHO_NS[-1]
MUST_MATCH = {  # a reference run has to agree in these, and why
    "out_mhz": "the chain and the filters are not the same at another carrier",
    "gate_ns": "the pulses have to be the same",
    "dt_us": "the samples have to be the same",
    "out_gain": "another compression of the long pulse looks like tails and echoes of the chain",
    "out_nqz": "another Nyquist zone has another carrier and another shape of the pulse",
}

# Error per pi/2 pulse / |eps|^2 in random Cliffords after amplitude, phase and virtual Z are tuned:
# (time constant or delay) / gate time, eps in phase, eps in quadrature. THEORY, copied from
# results/17_tail.json of gates-1q (commit 0a1f97d).
K_TAIL = np.array(
    [
        (0.0208, 6.24e-10, 6.30e-10), (0.0417, 4.10e-8, 4.13e-8), (0.0610, 3.63e-7, 3.65e-7),
        (0.1000, 5.13e-6, 5.01e-6), (0.1515, 4.25e-5, 3.68e-5), (0.2041, 1.97e-4, 1.46e-4),
        (0.2500, 5.49e-4, 3.68e-4), (0.3125, 1.56e-3, 9.69e-4), (0.3788, 3.47e-3, 2.08e-3),
        (0.5000, 9.13e-3, 5.36e-3), (0.6250, 1.70e-2, 1.00e-2), (0.8333, 3.14e-2, 1.89e-2),
        (1.0000, 4.21e-2, 2.60e-2), (1.2500, 5.52e-2, 3.53e-2), (1.6667, 6.95e-2, 4.67e-2),
        (2.0000, 7.59e-2, 5.28e-2), (2.5000, 8.04e-2, 5.86e-2), (4.0000, 7.94e-2, 6.38e-2),
    ]
)  # fmt: skip
K_ECHO = np.array(
    [
        (0.1042, 3.19e-7, 3.22e-7), (0.1562, 3.60e-6, 3.63e-6), (0.2083, 1.91e-5, 1.92e-5),
        (0.2500, 5.31e-5, 5.35e-5), (0.3125, 1.78e-4, 1.78e-4), (0.3788, 4.78e-4, 4.73e-4),
        (0.5000, 1.88e-3, 1.72e-3), (0.6250, 6.16e-3, 4.68e-3), (0.8333, 3.86e-2, 2.19e-2),
        (1.0000, 1.13e-1, 6.10e-2), (1.2500, 2.60e-1, 1.46e-1), (1.5152, 3.29e-1, 1.94e-1),
        (2.0000, 3.69e-1, 2.45e-1), (2.5000, 4.03e-1, 3.45e-1), (4.0816, 4.26e-1, 3.90e-1),
        (10.000, 3.92e-1, 4.12e-1),
    ]
)  # fmt: skip

# Largest compression (dB) and phase shift (deg) at the peak of the pulse, same study, section 9
LEVEL_LIMITS = {
    "three-parameter pulse, 14 ns": (0.1, 0.2),
    "two-cosine pulse, 14 ns": (1.0, 0.5),
}


def amp_db(x):
    """Size of an amplitude ratio in dB."""
    return 2 * db(np.abs(x))


def too_long(part):
    """A tail at the end of the range of the fit: longer than the pulse can build up, so both its time
    constant and its size are wrong."""
    return part["kind"] == "tail" and part["lag_ns"] > 0.99 * LONGEST_NS


def raised_cosine(n):
    """Raised-cosine pulse at n sample midpoints, peak 1."""
    return (1 - np.cos(2 * np.pi * (np.arange(n) + 0.5) / n)) / 2


def flat_top(n_edge, n_flat):
    """Raised-cosine edges of n_edge samples around n_flat samples at 1."""
    edge = raised_cosine(2 * n_edge)[:n_edge]
    return np.concatenate([edge, np.ones(n_flat), edge[::-1]])


# error per gate ---------------------------------------------------------------------------------


def error_factor(kind, lag_ns, gate_ns):
    """(K in phase, K in quadrature): error per pi/2 pulse / |eps|^2 after re-tuning."""
    if kind == "leak":
        return 0.0, 0.0  # reaches the ADC past the chain, not the qubit
    table = K_TAIL if kind == "tail" else K_ECHO
    x = np.log(np.asarray(lag_ns) / gate_ns)
    grid, values = np.log(table[:, 0]), np.log(table[:, 1:])
    inside = np.clip(x, grid[0], grid[-1])
    slope = (values[1] - values[0]) / (grid[1] - grid[0])  # shorter than the table: power law
    below = np.minimum(x - grid[0], 0)
    return tuple(np.exp(np.interp(inside, grid, values[:, j]) + slope[j] * below) for j in (0, 1))


def allowed_db(kind, lag_ns, gate_ns, error):
    """Size of a part (dB) that costs `error` per pi/2 pulse, mean over its phase."""
    return float(db(error / np.mean(error_factor(kind, lag_ns, gate_ns))))


def predistortion(parts):
    """Envelope correction: ([(T ns, area), ...], [(D ns, size), ...]).

    Add area exp(-s/T)/T convolved with the envelope for each tail, and a copy of the given size
    delayed by D for each echo. Exact for one real tail, products of two parts are left out. A tail
    that is too long for this step has no correction here.
    """
    tails = [
        (float(p["lag_ns"] / np.abs(1 + p["eps"])), complex(-p["eps"] / (1 + p["eps"])))
        for p in parts
        if p["kind"] == "tail" and not too_long(p)
    ]
    echoes = [(float(p["lag_ns"]), complex(-p["eps"])) for p in parts if p["kind"] == "echo"]
    return tails, echoes


# one file: records -> averaged trace on a fine time grid ------------------------------------------


def merge(d):
    """Averaged response of one file on the grid common to tProc and readout.

    The pulses of a run start 0 .. P-1 tProc cycles late, so their samples interleave. A run starts at
    an unknown tProc cycle: it is shifted by whole grid steps, and rotated and scaled, onto the others.
    Returns t_ns, runs (n, times; plateau of the mean = 1), mean, level_dbfs, edges_ns (up, down),
    flipped (the readout shows the complex conjugate of the generator's envelope; undone here), ok.
    """
    z = np.asarray(d["records"], dtype=complex)
    blocks, n_run, n_shot, n_samp = z.shape
    phase = np.deg2rad(np.asarray(d["phase_deg"], dtype=float))[:, None, :]  # blocks, 1, shots
    dt, cycle = float(d["dt_us"]) * 1e3, float(d["tproc_cycle_us"]) * 1e3
    ratio = Fraction(dt / cycle).limit_denominator(64)
    p, q = ratio.numerator, ratio.denominator  # sample = p steps, tProc cycle = q steps
    if n_shot != p:
        raise ValueError(f"{n_shot} pulses per run, {p} needed to interleave them")
    # four quarter turns add up to nothing: what is left is a constant offset of the readout
    z = z - z[:, :, :4].mean()
    # does the measured phase follow the generator's phase or its negative?
    area = z.sum(-1)
    seen = [np.abs((area * np.exp(-1j * s * phase)).sum(-1)).mean() for s in (1, -1)]
    flipped = bool(seen[1] > seen[0])
    if flipped:
        z = z.conj()
    z = (z * np.exp(-1j * phase)[..., None]).reshape(blocks * n_run, n_shot, n_samp)

    m = np.arange(p * (n_samp - 1) - q * (p - 1) + 1)  # step m = p sample - q shot
    shot = np.array([next(k for k in range(p) if (x + q * k) % p == 0) for x in range(p)])[m % p]
    x = z[:, shot, (m + q * shot) // p]

    pad = p - 1
    offsets = np.arange(-pad, pad + 1)
    inner = np.arange(pad, len(m) - pad)
    mean = x[0][inner]
    for _ in range(3):
        moved = np.stack([x[:, inner + o] for o in offsets])  # offset, run, time
        c = moved @ mean.conj() / np.sum(np.abs(mean) ** 2)
        quality = np.abs(c) / np.sqrt(np.sum(np.abs(moved) ** 2, axis=-1))
        best = np.argmax(quality, axis=0)
        r = np.arange(len(x))
        runs = moved[best, r] / c[best, r][:, None]
        mean = runs.mean(0)
    match = np.median(quality[best, r]) * np.sqrt(np.sum(np.abs(mean) ** 2))
    # the decimation filter lets nothing through above half the sample rate: only noise is lost
    passed = np.abs(np.fft.fftfreq(len(inner), dt / p)) < 0.5 / dt
    runs = np.fft.ifft(np.fft.fft(runs) * passed)
    mean = runs.mean(0)

    t = np.arange(len(inner)) * dt / p
    size = np.abs(mean)
    above = np.flatnonzero(size > 0.5 * np.percentile(size, 95))
    up, down = above[0], above[-1]
    third = (down - up) // 3
    plateau = mean[up + third : down - third].mean() if third else mean[np.argmax(size)]
    level = np.abs(plateau) * np.median(np.abs(c[best, r]))
    return {
        "t_ns": t,
        "runs": runs / plateau,
        "mean": mean / plateau,
        "level_dbfs": float(amp_db(level / ADC_FULL_SCALE)),
        "edges_ns": (float(t[up]), float(t[down])),
        "flipped": flipped,
        "ok": bool(match > 0.9 and up > 0 and down < len(t) - 1),
    }


# parts of the response ----------------------------------------------------------------------------


def _kernel(kind, lag, w):
    if kind == "tail":
        return 1 / (1 + 1j * w * lag)
    return np.exp(-1j * w * lag)


def _slope(kind, lag, w):
    """Derivative of _kernel by the lag."""
    if kind == "tail":
        return -1j * w / (1 + 1j * w * lag) ** 2
    return -1j * w * np.exp(-1j * w * lag)


def _mirror(spec):
    """Spectrum of the time-reversed trace."""
    return np.roll(spec[..., ::-1], 1, axis=-1)


class _Response:
    """Least squares of trace = x * (1 + slope + curvature + parts), in the band of the filter.

    x is the trace of the reference run or, without one, the part of the trace itself that is
    symmetric about the pulse center: envelope and decimation filter are symmetric in time, also
    after compression, tails and echoes are not. Then only the antisymmetric part of the data is
    compared. Curvature is symmetric and drops out.
    """

    def __init__(self, trace, ref=None):
        self.trace, self.ref = trace, ref
        self.n = len(trace["mean"])
        step = trace["t_ns"][1]
        self.nfft = 2 ** int(np.ceil(np.log2(2 * self.n)))
        f = np.fft.fftfreq(self.nfft, step)  # GHz
        self.band = np.abs(f) < BAND_MHZ * 1e-3
        self.w = 2 * np.pi * f
        self.u = np.clip(f / (BAND_MHZ * 1e-3), -1.25, 1.25)  # -1 .. 1 in the band
        self.spec = np.fft.fft(trace["mean"], self.nfft)
        self.delay, self.slope = 0.0, 0.0  # delay taken out so far, slope (without a reference)
        up, down = trace["edges_ns"]
        if ref is None:
            self.center = np.exp(1j * self.w * (up + down) / 2)
            self.kinds = ("tail", "echo")
        else:
            r = ref["mean"]
            if len(r) != self.n:
                raise ValueError("the reference file has other pulses than this one")
            lag = np.argmax(np.abs(np.fft.ifft(self.spec * np.fft.fft(r, self.nfft).conj())))
            lag = (lag + self.nfft // 2) % self.nfft - self.nfft // 2
            self.x = np.fft.fft(r, self.nfft) * np.exp(-1j * self.w * lag * step)
            self.shift = np.exp(-1j * self.w * lag * step)
            self.kinds = ("tail", "echo", "leak")
        self.parts = []
        self.solve([])

    # projections
    def _real(self, spec):
        """The numbers that are compared: both quadratures, or their antisymmetric part."""
        if self.ref is None:
            s = spec * self.back
            s = (s - _mirror(s))[..., self.band & (self.w > 0)] / 2
        else:
            s = spec[..., self.band]
        return np.concatenate([s.real, s.imag], -1)

    def _cut(self, spec):
        """The recorded stretch of a response that goes on."""
        return np.fft.fft(np.fft.ifft(spec, axis=-1)[..., : self.n], self.nfft, axis=-1)

    def _pair(self, spec):
        """Two real columns, for the real and the imaginary part of the coefficient."""
        c = self._cut(spec)
        return np.stack([self._real(c), self._real(1j * c)], -1)

    def _update_x(self, lags, eps):
        """Symmetric part of the trace, freed from the parts found so far."""
        self.back = self.center * np.exp(-1j * self.delay * self.u)
        h = 1 + self.slope * self.u
        for k, g, e in zip(self.parts, lags, eps, strict=True):
            h = h + e * _kernel(k, g, self.w)
        x = self.spec * self.back / h
        self.x = (x + _mirror(x)) / 2 * self.back.conj()

    def _base(self):
        powers = (1,) if self.ref is None else (0, 1, 2)
        cols = [self._real(f * self.x * self.u**k) for k in powers for f in (1, 1j)]
        return np.stack(cols, -1)

    def _columns(self, lags):
        cols = [self._base()]
        cols += [
            self._pair(self.x * _kernel(k, g, self.w))
            for k, g in zip(self.parts, lags, strict=True)
        ]
        return np.concatenate(cols, -1)

    def solve(self, lags):
        """Linear parameters for these lags; phase and delay are moved into x."""
        eps = np.zeros(len(lags), complex)
        for _ in range(5):
            if self.ref is None:
                self._update_x(lags, eps)
            cols, y = self._columns(lags), self._real(self.spec)
            c = np.linalg.lstsq(cols, y, rcond=None)[0]
            n_base = cols.shape[1] - 2 * len(lags)
            eps = c[n_base::2] + 1j * c[n_base + 1 :: 2]
            if self.ref is None:
                self.slope, self.delay = c[0], self.delay + c[1]
            else:
                c0 = c[0] + 1j * c[1]
                eps = eps / c0
                self.x = self.x * c0 * np.exp(1j * (c[3] / c0.real) * self.u)
        self.fit, self.residual = c, y - cols @ c
        return eps

    def _noise(self):
        """Deviation of every run of trace and reference from its mean, as compared numbers."""
        out = [self._real(np.fft.fft(self.trace["runs"] - self.trace["mean"], self.nfft, axis=-1))]
        if self.ref is not None:
            dev = np.fft.fft(self.ref["runs"] - self.ref["mean"], self.nfft, axis=-1)
            out.append(self._real(dev * self.shift))
        return out

    def _covariance(self, weights):
        """Covariance of weights @ data from the scatter between runs (no noise model)."""
        cov = 0.0
        for dev in self._noise():
            e = weights @ dev.T
            cov = cov + e @ e.T / (len(dev) * (len(dev) - 1))
        return cov

    def scan(self, lags, eps):
        """One more part at every place of the grid, as dicts: how much each one could still be."""
        j = [self._columns(lags)]
        for k, g, e in zip(self.parts, lags, eps, strict=True):
            j.append(self._real(self._cut(e * self.x * _slope(k, g, self.w)))[:, None])
        q = np.linalg.qr(np.concatenate(j, -1))[0]
        places, weights = [], []
        for kind, grid in (("tail", TAIL_NS), ("echo", ECHO_NS), ("leak", LEAK_NS)):
            if kind not in self.kinds:
                continue
            for lag in grid:
                c = self._pair(self.x * _kernel(kind, lag, self.w))
                new = c - q @ (q.T @ c)
                if np.sum(new**2) < 1e-2 * np.sum(c**2):
                    continue  # the same as something already in the model
                weights.append(np.linalg.pinv(new))
                places.append({"kind": kind, "lag_ns": float(lag), "new": new})
        w = np.concatenate(weights)
        values, cov = w @ self.residual, self._covariance(w)
        for i, place in enumerate(places):
            pair = slice(2 * i, 2 * i + 2)
            v, s = values[pair], cov[pair, pair]
            place["eps"] = complex(*v)
            place["chi2"] = float(v @ np.linalg.solve(s, v))
            place["gain"] = float(np.sum((place.pop("new") @ v) ** 2))
            place["limit"] = float(np.hypot(*v) + CIRCLE95 * np.sqrt(np.trace(s) / 2))
        return places

    def refine(self, lags):
        """Lags that fit best; the other parameters follow linearly."""
        noise = np.sqrt(np.mean(np.var(self._noise()[0], axis=0)) / len(self.trace["runs"]))
        low = np.array([LEAK_NS[0] if k == "leak" else 1.0 for k in self.parts])
        high = np.array([-1.0 if k == "leak" else LONGEST_NS for k in self.parts])

        def misfit(g):
            self.solve(g)
            return self.residual / noise

        start = np.clip(lags, low + 0.01, high - 0.01)
        best = least_squares(misfit, start, bounds=(low, high), x_scale=np.abs(start), max_nfev=50)
        return best.x, self.solve(best.x)

    def errors(self, lags, eps):
        """Covariance of (re eps, im eps, lag) of every part."""
        cols = [self._columns(lags)]
        n = len(lags)
        base = cols[0].shape[1] - 2 * n
        for k, g, e in zip(self.parts, lags, eps, strict=True):
            cols.append(self._real(self._cut(e * self.x * _slope(k, g, self.w)))[:, None])
        cov = self._covariance(np.linalg.pinv(np.concatenate(cols, -1)))
        rows = [[base + 2 * i, base + 2 * i + 1, base + 2 * n + i] for i in range(n)]
        return [cov[np.ix_(r, r)] for r in rows]

    def remainder(self):
        """What follows the pulse, without a model: (ns after the falling edge, value, error).

        Trace minus the reference, or minus its own mirror image (pulse and filter are symmetric);
        plateau of the pulse = 1. For a long pulse this is the distance of the step response from
        its final value.
        """
        t, down = self.trace["t_ns"], self.trace["edges_ns"][1]
        runs, mean = self.trace["runs"], self.trace["mean"]
        var = np.mean(np.abs(runs - mean) ** 2, 0) / 2 / len(runs)
        if self.ref is None:
            other, var = _mirror(self.spec * self.back) * self.back.conj(), 2 * var
        else:
            c = self.fit[:6:2] + 1j * self.fit[1:6:2]
            other = self.x * (c[0] + c[1] * self.u + c[2] * self.u**2)
            r = self.ref["runs"] - self.ref["mean"]
            var = var + np.mean(np.abs(r) ** 2) / 2 / len(r)
        value = mean - np.fft.ifft(other)[: self.n]
        after = t > down
        return t[after] - down, value[after], np.sqrt(var[after])


def find_parts(trace, ref=None, gate_ns=20.0):
    """Tails, echoes and leaks of one trace, against a reference trace or against its own mirror image.

    Parts are added one by one while one is significant and above SMALLEST. Returns parts (dicts),
    the largest size anything else can have at each place (95 %), the remainder after the pulse, the
    change of size over 100 MHz that is left, and the error per pi/2 pulse of gate_ns after tuning:
    r +- r_err of the parts, r_unseen of one more part at its limit, r_most of all together (95 %).
    """
    model = _Response(trace, ref)
    lags, eps = np.zeros(0), np.zeros(0, complex)
    for _ in range(2 * MAX_PARTS):
        places = model.scan(lags, eps)
        good = [p for p in places if p["chi2"] > SIGNIFICANT and abs(p["eps"]) > SMALLEST]
        if not good or len(lags) == MAX_PARTS:
            break
        before = list(model.parts), lags
        fits = []
        for kind in {p["kind"] for p in good}:  # the best place of each kind, then the best fit
            best = max((p for p in good if p["kind"] == kind), key=lambda p: p["gain"])
            model.parts = [*before[0], kind]
            lags, eps = model.refine(np.append(before[1], best["lag_ns"]))
            fits.append((float(np.sum(model.residual**2)), model.parts, lags))
        _, model.parts, lags = min(fits, key=lambda f: f[0])
        eps = model.solve(lags)
        # an earlier part may have stood in for the new one
        real = [np.sqrt(c[0, 0] + c[1, 1]) < abs(e) / 3 and abs(e) > SMALLEST
                for e, c in zip(eps, model.errors(lags, eps), strict=True)]  # fmt: skip
        if not all(real):
            model.parts = [k for k, ok in zip(model.parts, real, strict=True) if ok]
            lags, eps = model.refine(lags[real]) if any(real) else (lags[:0], eps[:0])
        if _collide(model.parts, lags) or not model.parts:
            model.parts, lags = before
            eps = model.solve(lags)
            break
    parts = []
    for kind, lag, e, cov in zip(model.parts, lags, eps, model.errors(lags, eps), strict=True):
        part = {"kind": kind, "lag_ns": float(lag), "eps": complex(e)}
        part["lag_err"] = float(np.sqrt(cov[2, 2]))
        part["eps_err"] = float(np.sqrt((cov[0, 0] + cov[1, 1]) / 2))
        along = np.array([e.real, e.imag]) / abs(e)
        part["db"] = float(amp_db(e))
        part["db_err"] = float(8.686 * np.sqrt(along @ cov[:2, :2] @ along) / abs(e))
        part["r"], part["r_err"] = _part_error(kind, np.array([e.real, e.imag, lag]), cov, gate_ns)
        parts.append(part)

    t, value, sigma = model.remainder()
    window = (t >= SETTLED[0]) & (t <= SETTLED[1])
    r_limit = [p["limit"] ** 2 * max(error_factor(p["kind"], p["lag_ns"], gate_ns)) for p in places]
    # parts can add in amplitude
    r = sum(np.sqrt(p["r"]) for p in parts) ** 2
    r_err = np.sqrt(sum(r * p["r_err"] ** 2 / p["r"] for p in parts if p["r"]))
    slope = 8.686 * model.fit[0 if ref is None else 2] * 100 / BAND_MHZ
    return {
        "parts": parts,
        "places": places,
        "after_ns": t,
        "remainder": value,
        "remainder_err": sigma,
        "settled_db": float(amp_db(np.max(np.abs(value[window]) + CIRCLE95 * sigma[window]))),
        "slope_db": float(slope),
        "complete": not good,
        "r": float(r),
        "r_err": float(r_err),
        "r_unseen": float(np.max(r_limit)),
        "r_most": float((np.sqrt(r + Z95 * r_err) + np.sqrt(np.max(r_limit))) ** 2),
    }


def _collide(kinds, lags):
    """Two parts of one kind closer than the band can tell apart."""
    return any(
        kinds[i] == kinds[j] and abs(lags[i] - lags[j]) < 2
        for i in range(len(lags))
        for j in range(i)
    )


def _part_error(kind, x, cov, gate_ns):
    """Error per gate of one part and its standard error; x = (re eps, im eps, lag)."""

    def r(v):
        k_in, k_quad = error_factor(kind, v[2], gate_ns)
        return float(k_in * v[0] ** 2 + k_quad * v[1] ** 2)

    step = np.sqrt(np.diag(cov)) + 1e-12
    grad = np.array([r(x + s) - r(x - s) for s in np.diag(step)]) / (2 * step)
    return r(x), float(np.sqrt(grad @ cov @ grad))


# size and phase against gain ----------------------------------------------------------------------


def level_series(d, flipped):
    """Mean response of the gate pulse at each gain: gain, z, error per quadrature, peak at the ADC."""
    reads = np.asarray(d["level_reads"], dtype=complex)  # blocks, gains, (0 deg, 180 deg)
    z = (reads[..., 0] - reads[..., 1]) / 2  # what does not follow the drive drops out
    if flipped:
        z = z.conj()
    mean = z[0]
    for _ in range(3):  # each block starts with its own phase
        c = z @ mean.conj() / np.sum(np.abs(mean) ** 2)
        mean = (z / c[:, None]).mean(0)
    mean = mean * np.mean(np.abs(c))
    dev = z / c[:, None] * np.mean(np.abs(c)) - mean
    err = np.sqrt(np.sum(np.abs(dev) ** 2) / 2 / dev[1:].size / len(z))
    shape = np.asarray(d["gate_envelope"], dtype=float)
    filled = shape.sum() * float(d["envelope_dt_us"]) / float(d["level_window_us"])
    return {
        "gain": np.asarray(d["level_gain"], dtype=float),
        "z": mean,
        "err": err,
        "adc": np.abs(mean) / filled / ADC_FULL_SCALE,
        "cubic": np.sum(shape**3) / shape.sum(),
        "fifth": np.sum(shape**5) / shape.sum(),
    }


def analyze_level(series, play_gain=None):
    """Compression and phase shift of the output at the peak of the pulse against gain.

    Envelope w at the output: w (1 + k1 |w|^2 + k2 |w|^4), at the ADC another cubic term in its own
    input. The mean response of a pulse shows these through its moments. One series gives output and
    ADC together. Two series with different attenuation in front of the ADC tell them apart. play_*:
    the same at play_gain (the highest one if None), and which pulses of LEVEL_LIMITS it suits.
    """
    top = [np.max(s["adc"] * np.max(s["gain"]) / s["gain"]) for s in series]
    separated = len(series) == 2 and abs(float(amp_db(top[0] / top[1]))) > SAME_LEVEL_DB
    if not separated:
        series = series[:1]
    n = len(series)
    y = np.concatenate([s["z"] / s["gain"] for s in series])
    weight = np.concatenate([s["gain"] / s["err"] for s in series])
    x = np.concatenate([(s["gain"] / 32767) ** 2 for s in series])
    adc = np.concatenate([s["adc"] ** 2 for s in series])
    which = np.concatenate([np.full(len(s["gain"]), i) for i, s in enumerate(series)])
    cubic, fifth = series[0]["cubic"], series[0]["fifth"]
    size = np.array([y[which == i][0] for i in range(n)])
    for _ in range(8):
        a = size[which]
        cols = [which == i for i in range(n)] + [a * cubic * x, a * fifth * x**2]
        if separated:
            cols.append(a * cubic * adc)
        j = np.stack(cols, -1) * weight[:, None]
        c = np.linalg.lstsq(j, y * weight, rcond=None)[0]
        size = c[:n]
    cov = np.linalg.inv(j.conj().T @ j).real
    dof = max(1, 2 * (len(y) - len(c)))
    chi2 = float(np.sum(np.abs(y * weight - j @ c) ** 2) / dof)
    cov = cov * max(1.0, chi2)
    k, cov_k = c[n : n + 2], cov[n : n + 2, n : n + 2]

    gain = series[0]["gain"]
    play = np.max(gain) if play_gain is None else float(play_gain)
    g = np.append(gain, play) / 32767
    v = np.stack([g**2, g**4], -1)
    out, err = 1 + v @ k, np.sqrt(np.einsum("ij,jk,ik->i", v, cov_k, v))
    res = {
        "compression_db": -amp_db(out),
        "compression_err": 8.686 * err,
        "phase_deg": np.rad2deg(np.angle(out)),
        "phase_err": np.rad2deg(err),
    }
    suits = {
        name: (np.abs(res["compression_db"]) + Z95 * res["compression_err"] <= most_db)
        & (np.abs(res["phase_deg"]) + Z95 * res["phase_err"] <= most_deg)
        for name, (most_db, most_deg) in LEVEL_LIMITS.items()
    }
    res = {key: value[:-1] for key, value in res.items()} | {
        f"play_{key}": float(value[-1]) for key, value in res.items()
    }
    res |= {
        "gain": gain,
        "play_gain": play,
        "play_suits": np.array([ok[-1] for ok in suits.values()]),
        "adc_dbfs": amp_db(series[0]["adc"]),
        "separated": separated,
        "chi2": chi2,
        "adc_compression_db": np.nan,
        "adc_compression_err": np.nan,
        "adc_credible": True,
    }
    if separated:
        peak = max(np.max(s["adc"]) for s in series) ** 2
        res["adc_compression_db"] = float(-8.686 * c[-1].real * peak)
        res["adc_compression_err"] = float(8.686 * np.sqrt(cov[-1, -1]) * peak)
        least = abs(res["adc_compression_db"]) - Z95 * res["adc_compression_err"]
        res["adc_credible"] = least < ADC_MOST_DB
    res["usable_gain"] = {
        name: float(np.max(gain[gain < np.min(gain[~ok[:-1]], initial=np.inf)], initial=0.0))
        for name, ok in suits.items()
    }
    return res


def verdict(r_most, level, slow_tail=False):
    """(good, sentence): tails and echoes (95 % limit of their error) and the level at play_gain.

    good: 2 as it is, 1 with a condition, 0 not, None if the level part cannot tell, or if the two
    files only agree with an ADC that compresses more than ADCs do. slow_tail: a part is `too_long`, and
    r_most, which takes it as it was fitted, can be far too small.
    """
    if not level["adc_credible"]:
        return None, (
            f"NO VERDICT: together the two files ask for {level['adc_compression_db']:+.2f} dB of "
            "compression in the ADC, which has about 0.01 dB. Something compresses in one of them "
            "only, an amplifier in the chain for instance: take both with the chain in place and "
            "change the attenuator behind it"
        )
    if r_most >= 1e-5:
        return 0, "NOT GOOD ENOUGH: predistort, or remove the cause of the tail or echo"
    if slow_tail:
        return None, (
            f"NO VERDICT: there is a tail longer than {LONGEST_NS:.0f} ns. The 130 ns pulse builds up only a "
            "part of it, so its size and its cost are not known, and the parts found beside it are not "
            "certain. Look at the step response with a pulse of 2 us or more on an oscilloscope"
        )
    at = (
        f"{level['play_compression_db']:+.2f} dB and {level['play_phase_deg']:+.2f} deg at gain "
        f"{level['play_gain']:.0f}"
    )
    if not level["play_suits"].any():
        if not level["separated"]:
            return None, f"NO VERDICT: {at}, output or ADC: take a reference with 6 dB less or more"
        top = max(level["usable_gain"].values())
        return 0, f"NOT GOOD ENOUGH: {at}; " + (
            f"play below gain {top:.0f}" if top else "no gain is good enough"
        )
    good, words = 2, "GOOD ENOUGH as it is"
    if r_most >= 1e-6:
        good, words = 1, "good enough for 1e-5 per gate, not for 1e-6"
    if not level["play_suits"].all():
        name = list(LEVEL_LIMITS)[int(np.argmax(level["play_suits"]))]
        good, words = 1, f"{words}, but with a {name} only ({at})"
    return good, words


# a whole run ----------------------------------------------------------------------------------------


def check_reference(d, ref):
    """Raise if the reference run cannot be compared with d; returns remarks on the rest."""
    remarks = []
    for key, why in MUST_MATCH.items():
        if key not in d or key not in ref:
            which = "the reference file" if key not in ref else "this file"
            remarks.append(f"{which} does not say its {key}, check it by hand: {why}")
        elif not np.isclose(ref[key], d[key], rtol=1e-6):
            raise ValueError(
                f"the reference file was taken with another {key} ({float(ref[key]):g}, here "
                f"{float(d[key]):g}): {why}"
            )
    channels = [f"{int(x['out_ch'])}" if "out_ch" in x else "?" for x in (ref, d)]
    if channels[0] != channels[1] or "?" in channels:
        remarks.append(
            f"reference from output {channels[0]}, this run from output {channels[1]}: what "
            "differs between two outputs and their baluns counts as chain"
        )
    return remarks


def analyze(d, ref=None):
    """Results of a run d (datasets of its h5 file as arrays), alone and against the reference run.

    loop: everything between generator and readout filter, converters and baluns included.
    chain: what d has and the reference has not (None without a reference).
    """
    remarks = [] if ref is None else check_reference(d, ref)
    gate_ns = float(d["gate_ns"])
    trace = merge(d)
    out = {"trace": trace, "gate_ns": gate_ns, "ok": trace["ok"], "loop": None, "chain": None}
    out |= {"level": None, "reference": None, "remarks": remarks}
    if not trace["ok"]:
        return out
    out["loop"] = find_parts(trace, None, gate_ns)
    series = [level_series(d, trace["flipped"])]
    if ref is not None:
        other = merge(ref)
        if not other["ok"]:
            raise ValueError("the reference file has no usable pulse")
        out["chain"] = find_parts(trace, other, gate_ns)
        out["reference"] = find_parts(other, None, gate_ns)
        series.append(level_series(ref, other["flipped"]))
    out["level"] = analyze_level(series, d.get("out_gain"))
    return out
