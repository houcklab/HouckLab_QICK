"""Phase and amplitude noise of a bench tone, its limits and the gate error it causes.

Units: L is linear, single-sideband noise power per carrier power in 1/Hz (dBc/Hz = 10 log10 L);
offsets in Hz. Every spectrum lives on one log grid (GRID, 10 bins per decade), NaN where a
source has no data. Formulas and assumptions: docs/experiments/output_noise.md#analysis.
"""

import csv
import functools

import numpy as np

PER_DECADE = 10
GRID_EDGES = 10.0 ** (np.arange(0, 9 * PER_DECADE + 1) / PER_DECADE)  # 1 Hz .. 1 GHz
GRID = np.sqrt(GRID_EDGES[1:] * GRID_EDGES[:-1])
LOBE = 4  # half width of the main lobe of the window, in FFT bins
FIRST_BIN = 3  # lowest FFT bin used after the carrier is removed
MAX_SCATTER = 0.1  # rms of z / carrier - 1 above which there is no tone to speak of
MIN_RESPONSE = 0.5  # power response of the decimation filter below which a bin is dropped
READ_BAND = 0.25  # the read series counts up to this fraction of the read rate
Z95 = 1.645  # one-sided 95 %
ADC_FULL_SCALE = 32767.0  # peak of a full-scale tone in readout units: an assumption, see the page
CLIFFORD_PULSES = 53 / 24  # pi/2 pulses per Clifford, X/Y decomposition


def db(x):
    with np.errstate(divide="ignore", invalid="ignore"):
        return 10 * np.log10(np.asarray(x, dtype=float))


# spectra of one capture ---------------------------------------------------------------------


@functools.lru_cache(maxsize=8)
def _window(n):
    """4-term Blackman-Harris (sidelobes -92 dB, main lobe +-4 bins), mean square 1."""
    k = 2 * np.pi * np.arange(n) / n
    w = 0.35875 - 0.48829 * np.cos(k) + 0.14128 * np.cos(2 * k) - 0.01168 * np.cos(3 * k)
    return w / np.sqrt(np.mean(w**2))


def _relative(z, dt_us, carrier_mhz):
    """(z / carrier - 1) per record with the carrier demodulated, and the carrier amplitude."""
    z = np.asarray(z, dtype=complex)
    w = _window(z.shape[-1])
    z = z * np.exp(-2j * np.pi * carrier_mhz * dt_us * np.arange(z.shape[-1]))
    amp = (z * w).sum(-1, keepdims=True) / w.sum()
    return z / amp - 1, np.abs(amp[..., 0])


def _cross(x, dt_us):
    """Two-sided cross-periodogram X1 X2* (complex) of x (records, channels, samples), 1/Hz."""
    n = x.shape[-1]
    ft = np.fft.fft(x * _window(n), axis=-1)
    return ft[:, 0] * np.conj(ft[:, -1]) * dt_us * 1e-6 / n


def tone_spectra(z, dt_us, carrier_mhz=0.0):
    """Phase and amplitude noise of a tone: z (records, channels, samples), carrier in baseband.

    Returns offsets f (Hz, from bin FIRST_BIN) and per record L_PM = S_phi/2, L_AM = S_a/2 as the
    cross-spectrum of the first and last channel (the auto-spectrum when there is one).
    """
    u, _ = _relative(z, dt_us, carrier_mhz)
    n = u.shape[-1]
    sel = slice(FIRST_BIN, n // 2)
    f = np.fft.fftfreq(n, dt_us * 1e-6)[sel]
    # one-sided S = 2 x two-sided; L = S/2
    return f, _cross(u.imag, dt_us)[:, sel], _cross(u.real, dt_us)[:, sel]


def sideband_spectra(z, dt_us, carrier_mhz):
    """Noise in the sideband with the longer reach, PM + AM together.

    Returns the offset from the carrier (Hz), the baseband frequency of each bin (Hz) and L per
    record. A readout tuned below the carrier shows the lower sideband.
    """
    u, _ = _relative(z, dt_us, carrier_mhz)
    n = u.shape[-1]
    p = _cross(u, dt_us)
    rate = 1e6 / dt_us
    sign = -1 if carrier_mhz > 0 else 1
    # the demodulation wraps at the sample rate, so the offsets run on to the far band edge
    offset = np.mod(sign * np.fft.fftfreq(n, 1 / rate), rate)
    base = carrier_mhz * 1e6 + sign * offset
    order = np.argsort(offset)[FIRST_BIN:]
    order = order[np.abs(base[order]) < rate / 2]
    return offset[order], base[order], p[:, order]


def filter_response(z_off, dt_us):
    """Power response of the decimation filter from records without a tone (white ADC noise).

    Returns a function of the baseband frequency in Hz and the relative error of its scale. The
    noise is averaged over records, channels and both signs of the frequency (the filter is real);
    a running median takes out lines. Normalized to its value below 5 MHz, where a tone at the
    readout frequency sits.
    """
    z = np.asarray(z_off, dtype=complex)
    n = z.shape[-1]
    p = np.mean(np.abs(np.fft.fft(z * _window(n), axis=-1)) ** 2, axis=(0, 1))
    half = 0.5 * (p[1 : n // 2] + p[-1 : -(n // 2) : -1])
    f = np.arange(1, n // 2) / (n * dt_us * 1e-6)
    smooth = _running_median(half, 7)
    low = f < 5e6
    smooth = smooth / np.mean(smooth[low])
    # 2 signs, every second bin independent with this window
    scale_err = 1 / np.sqrt(z.shape[0] * z.shape[1] * max(1, low.sum()))
    return (lambda fb: np.interp(np.abs(fb), f, smooth)), scale_err


def _running_median(x, half):
    padded = np.pad(np.asarray(x, dtype=float), half, mode="reflect")
    return np.median(np.lib.stride_tricks.sliding_window_view(padded, 2 * half + 1), axis=-1)


# lines ----------------------------------------------------------------------------------------


def find_lines(f, per_record, n_sigma=6.0, min_db=6.0):
    """Discrete lines of an averaged spectrum: (mask of their bins, list of dicts f_hz, dbc).

    A bin belongs to a line when it exceeds the local floor by min_db and by n_sigma of its
    scatter. The floor is the larger of the medians 6 to 15 bins below and above, so the skirt
    of a steep spectrum is not taken for a line. Averages of few records have longer tails than a
    normal distribution, hence the larger factor for them.
    """
    mean = per_record.real.mean(0)
    n_rec = len(per_record)
    if n_rec < 4 or len(mean) < 40:
        return np.zeros(len(mean), bool), []
    sem = _running_median(per_record.real.std(0, ddof=1) / np.sqrt(n_rec), 15)
    side = np.lib.stride_tricks.sliding_window_view(np.pad(mean, 15, constant_values=np.nan), 10)
    median = _nanmedian(side)  # NaN with fewer than 5 bins
    below, above = median[: len(mean)], median[21 : 21 + len(mean)]
    floor = np.nan_to_num(np.fmax(below, above))
    excess = mean - floor
    hot = np.isfinite(below) & (excess > n_sigma * (1 + 4 / n_rec) * sem)
    hot &= excess > (10 ** (min_db / 10) - 1) * np.maximum(floor, sem)
    lines, mask, df = [], np.zeros(len(mean), bool), f[1] - f[0]
    i = 0
    while i < len(mean):
        if not hot[i]:
            i += 1
            continue
        j = i
        while j + 1 < len(mean) and hot[j + 1 : j + 1 + LOBE].any():
            j += 1
        lo, hi = max(0, i - LOBE), min(len(mean), j + LOBE + 1)
        peak = i + int(np.argmax(mean[i : j + 1]))
        power = excess[lo:hi].sum() * df
        lines.append({"f_hz": float(f[peak]), "dbc": float(db(max(power, 1e-30)))})
        mask[lo:hi] = True
        i = j + 1
    return mask, lines


def _nanmedian(windows, least=5):
    out = np.full(len(windows), np.nan)
    ok = np.isfinite(windows).sum(-1) >= least
    out[ok] = np.nanmedian(windows[ok], axis=-1)
    return out


def known_lines(out_mhz, ro_mhz, fs_adc_mhz, fs_dac_mhz, reach_mhz):
    """Baseband frequency (MHz) of the lines the converters make by themselves, by name.

    DAC harmonics and image, the image of a real tone, ADC offset and interleaving lines, each
    folded at the ADC rate and shifted by the readout frequency; only those within reach_mhz.
    """
    rf = {
        "harmonic 2": 2 * out_mhz,
        "harmonic 3": 3 * out_mhz,
        "DAC image": fs_dac_mhz - out_mhz,
        "ADC offset": 0.0,
    }
    for k in range(1, 5):
        rf[f"interleaving offset {k}/8"] = k * fs_adc_mhz / 8
        rf[f"interleaving gain {k}/8"] = k * fs_adc_mhz / 8 - out_mhz
        rf[f"interleaving gain -{k}/8"] = -k * fs_adc_mhz / 8 - out_mhz
    rf["image of the tone"] = -out_mhz
    found = {}
    for name, freq in rf.items():
        for sign in (1, -1):
            fb = (sign * freq - ro_mhz + fs_adc_mhz / 2) % fs_adc_mhz - fs_adc_mhz / 2
            if abs(fb) <= reach_mhz and name not in found:
                found[name] = fb
    return found


# spectra on the grid ----------------------------------------------------------------------------


def empty():
    return {"L": np.full(len(GRID), np.nan), "err": np.full(len(GRID), np.nan)}


def on_grid(f, per_record, correction=1.0, drop=None):
    """Average a per-record spectrum into the grid bins: L and its standard error over records."""
    values = per_record.real * correction
    keep = np.isfinite(values[0])
    if drop is not None:
        keep &= ~drop
    spec = empty()
    index = np.digitize(f, GRID_EDGES) - 1
    n_rec = len(values)
    for b in np.unique(index[keep & (index >= 0) & (index < len(GRID))]):
        x = values[:, keep & (index == b)].mean(1)
        spec["L"][b] = x.mean()
        spec["err"][b] = x.std(ddof=1) / np.sqrt(n_rec)
    return spec


def upper95(spec):
    """95 % upper limit of L: the value cannot be below zero, so a negative estimate counts 0."""
    return np.maximum(spec["L"], 0) + Z95 * spec["err"]


def detected(spec, n_sigma=2.0):
    with np.errstate(invalid="ignore"):
        return spec["L"] > n_sigma * spec["err"]


def stitch(sources):
    """Merge [(label, spec), ...] on the grid, the first source with a value wins.

    Bins without data between measured ones are interpolated (label "interpolated"); outside the
    measured range they stay NaN. Returns {"L", "err", "source"}.
    """
    out = empty() | {"source": np.full(len(GRID), "", dtype="U24")}
    for label, spec in sources:
        take = np.isnan(out["L"]) & np.isfinite(spec["L"])
        out["L"][take], out["err"][take] = spec["L"][take], spec["err"][take]
        out["source"][take] = label
    have = np.flatnonzero(np.isfinite(out["L"]))
    if len(have):
        gap = np.isnan(out["L"])
        gap[: have[0]] = gap[have[-1] + 1 :] = False
        x = np.log(GRID)
        for key in ("L", "err"):
            out[key][gap] = np.interp(x[gap], x[have], out[key][have])
        out["source"][gap] = "interpolated"
    return out


def read_trace(path):
    """Offsets (Hz) and dBc/Hz of an analyzer trace: CSV, header and comment lines are skipped.

    The first two numbers of a line count; comma, semicolon, tab or blanks separate them.
    """
    rows = []
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fid:
        for line in fid:
            for sep in (",", ";", "\t", " "):
                cells = [c.strip().strip('"') for c in line.strip().split(sep) if c.strip()]
                try:
                    rows.append((float(cells[0]), float(cells[1])))
                    break
                except (ValueError, IndexError):
                    continue
    rows = np.array([r for r in rows if r[0] > 0 and np.isfinite(r).all()], dtype=float)
    if len(rows) < 2:
        raise ValueError(f"{path}: fewer than two lines with an offset (Hz) and a level (dBc/Hz)")
    rows = rows[np.argsort(rows[:, 0])]
    if rows[:, 1].max() > 20:
        raise ValueError(f"{path}: a level of {rows[:, 1].max():g} is not in dBc/Hz")
    return rows[:, 0], rows[:, 1]


def trace_spec(f_hz, dbc_hz):
    """An analyzer trace on the grid (log-log interpolation; no error is attached)."""
    spec = empty()
    inside = (GRID >= f_hz[0]) & (GRID <= f_hz[-1])
    spec["L"][inside] = 10 ** (np.interp(np.log(GRID[inside]), np.log(f_hz), dbc_hz) / 10)
    spec["err"][inside] = 0.0
    return spec


# what the loopback can settle ---------------------------------------------------------------------


def loop_transfer(f_hz, delay_us):
    """|1 - exp(-2 pi i f tau)|^2 = 4 sin^2(pi f tau): shared clock noise seen in a loopback."""
    return 4 * np.sin(np.pi * np.asarray(f_hz) * delay_us * 1e-6) ** 2


def absolute_bound(spec, delay_us, spread=0.1):
    """95 % limit on the noise a qubit would see, shared clock noise included.

    The loopback shows T x shared + unshared noise, so shared + unshared <= measured / min(1, T).
    T is the smallest transfer for a delay within +-spread of delay_us.
    """
    delays = delay_us * np.linspace(1 - spread, 1 + spread, 41)
    transfer = loop_transfer(GRID[:, None], delays[None, :]).min(1)
    with np.errstate(divide="ignore"):
        return upper95(spec) / np.minimum(1, transfer)


def records_needed(floor_dbc, target_dbc, n_sigma=2.0):
    """Averages of the cross-spectrum until its scatter is target/n_sigma.

    Real part of a cross-spectrum of two independent floors S: sigma = S / sqrt(2 M).
    """
    ratio = 10 ** ((np.asarray(floor_dbc, dtype=float) - target_dbc) / 10)
    return np.maximum(1, np.ceil(0.5 * n_sigma**2 * ratio**2)).astype(int)


# gate error -----------------------------------------------------------------------------------------
# Copied in formula from the one-qubit study "gates-1q", commit dfbb6b2: chain.py (_phase_table,
# phase_noise_error, phase_noise_leakage, additive_noise_error) and noise.py. Plain numpy here.

_GATES = {"I": (0, 0), "X": (1, 0), "-X": (1, 2), "Y": (1, 1), "-Y": (1, 3)}  # angle, axis / (pi/2)
_CLIFFORDS = [
    c.split()
    for c in (
        "I;X;-X;Y;-Y;-X Y X;-X -Y X;Y X;Y -X;-Y X;-Y -X;-X -Y;X -Y;-X Y;X Y;X X -Y;X X Y;"
        "Y Y X;Y Y -X;X Y X;-X Y -X;X X;Y Y;Y Y X X"
    ).split(";")
]


def _so3(k, a):
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(a) * kx + (1 - np.cos(a)) * kx @ kx


@functools.lru_cache(maxsize=1)
def phase_filter(n_seq=24, n_cliff=40, n=24):
    """(ln f tau, G): filter of phase noise per gate, over random Clifford sequences of pi/2
    pulses with a Hann envelope. The error per gate is the integral of S_phi G f d(ln f) / 6."""
    mid = (np.arange(n) + 0.5) / n
    z = np.array([0.0, 0.0, 1.0])
    axes, whole = {}, {}
    for name, (theta, phi) in _GATES.items():
        a = theta * np.pi / 2 * (mid - np.sin(2 * np.pi * mid) / (2 * np.pi))
        k = np.array([np.cos(phi * np.pi / 2), np.sin(phi * np.pi / 2), 0.0])
        axes[name] = np.outer(np.cos(a), z) - np.outer(np.sin(a), np.cross(k, z))
        whole[name] = _so3(k, theta * np.pi / 2)
    rng, u = np.random.default_rng(0), np.geomspace(1e-5, 40, 500)
    total, gates, dt = np.zeros((2, len(u))), 0, 1 / n
    for _ in range(n_seq):
        seq = [g for c in rng.integers(24, size=n_cliff) for g in _CLIFFORDS[c]]
        turned, acc = np.eye(3), np.zeros((len(u), 3), complex)
        for k, g in enumerate(seq):
            phase = np.exp(2j * np.pi * np.outer(u, k + mid))
            acc += phase @ (axes[g] @ turned) * (np.sinc(u * dt) * dt)[:, None]
            turned = whole[g] @ turned
        slow = 2j * np.pi * u[:, None] * acc
        end = np.exp(2j * np.pi * u * len(seq))[:, None] * (z @ turned)[None, :] - z[None, :] - slow
        total += [(np.abs(slow) ** 2).sum(1), (np.abs(end) ** 2).sum(1)]
        gates += len(seq)
    return np.log(u), total.min(0) / gates


def _bin_sum(f, density, edges):
    """Integral of density over f, split into the bins of edges."""
    mass = 0.5 * (density[1:] + density[:-1]) * np.diff(f)
    index = np.digitize(0.5 * (f[1:] + f[:-1]), edges) - 1
    ok = (index >= 0) & (index < len(edges) - 1)
    return np.bincount(index[ok], mass[ok], minlength=len(edges) - 1)


def error_weights(gate_time_us, alpha_mhz, edges=GRID_EDGES, fmin_hz=1e3):
    """Weights (phase, leakage) of each offset bin: error per gate = sum(phase L) + sum(leak L).

    Phase: rotation-axis noise of a pi/2 pulse of length gate_time_us with a Hann envelope, offsets
    fmin_hz .. 20/tau. Leakage: noise power at the 1-2 transition, |alpha| below the carrier; L is
    taken as constant below 1 MHz there.
    """
    tau, alpha = gate_time_us * 1e-6, abs(alpha_mhz) * 1e6
    lu, g = phase_filter()
    f = np.geomspace(fmin_hz, 20 / tau, 20001)
    phase = _bin_sum(f, 2 * np.interp(np.log(f * tau), lu, g) / 6, edges)
    x = np.linspace(-15, 15, 40001)
    y = x + 1e-9
    kernel = (np.pi / 2 * np.sinc(y) / (1 - y**2)) ** 2 / 4
    f12 = np.maximum(np.abs(alpha + x / tau), 1e6)
    mass = 0.5 * (kernel[1:] + kernel[:-1]) * np.diff(x) / tau
    index = np.digitize(0.5 * (f12[1:] + f12[:-1]), edges) - 1
    ok = (index >= 0) & (index < len(edges) - 1)
    leak = np.bincount(index[ok], mass[ok], minlength=len(edges) - 1)
    return phase, leak


def phase_noise_error(level_dbc, gate_time_us, alpha_mhz=None, fmin_hz=1e3):
    """Error per gate of a phase-noise spectrum given as a function level_dbc(offset in Hz)."""
    edges = np.geomspace(1.0, 1e11, 8001)
    mid = np.sqrt(edges[1:] * edges[:-1])
    phase, leak = error_weights(
        gate_time_us, 1.0 if alpha_mhz is None else alpha_mhz, edges, fmin_hz
    )
    weights = phase if alpha_mhz is None else phase + leak
    return float(np.sum(weights * 10 ** (np.asarray(level_dbc(mid), dtype=float) / 10)))


def required_level(error, gate_time_us):
    """Flat phase noise (dBc/Hz) that costs `error` per gate: error = 5 pi^2 L / (32 tau)."""
    return float(db(32 * gate_time_us * 1e-6 * error / (5 * np.pi**2)))


def additive_error(dbc_hz, gate_time_us):
    """Error per gate of white noise added to the drive (it does not scale with the pulse).

    dbc_hz is relative to a tone at the peak of the pulse; factor 2.5 includes leakage.
    """
    tau = gate_time_us * 1e-6
    return 2.5 * 10 ** (np.asarray(dbc_hz, dtype=float) / 10) * (np.pi / tau) ** 2 * tau / 6


def gate_error(pm, ssb, gate_time_us, alpha_mhz, scale_err=0.0):
    """Error per gate of stitched spectra: pm drives the axis noise, ssb the leakage.

    scale_err is the relative error common to all offsets. Returns r, its standard error, the
    95 % limit, and r_open: what the offsets without data
    would add if the nearest measured level continued flat (an estimate, not a measurement).
    """
    weights = error_weights(gate_time_us, alpha_mhz)
    r = var = r_open = 0.0
    for w, spec in zip(weights, (pm, ssb), strict=True):
        have = np.flatnonzero(np.isfinite(spec["L"]))
        if not len(have):
            return {"r": np.nan, "err": np.nan, "upper": np.nan, "r_open": np.nan}
        r += np.sum(w[have] * spec["L"][have])
        var += np.sum((w[have] * spec["err"][have]) ** 2)
        edge = upper95(spec)
        r_open += w[: have[0]].sum() * edge[have[0]] + w[have[-1] + 1 :].sum() * edge[have[-1]]
    err = np.hypot(np.sqrt(var), scale_err * r)
    return {"r": r, "err": err, "upper": max(r, 0) + Z95 * err, "r_open": r_open}


def error_against_carrier(pm, ssb, measured_mhz, carriers_mhz, gate_time_us, alpha_mhz):
    """Error per gate at other carriers if the noise is timing noise (L grows as carrier^2)."""
    one = gate_error(pm, ssb, gate_time_us, alpha_mhz)["r"]
    return one * (np.asarray(carriers_mhz, dtype=float) / measured_mhz) ** 2


# a whole run ------------------------------------------------------------------------------------------


def _text(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def _line_table(lines, known, sign, carrier_bb, f_res):
    """Attach the name of a known converter line to each found one, if it falls on it."""
    for line in lines:
        line["name"] = ""
        for name, fb in known.items():
            offset = fb - carrier_bb
            if sign:
                offset = abs(offset) if np.sign(offset) == sign else np.nan
            if abs(abs(offset) * 1e6 - line["f_hz"]) < 1.5 * f_res:
                line["name"] = name
    return lines


def analyze_carrier(d, i, analyzer=None):
    """All results of carrier i of a saved run d (the datasets of the h5 file, as arrays).

    `analyzer`: optional (offsets Hz, dBc/Hz) of a trace taken at this carrier; it replaces the
    loopback at its offsets.
    """
    dt, delay = float(d["dt_us"]), float(d["cable_delay_us"])
    kinds = [_text(k) for k in np.atleast_1d(d["capture_kind"])]
    rec = {k: np.asarray(d["records"][i][j]) for j, k in enumerate(kinds)}
    out, ro = np.asarray(d["capture_out_mhz"])[i], np.asarray(d["capture_ro_mhz"])[i]
    fs_adc, fs_dac = float(d["fs_adc_mhz"]), float(d["fs_dac_mhz"])
    n = rec["near"].shape[-1]
    f_res = 1e6 / (n * dt)
    two = rec["near"].shape[1] > 1
    response, scale_err = filter_response(np.concatenate([rec["off_near"], rec["off_far"]]), dt)
    res = {"lines": [], "two_channels": two}

    # near: tone at the readout frequency, phase and amplitude apart
    j = kinds.index("near")
    bb = float(out[j] - ro[j])
    amp = _relative(rec["near"], dt, bb)[1]
    res["level_dbfs"] = 2 * db(amp.mean(0) / ADC_FULL_SCALE)
    f, pm, am = tone_spectra(rec["near"], dt, bb)
    h = response(f)
    fix = np.where(h > MIN_RESPONSE, 1 / np.maximum(h, 1e-9), np.nan)
    known = known_lines(out[j], ro[j], fs_adc, fs_dac, 0.5 / dt)
    masks = [find_lines(f, x) for x in (pm, am)]
    lines = _line_table(masks[0][1] + masks[1][1], known, 0, bb, f_res)
    drop = masks[0][0] | masks[1][0]
    near_pm, near_am = (on_grid(f, x, fix, drop) for x in (pm, am))
    imag = on_grid(f, pm * -1j, fix, drop)  # zero unless the two arms differ in delay
    with np.errstate(invalid="ignore"):
        res["imaginary_bins"] = int(np.sum(np.abs(imag["L"]) > 4 * imag["err"])) if two else 0

    # far: readout detuned, one sideband out to the second filter edge
    j = kinds.index("far")
    bb = float(out[j] - ro[j])
    f, base, ssb = sideband_spectra(rec["far"], dt, bb)
    h = response(base) / response(bb * 1e6)
    fix = np.where(response(base) > MIN_RESPONSE, 1 / np.maximum(h, 1e-9), np.nan)
    known = known_lines(out[j], ro[j], fs_adc, fs_dac, 0.5 / dt)
    drop, found = find_lines(f, ssb)
    for line in _line_table(found, known, -np.sign(bb), bb, f_res):
        if not any(abs(line["f_hz"] - k["f_hz"]) < 2 * f_res for k in lines):
            lines.append(line)
    far = on_grid(f, ssb, fix, drop)

    # reads: slow noise from the series of short accumulated reads
    slow_pm, slow_am = empty(), empty()
    if np.size(d["reads"]):
        period, window = float(d["read_period_us"]), float(d["read_window_us"])
        f, pm, am = tone_spectra(np.asarray(d["reads"])[i], period)
        inside = f * period * 1e-6 < READ_BAND  # above, noise folded from 1/period dominates
        fix = np.where(inside, 1 / np.sinc(f * window * 1e-6) ** 2, np.nan)
        masks = [find_lines(f, x) for x in (pm, am)]
        slow = [x | {"name": "read series, maybe folded"} for x in masks[0][1] + masks[1][1]]
        lines = slow + lines
        drop = masks[0][0] | masks[1][0]
        slow_pm, slow_am = (on_grid(f, x, fix, drop) for x in (pm, am))
    res["lines"] = lines

    def add(a, b):
        return {"L": a["L"] + b["L"], "err": np.hypot(a["err"], b["err"])}

    trace = [("analyzer", trace_spec(*analyzer))] if analyzer is not None else []
    res["pm"] = stitch(
        trace + [("reads", slow_pm), ("decimated PM", near_pm), ("decimated PM+AM", far)]
    )
    res["ssb"] = stitch(
        trace
        + [
            ("decimated PM+AM", far),
            ("decimated PM and AM", add(near_pm, near_am)),
            ("reads PM and AM", add(slow_pm, slow_am)),
        ]
    )
    res["am"] = stitch([("reads", slow_am), ("decimated AM", near_am)])
    bound = absolute_bound(res["pm"], delay)
    from_analyzer = res["pm"]["source"] == "analyzer"
    bound[from_analyzer] = res["pm"]["L"][from_analyzer]
    res["bound"] = bound

    # noise with the tone off, relative to the tone
    off, scale = [], ADC_FULL_SCALE**2
    for kind in ("off_near", "off_far"):
        p = _cross(rec[kind].astype(complex), dt)
        fb = np.fft.fftfreq(n, dt * 1e-6)
        use = (response(fb) > 0.8) & (np.abs(fb) > 5e6)
        auto = np.abs(np.fft.fft(rec[kind] * _window(n), axis=-1)) ** 2 * dt * 1e-6 / n
        flat = np.maximum(response(fb), 1e-9)
        off.append((_trimmed(p.real / flat, use), _trimmed(auto.mean(1) / flat, use)))
    x = np.concatenate([o[0] for o in off])
    carrier = float(np.mean(amp[:, 0] * amp[:, -1]))
    res["additive"] = {
        "L": np.array(x.mean() / carrier),
        "err": np.array(x.std(ddof=1) / np.sqrt(len(x)) / carrier),
    }
    res["adc_floor_dbfs"] = float(db(np.mean([o[1] for o in off]) / scale))
    res["adc_floor_dbc"] = float(db(np.mean([o[1] for o in off]) / carrier))

    # density around |alpha| against gain: additive + proportional part
    res["gain"] = _gain_series(d, i, kinds, rec, dt, response)

    tau, alpha = float(d["gate_time_us"]), float(d["alpha_mhz"])
    res["error"] = gate_error(res["pm"], res["ssb"], tau, alpha, scale_err)
    scatter = _relative(rec["near"], dt, float(out[0] - ro[0]))[0]
    res["tone_ok"] = bool(np.sqrt(np.mean(np.abs(scatter) ** 2)) < MAX_SCATTER)
    if not res["tone_ok"]:  # phase and amplitude noise are not defined
        res["error"] = dict.fromkeys(res["error"], np.nan)
    additive_unit = float(additive_error(0.0, tau))
    r_add, e_add = (
        additive_unit * float(res["additive"]["L"]),
        additive_unit * float(res["additive"]["err"]),
    )
    res["error_additive"] = {"r": r_add, "err": e_add, "upper": max(r_add, 0) + Z95 * e_add}
    return res


def _trimmed(p, use):
    """Mean over the bins in `use` of each record, without the bins that carry lines."""
    x = p[:, use]
    level = x.mean(0)
    mid = np.median(level)
    spread = 1.4826 * np.median(np.abs(level - mid))
    return x[:, np.abs(level - mid) < 6 * spread + 1e-300].mean(1)


def _gain_series(d, i, kinds, rec, dt, response, band_hz=(80e6, 200e6)):
    """Tone level and one-sideband noise density in band_hz for every far capture."""
    gains, level, dens, err = [], [], [], []
    for j, kind in enumerate(kinds):
        if kind != "far" and not kind.startswith("gain"):
            continue
        bb = float(np.asarray(d["capture_out_mhz"])[i][j] - np.asarray(d["capture_ro_mhz"])[i][j])
        amp = _relative(rec[kind], dt, bb)[1]
        f, base, ssb = sideband_spectra(rec[kind], dt, bb)
        use = (f > band_hz[0]) & (f < band_hz[1]) & (response(base) > MIN_RESPONSE)
        x = _trimmed(ssb.real * response(bb * 1e6) / np.maximum(response(base), 1e-9), use)
        power = float(np.mean(amp[:, 0] * amp[:, -1]))
        gains.append(float(np.asarray(d["capture_gain"])[i][j]))
        level.append(float(np.sqrt(power)))
        dens.append(x.mean() * power)
        err.append(x.std(ddof=1) / np.sqrt(len(x)) * power)
    order = np.argsort(gains)
    gains, level, dens, err = (np.array(v)[order] for v in (gains, level, dens, err))
    fit = {"additive": np.nan, "additive_err": np.nan, "scaled": np.nan, "scaled_err": np.nan}
    if len(gains) >= 2:  # density = additive + scaled x tone power, per power of the largest tone
        top = level[-1] ** 2
        m = np.stack([np.ones(len(gains)), level**2 / top], 1) / (err / top)[:, None]
        cov = np.linalg.pinv(m.T @ m)
        a, b = cov @ m.T @ (dens / err)
        a_err, b_err = np.sqrt(np.diag(cov))
        fit = {"additive": a, "additive_err": a_err, "scaled": b, "scaled_err": b_err}
    slope = level / np.maximum(gains, 1)
    return {
        "gain": gains,
        "level_dbfs": 2 * db(level / ADC_FULL_SCALE),
        "dbc": dens / level**2,
        "dbc_err": err / level**2,
        "compression_db": 2 * db(slope / slope[0]),
        **fit,
    }


def analyze_level(d, i):
    """Noise of a held level (output frequency 0) around the readout frequency, both sidebands.

    Relative to a tone of the same gain at the readout frequency. Returns absolute frequencies
    (Hz) and L of the held level and of the output at gain 0, as cross-spectra.
    """
    dt = float(d["dt_us"])
    kinds = [_text(k) for k in np.atleast_1d(d["capture_kind"])]
    rec = {k: np.asarray(d["records"][i][j]).astype(complex) for j, k in enumerate(kinds)}
    ro = float(np.asarray(d["capture_ro_mhz"])[i][kinds.index("held")])
    response, _ = filter_response(rec["off_near"], dt)
    j = kinds.index("near")
    bb = float(np.asarray(d["capture_out_mhz"])[i][j] - np.asarray(d["capture_ro_mhz"])[i][j])
    amp = _relative(rec["near"], dt, bb)[1]
    power = float(np.mean(amp[:, 0] * amp[:, -1]))
    fb = np.fft.fftfreq(rec["near"].shape[-1], dt * 1e-6)
    order = np.argsort(fb)
    f_abs = ro * 1e6 + fb[order]
    h = response(fb[order])
    fix = np.where((h > MIN_RESPONSE) & (f_abs > 0), 1 / np.maximum(h, 1e-9), np.nan) / power
    out = {
        "level_dbfs": 2 * db(amp.mean(0) / ADC_FULL_SCALE),
        "two_channels": rec["near"].shape[1] > 1,
        "lines": [],
    }
    for kind, name in (("held", "held"), ("off_near", "off")):
        p = _cross(rec[kind], dt)[:, order]
        drop, lines = find_lines(f_abs, p / power)
        out[name] = on_grid(f_abs, p, fix, drop)
        if name == "held":
            out["lines"] = [line | {"name": ""} for line in lines]
    return out


def analyze(d, analyzer=None):
    """Results of every output frequency of a run. analyzer: {output MHz: CSV path}, optional."""
    results = []
    for i, f_out in enumerate(np.atleast_1d(d["out_mhz"])):
        if f_out == 0:
            results.append(analyze_level(d, i))
            continue
        trace = None
        for f_trace, path in (analyzer or {}).items():
            if abs(float(f_trace) - f_out) < 1.0:
                trace = read_trace(path)
        results.append(analyze_carrier(d, i, trace))
    return results


def settled_ranges(bound, required_dbc):
    """[(from Hz, to Hz), ...] where the 95 % bound on the absolute noise is below the need."""
    with np.errstate(invalid="ignore"):
        ok = np.concatenate([[False], bound < 10 ** (required_dbc / 10), [False]])
    edges = np.flatnonzero(np.diff(ok.astype(int)))
    return [(GRID_EDGES[a], GRID_EDGES[b]) for a, b in zip(edges[::2], edges[1::2], strict=True)]


def write_csv(path, spec):
    """The stitched spectrum as a table: offset Hz, dBc/Hz, 95 % limit, detected, source."""
    with open(path, "w", newline="") as fid:
        out = csv.writer(fid)
        out.writerow(["offset_hz", "dbc_hz", "upper95_dbc_hz", "detected", "source"])
        for k in np.flatnonzero(np.isfinite(spec["L"])):
            value = db(max(spec["L"][k], 1e-30))
            limit = db(max(upper95(spec)[k], 1e-30))
            seen = int(detected(spec)[k])
            out.writerow(
                [f"{GRID[k]:.6g}", f"{value:.2f}", f"{limit:.2f}", seen, spec["source"][k]]
            )
