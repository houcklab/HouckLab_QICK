"""Single-shot readout with the qubit drive off: IQ cloud + telegraph statistics.

No |e> reference, so no fidelity. The record is a uniformly sampled time series saved
under the ModifiedRamsey key names (docs/experiments/undriven_single_shot.md).
"""

import json
import re
import time
import traceback

import h5py
import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram

from qicklab.analysis.parity_proof import (
    PR_SWEEP_SCALARS,
    analyze_parity_reference,
    fit_parity_period,
    parity_split_model,
)
from qicklab.analysis.telegraph_trace import (
    pick_trace_window,
    plot_trace_figure,
    trace_point_quality,
)
from qicklab.analysis.undriven import (
    analyze_undriven_cloud,
    analyze_undriven_timeseries,
    block_average_shots,
    project_onto_axis,
)
from qicklab.analysis.uss_readout import park_index, slow_signal
from qicklab.core.acquisition import StreamTap, acquire_with_retry, raw_shot_buffers
from qicklab.core.experiment import (
    ExperimentClass,
    NumpyJSONEncoder,
    h5_array,
    write_h5_provenance,
)
from qicklab.core.readout import cover_readout_window
from qicklab.hardware.yoko import ramp_to

# Event trigger (docs/experiments/undriven_single_shot.md#event-trigger): a tProc marker-pin
# pulse on chosen shots, to start an external instrument. tProc v1 page-0 register holding the
# next shot to fire on; AveragerProgram keeps its shot counter in r15 and loop counter in r14,
# trigger() writes r16 and the generator on page 0 takes the top registers.
_EVENT_REG = 1
_SHOT_COUNTER_REG = 15
EVENT_TRIGGER_GAP_US = 1.0  # rising edge this long after the shot's last readout window ends
EVENT_TRIGGER_DEFAULTS = {"every": None, "pin": 1, "width_us": 1.0}


def event_trigger_settings(event):
    """{shot, every, pin, width_us} from a partial dict: shot is required, a missing or None
    entry takes EVENT_TRIGGER_DEFAULTS. Range checks against the board and the cfg happen
    when the program compiles."""
    unknown = set(event) - {"shot", *EVENT_TRIGGER_DEFAULTS}
    if unknown:
        raise ValueError(f"unknown event_trigger keys {sorted(unknown)}")
    if event.get("shot") is None:
        raise ValueError("event_trigger needs 'shot' (the first shot to fire on, from 0)")
    out = {"shot": int(event["shot"])}
    for key, default in EVENT_TRIGGER_DEFAULTS.items():
        value = event.get(key)
        out[key] = default if value is None else value
    out["pin"] = int(out["pin"])
    out["width_us"] = float(out["width_us"])
    if out["every"] is not None:
        out["every"] = int(out["every"])
    return out


def _with_event_trigger(cls):
    """`cls` with the event trigger on: a class attribute, as pi_reference, so the program
    without it reads no event_trigger_* key."""
    return type(cls.__name__ + "Event", (cls,), {"event_trigger": True})


class UndrivenSingleShotProgram(AveragerProgram):
    """Readout-only single-shot program: probe the resonator, never touch the qubit.

    The subclass UndrivenSingleShotPiRefProgram (pi_reference = True) adds a second readout
    after a pi pulse to each rep (docs/experiments/undriven_single_shot.md#parity-proof). The
    flag is a class attribute, not a cfg read, so this program's cfg access is unchanged.
    event_trigger = True (set by _with_event_trigger) adds a marker-pin pulse after the last
    readout of the chosen shots (docs/experiments/undriven_single_shot.md#event-trigger).
    """

    pi_reference = False
    event_trigger = False

    def initialize(self):
        cfg = self.cfg
        cfg["reps"] = cfg["shots"]
        # rounds must stay 1: acc_buf keeps only the last round (docs/architecture.md#readout-buffers).
        cfg["rounds"] = 1

        if cfg["readout_length"] <= 0:
            raise ValueError("cfg['readout_length'] must be positive")
        if not cfg["ro_chs"]:
            raise ValueError("cfg['ro_chs'] must contain at least one readout channel")
        for delay_key in ("adc_trig_offset", "relax_delay"):
            if cfg.get(delay_key, 0.0) < 0:
                raise ValueError(f"cfg['{delay_key}'] must be non-negative")

        self.declare_gen(ch=cfg["res_ch"], nqz=cfg["nqz"])

        f_res = self.freq2reg(cfg["pulse_freq"], gen_ch=cfg["res_ch"], ro_ch=cfg["ro_chs"][0])

        # Tone covers offset + window across clocks (docs/concepts/readout_window.md).
        cover_readout_window(self, cfg)

        for ch in cfg["ro_chs"]:
            self.declare_readout(
                ch=ch,
                length=self.readout_window_cycles[ch],
                freq=cfg["pulse_freq"],
                gen_ch=cfg["res_ch"],
            )
        self.set_pulse_registers(
            ch=cfg["res_ch"],
            style="const",
            freq=f_res,
            phase=cfg["res_phase"],
            gain=cfg["pulse_gain"],
            length=self.readout_tone_cycles,
        )

        if self.pi_reference:
            self._init_pi_reference()
        if self.event_trigger:
            self._init_event_trigger()

        self.sync_all(200)

    def _init_event_trigger(self):
        """Check the event_trigger_* cfg keys and load the first shot into the shot register."""
        cfg = self.cfg
        shot = int(cfg["event_trigger_shot"])
        every = cfg["event_trigger_every"]
        pin = int(cfg["event_trigger_pin"])
        width_us = float(cfg["event_trigger_width_us"])
        n_shots = int(cfg["shots"])
        if not 0 <= shot < n_shots:
            raise ValueError(f"event_trigger_shot {shot} is not a shot of 0..{n_shots - 1}")
        if every is not None and int(every) < 1:
            raise ValueError(f"event_trigger_every must be >= 1 shot (got {every})")
        pins = self.soccfg["tprocs"][0]["output_pins"]
        if not 0 <= pin < len(pins):
            raise ValueError(f"event_trigger_pin {pin}: the board has pins 0..{len(pins) - 1}")
        if pins[pin][0] != "output":
            raise ValueError(f"event_trigger_pin {pin} is not an output pin: {pins[pin]}")
        if self.pi_reference and pin == 0:
            raise ValueError("pin 0 pulses before every pi pulse of pi_reference; use another pin")
        if width_us <= 0:
            raise ValueError(f"event_trigger_width_us must be positive (got {width_us})")
        # the pulse shares output port 0 with the ADC triggers and trigger() rewrites the whole
        # port, so it must be over before the next shot's readout trigger
        if EVENT_TRIGGER_GAP_US + width_us >= cfg["relax_delay"]:
            raise ValueError(
                f"event trigger ({EVENT_TRIGGER_GAP_US} us after the readout + "
                f"{width_us} us wide) must end inside relax_delay ({cfg['relax_delay']} us)"
            )
        self.event_shot = shot
        self.event_every = None if every is None else int(every)
        self.event_n_shots = n_shots
        self.event_pin = pin
        self.event_width_cycles = self.us2cycles(width_us)
        self.event_gap_cycles = self.us2cycles(EVENT_TRIGGER_GAP_US)
        self.regwi(0, _EVENT_REG, shot, "event trigger: next shot to fire on")

    def _event_trigger(self):
        """Pulse the event pin if this shot is the one in _EVENT_REG (then advance it by every).

        Placed after the shot's last readout and before its relax_delay sync, EVENT_TRIGGER_GAP_US
        after the readout window ends. A pin-only trigger moves no timestamp, so the sync that
        follows, and with it the shot period, is the plain program's.
        """
        self.event_t_cycles = (
            int(self.get_max_timestamp(gens=True, ros=True)) + self.event_gap_cycles
        )
        self.label("EVENT_TRIGGER")  # scheduled_event_offset_cycles() measures up to here
        self.condj(0, _SHOT_COUNTER_REG, "!=", _EVENT_REG, "EVENT_SKIP")
        self.trigger(pins=[self.event_pin], t=self.event_t_cycles, width=self.event_width_cycles)
        if self.event_every is not None:
            self.mathi(0, _EVENT_REG, _EVENT_REG, "+", self.event_every)
        self.label("EVENT_SKIP")

    def _init_pi_reference(self):
        """Qubit generator + Gaussian pi pulse (4 sigma), as SingleShotProgram's."""
        cfg = self.cfg
        if cfg["sigma"] <= 0:
            raise ValueError("cfg['sigma'] must be positive")
        self.declare_gen(ch=cfg["qubit_ch"], nqz=cfg["qubit_nqz"])
        sigma = self.us2cycles(cfg["sigma"], gen_ch=cfg["qubit_ch"])
        self.add_gauss(ch=cfg["qubit_ch"], name="qubit", sigma=sigma, length=4 * sigma)
        f_pi = cfg.get("pi_reference_freq")
        self.pi_freq_mhz = float(cfg["f_ge"] if f_pi is None else f_pi)
        self.pi_freq_reg = self.freq2reg(self.pi_freq_mhz, gen_ch=cfg["qubit_ch"])
        trig_length = cfg["trig_buffer_start"] + cfg["trig_buffer_end"] + cfg["sigma"] * 4
        self.flattop_cycles = None
        if cfg.get("flattop_length") is not None:
            self.flattop_cycles = self.us2cycles(cfg["flattop_length"], gen_ch=cfg["qubit_ch"])
            trig_length += cfg["flattop_length"]
        self.trig_length = self.us2cycles(trig_length)

    def _readout(self, last=True):
        """Readout + relax_delay. With the event trigger, the shot's last readout has the
        trigger between measure and its sync: measure(syncdelay=X) is measure() + sync_all(X)."""
        if not (last and self.event_trigger):
            self.measure(
                pulse_ch=self.cfg["res_ch"],
                adcs=self.ro_chs,
                adc_trig_offset=self.adc_trig_offset_cycles,
                wait=True,
                syncdelay=self.us2cycles(self.cfg["relax_delay"]),
            )
            return
        self.measure(
            pulse_ch=self.cfg["res_ch"],
            adcs=self.ro_chs,
            adc_trig_offset=self.adc_trig_offset_cycles,
            wait=True,
        )
        self._event_trigger()
        self.sync_all(self.us2cycles(self.cfg["relax_delay"]))

    def body(self):
        self.sync_all()
        self._readout(last=not self.pi_reference)
        if self.pi_reference:
            cfg = self.cfg
            self.trigger(
                pins=[0],
                t=self.us2cycles(cfg["trig_delay"] - cfg["trig_buffer_start"]),
                width=self.trig_length,
            )
            if self.flattop_cycles is not None:
                self.setup_and_pulse(
                    ch=cfg["qubit_ch"],
                    style="flat_top",
                    freq=self.pi_freq_reg,
                    phase=0,
                    gain=cfg["qubit_gain"],
                    waveform="qubit",
                    length=self.flattop_cycles,
                )
            else:
                self.setup_and_pulse(
                    ch=cfg["qubit_ch"],
                    style="arb",
                    freq=self.pi_freq_reg,
                    phase=0,
                    gain=cfg["qubit_gain"],
                    waveform="qubit",
                )
            self.sync_all(self.us2cycles(0.05))
            self.label("PI_READOUT")  # scheduled_pi_offset_cycles() measures up to here
            self._readout()

    def acquire(self, soc, load_pulses=True, progress=False):
        super().acquire(soc, load_pulses=load_pulses, progress=progress)
        return self.collect_shots()

    def collect_shots(self):
        """(all_i, all_q) of the undriven readouts; with pi_reference the pi-pulsed ones go to
        self.pi_shots = (pi_i, pi_q), same layout."""
        all_i = []
        all_q = []
        pi_i, pi_q = [], []
        n_reads = 2 if self.pi_reference else 1
        # di_buf is rep-averaged in qick >= 0.2.29x; raw_shot_buffers returns the raw
        # per-shot stream (docs/architecture.md#readout-buffers).
        di_buf, dq_buf = raw_shot_buffers(self)
        for i in range(len(di_buf)):
            ro_ch = self.cfg["ro_chs"][i]
            norm = self.readout_window_cycles[ro_ch]
            # rep-major: [rep0 read0, rep0 read1, rep1 read0, ...]
            di = np.asarray(di_buf[i]).reshape((self.cfg["reps"], n_reads)) / norm
            dq = np.asarray(dq_buf[i]).reshape((self.cfg["reps"], n_reads)) / norm
            all_i.append(di[:, 0].reshape((1, self.cfg["reps"])))
            all_q.append(dq[:, 0].reshape((1, self.cfg["reps"])))
            if self.pi_reference:
                pi_i.append(di[:, 1].reshape((1, self.cfg["reps"])))
                pi_q.append(dq[:, 1].reshape((1, self.cfg["reps"])))
        if self.pi_reference:
            self.pi_shots = (pi_i, pi_q)
        return all_i, all_q

    def scheduled_pi_offset_cycles(self):
        """tProc cycles from the undriven readout to the pi-pulsed one (same rep).

        Both readouts sit at the same offset from their own sync point, so this is the sum of
        the synci immediates from LOOP_J to the PI_READOUT label.
        """
        plist = self.prog_list
        start = next(i for i, x in enumerate(plist) if x.get("label") == "LOOP_J")
        end = next(i for i, x in enumerate(plist) if x.get("label") == "PI_READOUT")
        return int(sum(x["args"][0] for x in plist[start:end] if x["name"] == "synci"))

    def scheduled_pi_offset_us(self):
        f_time = float(self.soccfg["tprocs"][0]["f_time"])
        return self.scheduled_pi_offset_cycles() / f_time

    def scheduled_event_offset_cycles(self):
        """tProc cycles from the start of a shot to the event trigger's rising edge: the synci
        immediates from LOOP_J to the EVENT_TRIGGER label plus the trigger's own time."""
        plist = self.prog_list
        start = next(i for i, x in enumerate(plist) if x.get("label") == "LOOP_J")
        end = next(i for i, x in enumerate(plist) if x.get("label") == "EVENT_TRIGGER")
        synced = sum(x["args"][0] for x in plist[start:end] if x["name"] == "synci")
        return int(synced + self.event_t_cycles)

    def scheduled_event_offset_us(self):
        f_time = float(self.soccfg["tprocs"][0]["f_time"])
        return self.scheduled_event_offset_cycles() / f_time

    def event_trigger_shots(self):
        """Indices of the shots the event trigger fires on in one acquisition."""
        if self.event_every is None:
            return np.array([self.event_shot], dtype=np.int64)
        return np.arange(self.event_shot, self.event_n_shots, self.event_every, dtype=np.int64)

    def scheduled_rep_period_cycles(self):
        """Per-shot period of the emitted tProc schedule, in tProc cycles.

        Only synci immediates advance tProc time; the waiti from
        measure(wait=True) does not.
        """
        plist = self.prog_list
        start = next(i for i, x in enumerate(plist) if x.get("label") == "LOOP_J")
        end = next(i for i, x in enumerate(plist) if x["name"] == "loopnz")
        t = 0
        for inst in plist[start:end]:
            if inst["name"] == "synci":
                t += inst["args"][0]
            elif inst["name"] == "sync":
                raise RuntimeError(
                    "register-based sync inside the rep loop: the shot period "
                    "is no longer a compile-time constant, so the time axis of "
                    "the single-shot series cannot be derived from the schedule"
                )
        return int(t)

    def scheduled_rep_period_us(self):
        f_time = float(self.soccfg["tprocs"][0]["f_time"])
        return self.scheduled_rep_period_cycles() / f_time


class UndrivenSingleShotPiRefProgram(UndrivenSingleShotProgram):
    """Undriven readout, relax_delay, pi pulse, readout, relax_delay per rep: the pi-pulsed
    reference of the parity proof. Reads qubit_ch, qubit_nqz, sigma, qubit_gain, f_ge (or
    pi_reference_freq), the trig_* keys and flattop_length from cfg."""

    pi_reference = True


# Cloud scalars kept per point: also the *_raw columns and the sweep summary.
_CLOUD_SCALARS = ("n_blobs", "separation_sigma", "secondary_population", "sigma_along_axis")
_CLOUD_KEYS = (
    "labels",
    "projection",
    "center",
    "cov",
    "axis",
    "axis_angle",
    "n_blobs",
    "blob_weights",
    "blob_means_proj",
    "blob_sigmas_proj",
    "blob_centers_iq",
    "separation_sigma",
    "secondary_population",
    "bic_1",
    "bic_2",
    "rms_radius",
    "sigma_along_axis",
    "sigma_across_axis",
)
# Written with a ts_ prefix; acf_fit_ok is int-cast separately.
_TS_KEYS = (
    "threshold",
    "states",
    "n_transitions",
    "n_01",
    "n_10",
    "occupancy",
    "time_in_state_us",
    "dwell_mean_us",
    "dwell_counted",
    "gamma01_hz",
    "gamma10_hz",
    "gamma_mean_hz",
    "tau_dwell_us",
    "samples_per_dwell",
    "acf_tau_corr_us",
    "acf_gamma_hz",
    "acf_amplitude",
    "acf_noise_variance",
    "acf_lags_us",
    "acf",
    "bin_sizes",
    "bin_dt_us",
    "bin_rate_hz",
    "bin_n_switches",
    "hmm_gamma01_hz",
    "hmm_gamma10_hz",
    "hmm_gamma01_err_hz",
    "hmm_gamma10_err_hz",
    "hmm_gamma_mean_hz",
    "hmm_emission_snr",
    "hmm_n_samples",
)
_SWEEP_TS_SCALARS = ("gamma_mean_hz", "acf_gamma_hz")

# On-disk layout of the h5 (save_data only; self.data keeps every key in float64 for
# display()). Per read tag r: full-length float traces as float32 (~6e-8 relative, far below
# readout noise), 0/1 label traces as uint8, an averaged trace that equals its raw twin
# (shot_average == 1) as an h5py SoftLink to it, and the per-read index/time axes dropped:
# shot_index = arange(N), shot_time_us = shot_index * scheduled_rep_period_us,
# ts_index = arange(N // n) * n + (n - 1) / 2 with n = shot_average, ts_time_us = ts_index *
# scheduled_rep_period_us. The ModifiedRamsey aliases shots_i/shots_q are SoftLinks to the
# first read's i_raw/q_raw; shot_index (uint32) and shot_time_us stay one real copy each.
_DISK_FLOAT32 = ("i_raw", "q_raw", "projection_raw", "i", "q", "projection", "pi_i_raw", "pi_q_raw")
_DISK_UINT8 = ("labels", "ts_states", "pr_states_undriven", "pr_states_pi")
_DISK_DROPPED = ("shot_index", "shot_time_us", "ts_index", "ts_time_us")
_DISK_TWINS = (("i", "i_raw"), ("q", "q_raw"), ("projection", "projection_raw"))
_MR_LINKED = (("shots_i", "i_raw"), ("shots_q", "q_raw"))


_DISK_NATIVE = (np.float32, np.uint8, np.uint32)  # written as-is; everything else via h5_array


def _disk_array(key, value):
    """The array save_data writes for `key`: a _DISK_NATIVE array as-is, else h5_array's."""
    try:
        arr = np.asarray(value)
    except ValueError:  # ragged: let h5_array raise its TypeError naming the key
        arr = None
    if arr is not None and arr.dtype in _DISK_NATIVE:
        return arr
    return h5_array(key, value)


def _disk_layout(payload):
    """(datasets, links) to write for an UndrivenSingleShot payload; `payload` is not modified.

    datasets maps key -> value (numpy arrays already in their on-disk dtype where it is not
    float64); links maps key -> target key, written as h5py SoftLinks (followed transparently
    on read). Handles the single-bias layout and the charge-sweep V<k>_ layout.
    """
    datasets = dict(payload)
    links = {}
    bias = (re.match(r"V(\d+)_", k) for k in payload)
    prefixes = sorted({m.group(0) for m in bias if m}, key=lambda p: int(p[1:-1]))
    for prefix in prefixes or [""]:
        tags = [str(r) for r in np.atleast_1d(payload[prefix + "read_indices"]).tolist()]
        for tag in tags:
            for name in _DISK_DROPPED:
                datasets.pop(prefix + name + tag, None)
            for avg, raw in _DISK_TWINS:
                a, b = payload.get(prefix + avg + tag), payload.get(prefix + raw + tag)
                if a is not None and b is not None and np.array_equal(a, b):
                    datasets.pop(prefix + avg + tag)
                    links[prefix + avg + tag] = prefix + raw + tag
            for name in _DISK_FLOAT32:
                key = prefix + name + tag
                if key in datasets:
                    datasets[key] = np.asarray(datasets[key], dtype=np.float32)
            for name in _DISK_UINT8:
                key = prefix + name + tag
                if key in datasets:
                    vals = np.asarray(datasets[key])
                    if vals.size == 0 or (vals.min() >= 0 and vals.max() <= 3):
                        datasets[key] = vals.astype(np.uint8)
        if tags:
            for alias, raw in _MR_LINKED:
                if prefix + alias in datasets:
                    datasets.pop(prefix + alias)
                    links[prefix + alias] = prefix + raw + tags[0]
        if prefix + "shot_index" in datasets:
            datasets[prefix + "shot_index"] = np.asarray(
                datasets[prefix + "shot_index"], dtype=np.uint32
            )
    if prefixes:
        # sweep: the unprefixed ModifiedRamsey aliases point at the first bias
        for alias in ("shots_i", "shots_q", "shot_index", "shot_time_us"):
            target = prefixes[0] + alias
            if alias in datasets and (target in datasets or target in links):
                datasets.pop(alias)
                links[alias] = links.get(target, target)
    return datasets, links


def _write_disk_layout(exp, payload, config_text=None):
    """Write `payload` to exp.fname in the _disk_layout form (+ provenance, + `config` attr).

    Every key is converted before the file is opened, so one bad key raises TypeError naming
    it and nothing is written; re-saving a key replaces it.
    """
    datasets, links = _disk_layout(payload)
    arrays = {key: _disk_array(key, value) for key, value in datasets.items()}
    with exp.datafile() as f:
        for key, value in arrays.items():
            if value.dtype in _DISK_NATIVE:
                if key in f:
                    del f[key]
                f.create_dataset(key, data=value, maxshape=(None,) * value.ndim)
            else:
                f.add(key, value)
        for key, target in links.items():
            if key in f:
                del f[key]
            f[key] = h5py.SoftLink("/" + target)
        if config_text is not None:
            f.attrs["config"] = config_text
        write_h5_provenance(f, exp)  # also on a partial save; never raises


# Showcase trace figure (`<data>_trace.png`; the figure is qicklab.analysis.telegraph_trace's).
_TRACE_WINDOW_MS = 20.0
_TRACE_SMOOTH_US = 250.0
_TRACE_MAX_SHOTS = 1_000_000


def _trace_inputs(d, prefix, tag):
    """(i, q, t_us) raw shots of one bias / read, from the in-memory dict or a loaded h5."""
    i = d.get(prefix + "i_raw" + tag, d.get(prefix + "i" + tag))
    q = d.get(prefix + "q_raw" + tag, d.get(prefix + "q" + tag))
    if i is None or q is None:
        return None
    i, q = np.asarray(i), np.asarray(q)
    t = d.get(prefix + "shot_time_us" + tag, d.get(prefix + "shot_time_us"))
    if t is None or np.asarray(t).size != i.size:
        period = float(
            np.asarray(
                d.get(prefix + "scheduled_rep_period_us", d.get("scheduled_rep_period_us", np.nan))
            )
        )
        t = np.arange(i.size) * period
    return i, q, np.asarray(t)


def _best_trace_point(d, prefixes, tag):
    """(quality, k) of the prefix to show or park at (park_index: the largest slow signal among those
    with two blobs), or (None, None)."""
    points = []  # (k, score, slow signal); the qualities hold the shots, too much for every bias
    for k, prefix in enumerate(prefixes):
        shots = _trace_inputs(d, prefix, tag)
        if shots is None:
            continue
        qual = trace_point_quality(*shots, max_shots=_TRACE_MAX_SHOTS)
        dt_us = float(np.median(np.diff(shots[2][:1000]))) if shots[2].size > 1 else np.nan
        slow = slow_signal(qual["i"], qual["q"], qual["keep"], dt_us)
        points.append((k, qual["score"], slow))
    if not points:
        return None, None
    ks, scores, slow = zip(*points, strict=True)
    k = ks[park_index(scores, slow)]
    if k != ks[-1]:
        shots = _trace_inputs(d, prefixes[k], tag)
        qual = trace_point_quality(*shots, max_shots=_TRACE_MAX_SHOTS)
    return qual, k


class _LiveFeed:
    """Streams one acquisition's undriven reads to the live-rate monitor while qick acquires
    (docs/experiments/undriven_single_shot.md#live-rate-monitor).

    `link`: a LiveRateLink (anything with send(dict)). Hooked into the acquire through
    StreamTap: on_start once per (re)started readout, on_chunk per poll_data. Keeps the wall
    clock of every chunk (`walls`, `counts`: reps received by then) for the h5. `part`: the
    charge-sweep bias (V<k>), which shares the file with the other biases; "" otherwise.
    """

    def __init__(self, link, exp, progs, part=""):
        self.link, self.exp, self.progs, self.part = link, exp, progs, part
        self.count, self.walls, self.counts = 0, [], []
        self.n_reads, self.norm = 1, 1.0
        self.event_shots = np.zeros(0, dtype=np.int64)

    def on_start(self, total_count, *args, **kwargs):
        prog = self.progs[-1]
        cfg = self.exp.cfg
        ro_ch = cfg["ro_chs"][0]
        self.norm = float(prog.readout_window_cycles[ro_ch])
        self.n_reads = 2 if getattr(prog, "pi_reference", False) else 1
        # event trigger: a marker on each fired shot, placed by rep (not by arrival time)
        self.event_shots = (
            prog.event_trigger_shots()
            if getattr(prog, "event_trigger", False)
            else np.zeros(0, dtype=np.int64)
        )
        self.count, self.walls, self.counts = 0, [], []
        fname = str(self.exp.fname)
        label = fname.replace("\\", "/").rsplit("/", 1)[-1].replace("_data.h5", "")
        self.link.send(
            dict(
                kind="start",
                label=label + (f"_{self.part}" if self.part else ""),
                fname=fname,
                part=self.part,
                qubit=cfg.get("Read_Indeces"),
                bias_v=cfg.get("current_voltage"),
                rep_period_us=float(prog.scheduled_rep_period_us()),
                shots=int(total_count),
                pi_reference=self.n_reads == 2,
                wall=time.time(),
            )
        )

    def on_chunk(self, new_data):
        for new_points, (data, _stats) in new_data:
            if not new_points:
                continue
            # rep-major [rep0 read0, rep0 read1, rep1 read0, ...] of the first readout channel;
            # read 0 is the undriven one (collect_shots)
            raw = np.asarray(data[0]).reshape(new_points, self.n_reads, 2)[:, 0, :] / self.norm
            self.link.send(
                dict(
                    kind="chunk",
                    n0=self.count,
                    iu=raw[:, 0].astype(np.float32),
                    qu=raw[:, 1].astype(np.float32),
                    wall=time.time(),
                )
            )
            n0, self.count = self.count, self.count + int(new_points)
            ev = self.event_shots
            for k in ev[(ev >= n0) & (ev < self.count)].tolist():
                self.link.send(dict(kind="mark", label=f"trigger {k}", rep=k, wall=time.time()))
        self.walls.append(time.time())
        self.counts.append(self.count)

    def stop(self, reason):
        try:
            self.link.send(dict(kind="stop", n=self.count, wall=time.time(), reason=reason))
        except Exception:
            traceback.print_exc()


def best_charge_bias(d):
    """The charge-sweep bias with the largest parity splitting, for charge_park_every.

    `d`: a charge-sweep data dict (sweep_voltages, read_indices, V<k>_ raw shots). Judged on
    the first read, after gating the readout dropout: the bias with the largest slow signal among those
    that show two blobs (park_index). The blob separation x balance does not decide: the thermal |e>
    cloud alone can score higher where the parity splitting vanishes.
    Returns {index, voltage, separation_sigma, weights, score}, or None when no bias
    shows two blobs.
    """
    volts = np.asarray(d["sweep_voltages"], dtype=float)
    tag = str(int(np.atleast_1d(d["read_indices"])[0]))
    best, k = _best_trace_point(d, [f"V{k}_" for k in range(volts.size)], tag)
    if best is None or not (np.isfinite(best["separation_sigma"]) and best["score"] > 0):
        return None
    return {
        "index": int(k),
        "voltage": float(volts[k]),
        "separation_sigma": float(best["separation_sigma"]),
        "weights": np.asarray(best["weights"], dtype=float),
        "score": float(best["score"]),
    }


class UndrivenSingleShot(ExperimentClass):
    """Acquire + display the undriven single-shot IQ cloud and its telegraph stats.

    cfg: as SingleShotProgramFFMUX, plus optional blob_min_separation_sigma
    (default 2.0), shot_average, ts_bin_sizes, Read_Indeces, and charge_sweep.
    With shot_average > 1 the primary keys hold the AVERAGED points; the raw
    per-shot cloud is kept under *_raw.

    charge_sweep steps the yoko through voltage_start/end/step (half-open, needs
    yoko=), acquiring at each bias and returning to the starting voltage. Per-point
    records are prefixed V<k>_ in one h5 beside sweep_* summary arrays, which
    display() plots against voltage. charge_settle_s waits after each ramp.

    pi_reference=True (constructor argument): the parity proof, a pi-pulsed readout after
    every undriven one and the pr_* analysis; cfg may add pi_reference_freq, charge_period_v,
    parity_hmm_max_pairs (docs/experiments/undriven_single_shot.md#parity-proof).

    live (constructor argument, a LiveRateLink): stream the undriven reads to the live-rate
    monitor while acquiring and save the chunk wall clocks as live_chunk_wall_clock /
    live_chunk_count (docs/experiments/undriven_single_shot.md#live-rate-monitor). None: off,
    and nothing is set or saved.

    event_trigger (constructor argument, {shot, every, pin, width_us}; event_trigger_settings
    fills the defaults): a tProc marker-pin pulse after the readout of shot `shot` (and every
    `every` shots after it) of each acquisition, to start an external instrument; written to the
    cfg as event_trigger_*, and the fired shots and their times saved as event_trigger_*
    (docs/experiments/undriven_single_shot.md#event-trigger). None: off, nothing set or saved.
    """

    pi_reference = False
    live = None
    event_trigger = None

    def _parity_results(self):
        return getattr(self, "parity", {})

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
        pi_reference=False,
        live=None,
        event_trigger=None,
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
        self.yoko = yoko
        # parity proof (docs/experiments/undriven_single_shot.md#parity-proof). Off by default
        # and then nothing is set or read, so the off path is the plain experiment.
        if pi_reference:
            self.pi_reference = True
            self.parity = {}
            self.cfg["pi_reference"] = True  # for the record; not read back
        if live is not None:
            self.live = live  # the cfg is not touched: the live view changes no measurement
        if event_trigger is not None:
            ev = event_trigger_settings(event_trigger)
            self.event_trigger = ev
            # read back by the program (it compiles from the cfg) and kept in the record
            self.cfg["event_trigger_shot"] = ev["shot"]
            self.cfg["event_trigger_every"] = ev["every"]
            self.cfg["event_trigger_pin"] = ev["pin"]
            self.cfg["event_trigger_width_us"] = ev["width_us"]

    def _read_indices(self, n_reads):
        read_indices = self.cfg.get("Read_Indeces", None)
        if read_indices is None:
            return list(range(n_reads))
        return np.atleast_1d(read_indices).astype(int).tolist()[:n_reads]

    def _sweep_voltages(self):
        """Charge-bias points for the sweep, or None when it is switched off."""
        if not self.cfg.get("charge_sweep", False):
            return None
        if self.yoko is None:
            raise ValueError(
                "cfg['charge_sweep'] needs a yoko: UndrivenSingleShot(..., yoko=ctx.yoko)"
            )
        missing = [k for k in ("voltage_start", "voltage_end", "voltage_step") if k not in self.cfg]
        if missing:
            # rebuild_singleshot_config() drops charge_params, so these arrive
            # through US_params -> overrides rather than from the base config.
            raise ValueError(
                f"cfg['charge_sweep'] needs {missing} in the config (set them in US_params)"
            )
        if self.cfg["voltage_step"] == 0:
            raise ValueError("cfg['voltage_step'] must be non-zero")
        # half-open like np.arange: voltage_end itself is not measured
        v = np.arange(self.cfg["voltage_start"], self.cfg["voltage_end"], self.cfg["voltage_step"])
        if v.size == 0:
            raise ValueError(
                f"empty charge sweep: voltage_start={self.cfg['voltage_start']} "
                f"voltage_end={self.cfg['voltage_end']} "
                f"voltage_step={self.cfg['voltage_step']} (check the step sign)"
            )
        if np.any(np.abs(v) > 10):
            # check the whole grid before moving (ramp_to would only stop at the first bad point)
            raise ValueError(f"charge sweep exceeds +-10 V: {v.min()} to {v.max()}")
        return v

    def acquire(self, progress=False):
        voltages = self._sweep_voltages()
        if voltages is None:
            return self._acquire_at_bias()

        v_return = float(self.yoko.query(":SOUR:LEV?"))
        settle_s = float(self.cfg.get("charge_settle_s", 0.0))
        merged, summary = {}, {}
        n_done, read_indices = 0, []
        # finally: an abort (error, Ctrl-C) must not leave the bias parked at an
        # arbitrary point, since every later measurement in the run would use it.
        try:
            for k, voltage in enumerate(voltages):
                print(f"[UndrivenSingleShot] charge bias {k + 1}/{len(voltages)}: {voltage:.6f} V")
                ramp_to(self.yoko, float(voltage))
                if settle_s:
                    time.sleep(settle_s)
                self.cfg["current_voltage"] = float(voltage)
                for key, val in self._acquire_at_bias(raw_prefix=f"V{k}_")["data"].items():
                    merged[f"V{k}_{key}"] = val
                for read_index in self.results:
                    for name in _CLOUD_SCALARS:
                        summary.setdefault(f"sweep_{name}{read_index}", []).append(
                            self.results[read_index][name]
                        )
                    for name in _SWEEP_TS_SCALARS:
                        summary.setdefault(f"sweep_{name}{read_index}", []).append(
                            self.timeseries[read_index][name]
                        )
                    for name in PR_SWEEP_SCALARS if read_index in self._parity_results() else ():
                        summary.setdefault(f"sweep_pr_{name}{read_index}", []).append(
                            self.parity[read_index][name]
                        )
                read_indices = sorted(self.results)
                n_done = k + 1
        except BaseException as err:
            # keep the completed biases (docs/experiments/undriven_single_shot.md#outputs)
            self._save_partial_sweep(merged, summary, voltages, read_indices, n_done, err)
            raise
        finally:
            ramp_to(self.yoko, v_return)

        payload = self._sweep_payload(merged, summary, voltages, read_indices, n_done)
        if self.pi_reference:
            payload.update(self._parity_period(payload))
        self.data = {"config": self.cfg, "data": payload}
        return self.data

    def _parity_period(self, payload):
        """pr_period_<key><r>: the |g> and |e> splittings vs bias fitted with one 2e period.

        Never raises: a failed fit prints and returns no keys for that read.
        """
        out = {}
        hint = self.cfg.get("charge_period_v")
        v = np.asarray(payload["sweep_voltages"], dtype=float)
        for r in np.atleast_1d(payload["read_indices"]).tolist():
            curves = {
                q: payload.get(f"sweep_pr_sep_{q}_sigma{r}")
                for q in ("g", "e")
                if f"sweep_pr_sep_{q}_sigma{r}" in payload
            }
            if not curves:
                continue
            try:
                fit = fit_parity_period(v, curves, period_hint=hint)
            except Exception as err:
                print(f"[UndrivenSingleShot] read {r}: 2e-period fit failed ({err!r})")
                continue
            names = list(curves)
            out.update(
                {
                    f"pr_period_ok{r}": int(fit["ok"]),
                    f"pr_period_periodic{r}": int(fit["periodic"]),
                    f"pr_period_v{r}": fit["period_v"],
                    f"pr_period_err_v{r}": fit["period_err_v"],
                    f"pr_period_v0{r}": fit["v0"],
                    f"pr_period_v0_err{r}": fit["v0_err"],
                    f"pr_period_delta_bic{r}": fit["delta_bic"],
                    f"pr_period_delta_bic_aperiodic{r}": fit["delta_bic_aperiodic"],
                    f"pr_period_hint_v{r}": fit["period_hint_v"],
                    f"pr_period_ratio{r}": fit["period_ratio"],
                    f"pr_period_consistent{r}": int(fit["period_consistent"]),
                    f"pr_period_nodes_v{r}": fit["nodes_v"],
                    f"pr_period_curves{r}": np.array([ord(q) for q in names], dtype=np.uint8),
                    f"pr_period_amp{r}": np.array([fit["amp"][q] for q in names]),
                    f"pr_period_amp_err{r}": np.array([fit["amp_err"][q] for q in names]),
                    f"pr_period_floor{r}": np.array([fit["floor"][q] for q in names]),
                }
            )
            print(
                f"[UndrivenSingleShot] read {r}: blob splitting vs bias "
                + (
                    f"follows |cos| with 2e period {fit['period_v'] * 1e3:.4g} +/- "
                    f"{fit['period_err_v'] * 1e3:.2g} mV (nodes "
                    + ", ".join(f"{x * 1e3:.4g}" for x in fit["nodes_v"])
                    + f" mV; delta BIC vs flat {fit['delta_bic']:.1f})"
                    if fit["periodic"]
                    else f"is NOT periodic (delta BIC vs flat {fit['delta_bic']:.1f}, vs a line or "
                    f"a step {fit['delta_bic_aperiodic']:.1f})"
                )
            )
            if hint is not None and fit["periodic"]:
                print(
                    f"    expected 2e period {float(hint) * 1e3:.4g} mV: ratio "
                    f"{fit['period_ratio']:.3f} -> "
                    + ("consistent" if fit["period_consistent"] else "INCONSISTENT")
                )
            for w in fit["warnings"]:
                print(f"    WARNING: {w}")
        return out

    @staticmethod
    def _sweep_payload(merged, summary, voltages, read_indices, n_done):
        """The sweep record for the first `n_done` biases (all of them on a completed sweep)."""
        payload = {key: val for key, val in merged.items() if int(key[1 : key.index("_")]) < n_done}
        payload["sweep_voltages"] = np.asarray(voltages[:n_done], dtype=float)
        payload["read_indices"] = np.asarray(read_indices)
        payload.update({k: np.asarray(v[:n_done], dtype=float) for k, v in summary.items()})
        # Keep the unprefixed ModifiedRamsey aliases pointing at the first bias
        # point, so an offline loader keyed on them still opens a sweep file.
        for key in (
            "shots_i",
            "shots_q",
            "shot_index",
            "shot_time_us",
            "scheduled_rep_period_us",
            "gap_indices",
        ):
            payload[key] = payload["V0_" + key]
        return payload

    def _save_partial_sweep(self, merged, summary, voltages, read_indices, n_done, err):
        """Save the biases completed before `err`, marked with sweep_completed; never raises."""
        if n_done == 0:
            return
        try:
            print(
                f"[UndrivenSingleShot] sweep aborted after {n_done}/{len(voltages)} biases "
                f"({err!r}); saving the completed biases"
            )
            payload = self._sweep_payload(merged, summary, voltages, read_indices, n_done)
            payload["sweep_completed"] = n_done
            self.cfg["sweep_completed"] = n_done
            self.cfg["aborted"] = repr(err)
            self.data = {"config": self.cfg, "data": payload}
            self.save_data()
            self.save_config()
        except Exception:
            traceback.print_exc()
            print("[UndrivenSingleShot] partial save failed; re-raising the original error")

    def _acquire_at_bias(self, raw_prefix=""):
        """Acquire at the current bias, save the raw shots + schedule, then analyse.

        The raw record (read_indices, scheduled_rep_period_us, i_raw/q_raw per read and the
        ModifiedRamsey aliases) goes to the h5 under `raw_prefix` (V<k>_ in a charge sweep)
        before any analysis, so a fit that raises (or a Ctrl-C) loses no shots. The final
        save_data rewrites the same keys with the same values.
        """
        self.data = {"config": self.cfg, "data": {}}

        progs = []

        def make_prog():
            cls = UndrivenSingleShotPiRefProgram if self.pi_reference else UndrivenSingleShotProgram
            if self.event_trigger is not None:
                cls = _with_event_trigger(cls)
            progs.append(cls(self.soccfg, self.cfg))
            return progs[-1]

        # live view: the shots go to the monitor as they stream in (off: the plain soc)
        feed = soc = None
        if self.live is not None:
            if hasattr(self.live, "ensure_started"):
                self.live.ensure_started()  # reopens a monitor closed by hand
            feed = _LiveFeed(self.live, self, progs, part=raw_prefix.rstrip("_"))
            soc = StreamTap(self.soc, on_start=feed.on_start, on_chunk=feed.on_chunk)
        # fresh program per attempt on the stale-shot-counter race (docs/concepts/averaging.md)
        try:
            shots_i, shots_q = acquire_with_retry(
                make_prog,
                self.soc if soc is None else soc,
                label="UndrivenSingleShot",
                load_pulses=True,
            )
        except BaseException as err:
            if feed is not None:
                feed.stop(f"aborted: {err!r}")
            raise
        if feed is not None:
            feed.stop("done")
        prog = progs[-1]

        read_indices = self._read_indices(len(shots_i))
        min_sep = self.cfg.get("blob_min_separation_sigma", 2.0)
        n_avg = max(1, int(self.cfg.get("shot_average", 1)))
        bin_sizes = tuple(self.cfg.get("ts_bin_sizes", (1, 2, 4, 8, 16, 32, 64)))

        # sampling interval comes from the emitted tProc schedule, not a wall clock
        rep_period_us = float(prog.scheduled_rep_period_us())

        d = self.data["data"]
        d["read_indices"] = np.asarray(read_indices)
        d["scheduled_rep_period_us"] = rep_period_us
        d["shot_average"] = n_avg
        d["timeseries_dt_us"] = rep_period_us * n_avg
        # no gaps (rounds == 1); kept empty so the ModifiedRamsey loader sees one schema
        d["gap_indices"] = np.zeros(0, dtype=int)
        if feed is not None:
            # wall clock [unix s] at which the reps up to live_chunk_count had arrived: maps
            # shot index -> time of day, to line a marker or an external log up with the shots
            d["live_chunk_wall_clock"] = np.asarray(feed.walls, dtype=float)
            d["live_chunk_count"] = np.asarray(feed.counts, dtype=np.int64)
        if getattr(prog, "event_trigger", False):
            # rising edge of the marker pulse for shot k at shot_time_us[k] + offset
            fired = prog.event_trigger_shots()
            offset_us = float(prog.scheduled_event_offset_us())
            d["event_trigger_shots"] = fired
            d["event_trigger_offset_us"] = offset_us
            d["event_trigger_time_us"] = fired * rep_period_us + offset_us
            print(
                f"[UndrivenSingleShot] event trigger on pin {prog.event_pin}: "
                f"{fired.size} pulse(s), first at shot {fired[0]} "
                f"(t = {fired[0] * rep_period_us + offset_us:.3f} us)"
            )
        for i, read_index in enumerate(read_indices):
            tag = str(read_index)
            d["i_raw" + tag] = np.asarray(shots_i[i][0])
            d["q_raw" + tag] = np.asarray(shots_q[i][0])
            shot_index = np.arange(d["i_raw" + tag].size, dtype=float)
            d["shot_index" + tag] = shot_index
            d["shot_time_us" + tag] = shot_index * rep_period_us
        first = str(read_indices[0])
        d["shots_i"] = d["i_raw" + first]
        d["shots_q"] = d["q_raw" + first]
        d["shot_index"] = d["shot_index" + first]
        d["shot_time_us"] = d["shot_time_us" + first]
        pi_offset_us = None
        if getattr(prog, "pi_reference", False):
            # pi-pulsed reads of the same reps: shot k at shot_time_us[k] + pi_shot_offset_us
            pi_offset_us = float(prog.scheduled_pi_offset_us())
            d["pi_shot_offset_us"] = pi_offset_us
            d["pi_freq_mhz"] = prog.pi_freq_mhz
            pi_i, pi_q = prog.pi_shots
            for i, read_index in enumerate(read_indices):
                d["pi_i_raw" + str(read_index)] = np.asarray(pi_i[i][0])
                d["pi_q_raw" + str(read_index)] = np.asarray(pi_q[i][0])
        self._save_raw_shots(raw_prefix)
        self.results = {}
        self.timeseries = {}
        if self.pi_reference:
            self.parity = {}

        print(
            f"[UndrivenSingleShot] shot period {rep_period_us:.3f} us "
            f"(scheduled tProc schedule), shot_average={n_avg} -> "
            f"time-series sample period {rep_period_us * n_avg:.3f} us"
        )

        for read_index in read_indices:
            tag = str(read_index)
            i_shots = d["i_raw" + tag]
            q_shots = d["q_raw" + tag]

            raw = analyze_undriven_cloud(i_shots, q_shots, min_separation_sigma=min_sep)

            if n_avg > 1:
                i_ts, q_ts, idx_center, n_dropped = block_average_shots(i_shots, q_shots, n_avg)
                res = analyze_undriven_cloud(i_ts, q_ts, min_separation_sigma=min_sep)
                if n_dropped:
                    print(
                        f"    dropped {n_dropped} trailing shot(s) that do "
                        f"not fill a block of {n_avg}"
                    )
                if res["n_shots"] < 32:
                    print(
                        f"    WARNING: only {res['n_shots']} averaged points; "
                        f"the time series is too short to say much"
                    )
            else:
                i_ts, q_ts = i_shots, q_shots
                idx_center = np.arange(i_shots.size, dtype=float)
                n_dropped = 0
                res = raw

            self.results[read_index] = res

            # projection is affine, so block-averaging commutes with it: raw and
            # averaged traces share one axis, and at n_avg == 1 they are identical.
            raw_proj = (
                res["projection"]
                if n_avg == 1
                else project_onto_axis(i_shots, q_shots, res["center"], res["axis"])
            )
            ts = analyze_undriven_timeseries(
                res,
                rep_period_us * n_avg,
                raw_projection=raw_proj,
                raw_dt_us=rep_period_us,
                bin_sizes=bin_sizes,
            )
            self.timeseries[read_index] = ts

            # i/q/labels/... describe the points the blob fit saw: raw when
            # shot_average == 1, averaged otherwise.
            d["i" + tag] = i_ts
            d["q" + tag] = q_ts
            for name in _CLOUD_KEYS:
                d[name + tag] = res[name]
            for name in _CLOUD_SCALARS:
                d[name + "_raw" + tag] = raw[name]
            d["projection_raw" + tag] = raw_proj
            d["n_dropped" + tag] = n_dropped

            d["ts_index" + tag] = idx_center
            d["ts_time_us" + tag] = idx_center * rep_period_us

            for name in _TS_KEYS:
                d["ts_" + name + tag] = ts[name]
            d["ts_acf_fit_ok" + tag] = int(ts["acf_fit_ok"])
            d["ts_hmm_identifiable" + tag] = int(ts["hmm_identifiable"])

            self._print_read_summary(read_index, raw, res, ts, min_sep, n_avg)

            if pi_offset_us is not None:
                self._analyze_parity_reference(d, tag, read_index, raw, rep_period_us, min_sep)

        return self.data

    def _analyze_parity_reference(self, d, tag, read_index, raw_cloud, rep_period_us, min_sep):
        """Four-blob fit, pair test and four-state HMM of one read; writes pr_<key><r>."""
        print(
            f"[UndrivenSingleShot] Read {read_index}: parity proof (pi reference at "
            f"{d['pi_freq_mhz']:.4f} MHz, gain {self.cfg.get('qubit_gain')} DAC, "
            f"{d['pi_shot_offset_us']:.2f} us after the undriven read)"
        )
        pr = analyze_parity_reference(
            d["i_raw" + tag],
            d["q_raw" + tag],
            d["pi_i_raw" + tag],
            d["pi_q_raw" + tag],
            rep_period_us,
            d["pi_shot_offset_us"],
            undriven_cloud=raw_cloud,
            min_separation_sigma=min_sep,
            hmm_max_pairs=int(self.cfg.get("parity_hmm_max_pairs", 20_000)),
        )
        self.parity[read_index] = pr
        for key, val in pr.items():
            if key != "warnings":
                d["pr_" + key + tag] = val
        print(
            f"    blob splitting |g> {pr['sep_g_sigma']:.2f} sigma, |e> {pr['sep_e_sigma']:.2f} "
            f"sigma, |g>-|e> {pr['sep_ge_sigma']:.2f} sigma; P(e) after the pi pulse "
            f"{pr['p_e_after_pi']:.2f}, in the undriven read "
            f"{pr['weights_undriven'][2] + pr['weights_undriven'][3]:.2f}, pi contrast "
            f"{pr['pi_contrast']:.2f}"
        )
        print(
            f"    pair test: phi = {pr['pair_phi']:.3f} over {pr['pair_n']} flipped reps "
            f"({pr['pair_z']:.1f} sigma above the shifted-record control "
            f"{pr['pair_phi_control']:.3f} +/- {pr['pair_phi_control_std']:.3f}) -> "
            + ("the blob survives the pi pulse: PARITY-LIKE" if pr["pair_ok"] else "NOT shown")
        )
        if pr["hmm_n_pairs"]:
            eta = pr["hmm_eta"]
            print(
                f"    four-state HMM ({pr['hmm_n_pairs']} reps): parity "
                f"gamma01={pr['hmm_gamma01_hz']:.1f} +/- {pr['hmm_gamma01_err_hz']:.1f} Hz, "
                f"gamma10={pr['hmm_gamma10_hz']:.1f} +/- {pr['hmm_gamma10_err_hz']:.1f} Hz; "
                f"qubit up {pr['hmm_gamma_up_hz']:.0f} / down {pr['hmm_gamma_down_hz']:.0f} Hz "
                f"(T1 {pr['hmm_t1_us']:.1f} us, P_e {pr['hmm_p_e_thermal']:.3f}); "
                f"pi flip {eta[0]:.3f} / {eta[1]:.3f}"
            )
        for w in pr["warnings"]:
            print(f"    WARNING: {w}")

    def _save_raw_shots(self, prefix=""):
        """Write the raw keys of self.data["data"] (all of it, before analysis) and the cfg.

        Writes to fname directly, not through save_data, and never raises: a failed early
        write is printed and the acquisition goes on to its normal save.
        """
        try:
            payload = {prefix + key: val for key, val in self.data["data"].items()}
            print(f"[UndrivenSingleShot] raw shots -> {self.fname}")
            _write_disk_layout(self, payload, json.dumps(self.cfg, cls=NumpyJSONEncoder))
        except Exception:
            traceback.print_exc()
            print("[UndrivenSingleShot] raw-shot save failed; continuing to the analysis")

    def _print_read_summary(self, read_index, raw, res, ts, min_sep, n_avg):
        what = f"{n_avg}-shot averages" if n_avg > 1 else "raw shots"
        print(
            f"[UndrivenSingleShot] Read {read_index} ({what}): "
            f"N={res['n_shots']}, "
            f"center=({res['center'][0]:.3f}, {res['center'][1]:.3f}), "
            f"cloud sigma major/minor={res['sigma_along_axis']:.3f}/"
            f"{res['sigma_across_axis']:.3f}, n_blobs={res['n_blobs']}"
        )
        if n_avg > 1:
            print(
                f"    raw per-shot cloud for comparison: n_blobs="
                f"{raw['n_blobs']}, separation={raw['separation_sigma']:.2f} "
                f"sigma, sigma along axis={raw['sigma_along_axis']:.3f}"
            )
        if res["n_blobs"] == 2:
            print(
                f"    two blobs: separation={res['separation_sigma']:.2f} sigma, "
                f"secondary population={100 * res['secondary_population']:.2f}%, "
                f"BIC 1-comp={res['bic_1']:.1f} vs 2-comp={res['bic_2']:.1f}"
            )
            print(
                f"    per-blob width along axis = "
                f"{res['blob_sigmas_proj'][0]:.3f} / "
                f"{res['blob_sigmas_proj'][1]:.3f} "
                f"(weights {res['blob_weights'][0]:.3f} / "
                f"{res['blob_weights'][1]:.3f}); centers "
                f"({res['blob_centers_iq'][0][0]:.3f}, "
                f"{res['blob_centers_iq'][0][1]:.3f}) and "
                f"({res['blob_centers_iq'][1][0]:.3f}, "
                f"{res['blob_centers_iq'][1][1]:.3f})"
            )
        elif res["n_blobs"] == 1:
            print(
                f"    single blob (BIC 1-comp={res['bic_1']:.1f} vs "
                f"2-comp={res['bic_2']:.1f}, separation="
                f"{res['separation_sigma']:.2f} sigma < "
                f"{min_sep} sigma threshold)"
            )

        span_ms = ts["n_samples"] * ts["dt_us"] * 1e-3
        print(
            f"    time series: {ts['n_samples']} points at "
            f"{ts['dt_us']:.1f} us ({span_ms:.1f} ms total)"
        )
        if ts["n_transitions"] and np.isfinite(ts["threshold"]):
            print(
                f"    {ts['n_transitions']} threshold crossings "
                f"({ts['n_01']} up / {ts['n_10']} down), occupancy "
                f"{100 * ts['occupancy'][0]:.1f}% / "
                f"{100 * ts['occupancy'][1]:.1f}%"
            )
            print(
                f"    dwell (Markov ML) state0={ts['tau_dwell_us'][0] * 1e-3:.3f} ms, "
                f"state1={ts['tau_dwell_us'][1] * 1e-3:.3f} ms; rates "
                f"gamma01={ts['gamma01_hz']:.1f} Hz, "
                f"gamma10={ts['gamma10_hz']:.1f} Hz"
            )
        if ts["hmm_identifiable"]:
            print(
                f"    HMM (noise-robust, {ts['hmm_n_samples']} samples): "
                f"gamma01={ts['hmm_gamma01_hz']:.1f} +/- {ts['hmm_gamma01_err_hz']:.1f} Hz, "
                f"gamma10={ts['hmm_gamma10_hz']:.1f} +/- {ts['hmm_gamma10_err_hz']:.1f} Hz"
            )
        if ts["acf_fit_ok"]:
            print(
                f"    autocorrelation (threshold-free): tau_corr="
                f"{ts['acf_tau_corr_us'] * 1e-3:.3f} ms -> gamma="
                f"{ts['acf_gamma_hz']:.1f} Hz, tau_dwell="
                f"{2 * ts['acf_tau_corr_us'] * 1e-3:.3f} ms"
            )
        if ts["bin_sizes"].size:
            sweep = ", ".join(f"{b}:{r:.1f}Hz" for b, r in zip(ts["bin_sizes"], ts["bin_rate_hz"]))
            print(f"    switch rate vs shots averaged -> {sweep}")
        for w in ts["warnings"]:
            print(f"    WARNING: {w}")

    @staticmethod
    def _time_unit(span_us):
        if span_us >= 1e6:
            return "s", 1e-6
        if span_us >= 1e3:
            return "ms", 1e-3
        return "us", 1.0

    def display(
        self, data=None, plotDisp=False, figNum=1, ran=None, max_trace_points=200_000, **kwargs
    ):
        if data is None:
            data = self.data
        d = data["data"]
        if "sweep_voltages" in d:
            return self._display_charge_sweep(d, plotDisp, figNum)

        read_indices = [int(r) for r in np.atleast_1d(d["read_indices"])]
        n_rows = len(read_indices)
        n_avg = int(np.asarray(d.get("shot_average", 1)))
        rep_period_us = float(np.asarray(d.get("scheduled_rep_period_us", np.nan)))

        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig = plt.figure(figNum, figsize=(13.5, 8.4 * n_rows))
        gs = fig.add_gridspec(2 * n_rows, 6, height_ratios=[1.15, 1.0] * n_rows)

        for row, read_index in enumerate(read_indices):
            tag = str(read_index)
            i_shots = np.asarray(d["i" + tag])
            q_shots = np.asarray(d["q" + tag])
            labels = np.asarray(d["labels" + tag])
            proj = np.asarray(d["projection" + tag])
            center = np.asarray(d["center" + tag])
            centers_iq = np.asarray(d["blob_centers_iq" + tag])
            weights = np.asarray(d["blob_weights" + tag])
            means = np.asarray(d["blob_means_proj" + tag])
            sigmas = np.asarray(d["blob_sigmas_proj" + tag])
            n_blobs = int(np.asarray(d["n_blobs" + tag]))
            sep_sigma = float(np.asarray(d["separation_sigma" + tag]))
            p_secondary = float(np.asarray(d["secondary_population" + tag]))
            i_raw = np.asarray(d.get("i_raw" + tag, i_shots))
            q_raw = np.asarray(d.get("q_raw" + tag, q_shots))
            raw_proj = np.asarray(d.get("projection_raw" + tag, proj))

            avg_label = f"{n_avg}-shot averages" if n_avg > 1 else "raw shots"

            ax = fig.add_subplot(gs[2 * row, 0:3])
            if n_avg > 1:
                ax.plot(
                    i_raw,
                    q_raw,
                    ".",
                    markersize=2.0,
                    alpha=0.12,
                    color="0.6",
                    zorder=1,
                    label="raw shots",
                )
            if n_blobs == 2:
                for lbl, colour in ((0, "tab:blue"), (1, "tab:red")):
                    sel = labels == lbl
                    ax.plot(
                        i_shots[sel],
                        q_shots[sel],
                        ".",
                        markersize=2.5,
                        alpha=0.35,
                        color=colour,
                        zorder=2,
                        label=f"blob {lbl} ({100 * weights[lbl]:.1f}%)",
                    )
                for lbl in (0, 1):
                    if not np.any(np.isnan(centers_iq[lbl])):
                        ax.plot(
                            centers_iq[lbl][0],
                            centers_iq[lbl][1],
                            "kx",
                            markersize=11,
                            markeredgewidth=2,
                            zorder=3,
                        )
            else:
                ax.plot(
                    i_shots,
                    q_shots,
                    ".",
                    markersize=2.5,
                    alpha=0.35,
                    color="tab:blue",
                    zorder=2,
                    label=avg_label,
                )
                ax.plot(center[0], center[1], "kx", markersize=11, markeredgewidth=2, zorder=3)
            ax.legend(markerscale=4, fontsize=8)
            ax.set_xlabel("I")
            ax.set_ylabel("Q")
            # Frame on the analysed points; the sqrt(n)-wider raw cloud may spill out.
            if i_shots.size:
                mid_i = 0.5 * (float(i_shots.max()) + float(i_shots.min()))
                mid_q = 0.5 * (float(q_shots.max()) + float(q_shots.min()))
                half = 0.55 * max(
                    float(i_shots.max() - i_shots.min()),
                    float(q_shots.max() - q_shots.min()),
                    1e-12,
                )
                ax.set_xlim(mid_i - half, mid_i + half)
                ax.set_ylim(mid_q - half, mid_q + half)
            ax.set_aspect("equal", adjustable="box")
            ax.grid(True, alpha=0.3)
            ax.set_title(f"Read {read_index}: undriven IQ cloud (N={len(i_shots)} {avg_label})")

            ax = fig.add_subplot(gs[2 * row, 3:6])
            nbins = max(30, int(np.sqrt(max(len(proj), 1))))
            if n_avg > 1:
                ax.hist(
                    raw_proj, bins=nbins, color="0.85", density=True, label="raw shots", zorder=0
                )
            counts, edges, _ = ax.hist(
                proj, bins=nbins, color="0.6", density=True, label=avg_label, zorder=1
            )
            grid = np.linspace(edges[0], edges[-1], 500)
            if np.isfinite(means[0]) and sigmas[0] > 0:
                components = {}
                total = np.zeros_like(grid)
                for lbl in range(2):
                    if not np.isfinite(means[lbl]) or not (sigmas[lbl] > 0):
                        continue
                    comp = (
                        weights[lbl]
                        / (sigmas[lbl] * np.sqrt(2 * np.pi))
                        * np.exp(-0.5 * ((grid - means[lbl]) / sigmas[lbl]) ** 2)
                    )
                    components[lbl] = comp
                    total = total + comp
                ax.plot(
                    grid,
                    total,
                    "k-",
                    linewidth=1.6,
                    zorder=2,
                    label=f"{max(n_blobs, 1)}-Gaussian fit",
                )
                if n_blobs == 2:
                    # Drawn over the total, which would otherwise hide the dominant one.
                    for lbl, colour in ((0, "tab:blue"), (1, "tab:red")):
                        if lbl in components:
                            ax.plot(
                                grid,
                                components[lbl],
                                "--",
                                linewidth=1.4,
                                color=colour,
                                zorder=3,
                                label=f"blob {lbl} ({100 * weights[lbl]:.1f}%)",
                            )
            threshold = float(np.asarray(d.get("ts_threshold" + tag, np.nan)))
            if np.isfinite(threshold):
                ax.axvline(
                    threshold,
                    color="k",
                    linestyle="--",
                    linewidth=1.2,
                    zorder=4,
                    label="decision threshold",
                )
            ax.legend(fontsize=8)
            ax.set_xlabel("projection onto principal axis")
            ax.set_ylabel("density")
            ax.grid(True, alpha=0.3)
            if n_blobs == 2:
                sub = (
                    f"2 blobs, separation {sep_sigma:.2f} sigma, secondary {100 * p_secondary:.2f}%"
                )
            elif n_blobs == 1:
                sub = "1 blob (no second blob resolved)"
            else:
                sub = "fit unavailable"
            ax.set_title(f"Read {read_index}: {sub}")

            ax = fig.add_subplot(gs[2 * row + 1, 0:4])
            self._plot_timeseries(ax, d, tag, read_index, n_avg, rep_period_us, max_trace_points)

            ax = fig.add_subplot(gs[2 * row + 1, 4:6])
            self._plot_rate_vs_bin(ax, d, tag, n_avg)

        period_txt = "unknown" if not np.isfinite(rep_period_us) else f"{rep_period_us:.1f} us"
        fig.suptitle(
            f"{self.titlename} — no qubit drive\n"
            f"readout {self.cfg['readout_length']} us @ "
            f"{self.cfg['pulse_freq']} MHz, gain {self.cfg['pulse_gain']}, "
            f"relax_delay {self.cfg['relax_delay']} us, "
            f"shot period {period_txt}, shot_average {n_avg}"
        )
        fig.tight_layout(rect=(0, 0, 1, 0.955))
        plt.savefig(self.iname)
        self._save_trace_figures(d)
        self._save_parity_figure(d)

        if plotDisp:
            plt.show(block=True)
            plt.pause(0.1)
        else:
            plt.close(fig)

    def _display_charge_sweep(self, d, plotDisp, figNum):
        v = np.asarray(d["sweep_voltages"], dtype=float)
        read_indices = [int(r) for r in np.atleast_1d(d["read_indices"])]

        while plt.fignum_exists(num=figNum):
            figNum += 1
        fig, axes = plt.subplots(3, 1, num=figNum, figsize=(8.5, 10.0), sharex=True)
        for read_index in read_indices:
            tag = str(read_index)
            axes[0].plot(v, d["sweep_separation_sigma" + tag], "o-", label=f"read {read_index}")
            axes[1].plot(
                v,
                100 * np.asarray(d["sweep_secondary_population" + tag]),
                "o-",
                label=f"read {read_index}",
            )
            axes[2].plot(
                v, d["sweep_gamma_mean_hz" + tag], "o-", label=f"read {read_index} threshold"
            )
            axes[2].plot(v, d["sweep_acf_gamma_hz" + tag], "s--", label=f"read {read_index} ACF")
        axes[0].axhline(
            self.cfg.get("blob_min_separation_sigma", 2.0),
            color="k",
            linestyle=":",
            linewidth=1.0,
            label="2-blob threshold",
        )
        axes[0].set_ylabel("blob separation (sigma)")
        axes[1].set_ylabel("secondary population (%)")
        axes[2].set_ylabel("switch rate (Hz)")
        axes[2].set_xlabel("charge bias (V)")
        for ax in axes:
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8)

        fig.suptitle(
            f"{self.titlename} — no qubit drive, charge sweep\n"
            f"{v.size} bias points {v[0]:.4f} to {v[-1]:.4f} V, "
            f"readout {self.cfg['readout_length']} us @ "
            f"{self.cfg['pulse_freq']} MHz, gain {self.cfg['pulse_gain']}"
        )
        fig.tight_layout(rect=(0, 0, 1, 0.94))
        plt.savefig(self.iname)
        self._save_trace_figures(d)
        self._save_parity_figure(d)

        if plotDisp:
            plt.show(block=True)
            plt.pause(0.1)
        else:
            plt.close(fig)

    def _save_trace_figures(self, d):
        """Save `<data>_trace.png` (one per read: `_trace_read<r>.png` with several reads).

        For a charge sweep the bias with the best separation x population balance is shown.
        Never raises and sets no attribute: a failure only prints, the run goes on.
        """
        try:
            reads = [str(int(r)) for r in np.atleast_1d(d["read_indices"])]
            if "sweep_voltages" in d:
                volts = np.asarray(d["sweep_voltages"], dtype=float)
                points = [(f"V{k}_", float(v)) for k, v in enumerate(volts)]
                print(f"[UndrivenSingleShot] trace figure: scoring {len(points)} biases")
            else:
                points = [("", None)]
            qubit = re.search(r"[\\/](Q\d+)[\\/]", str(self.iname))
            stamp = re.search(r"(\d{4})_(\d\d)_(\d\d)_(\d\d)_(\d\d)_(\d\d)", str(self.titlename))
            when = (
                f"{stamp[1]}-{stamp[2]}-{stamp[3]} {stamp[4]}:{stamp[5]}:{stamp[6]}"
                if stamp
                else str(self.titlename)
            )
            for tag in reads:
                best, best_k = _best_trace_point(d, [prefix for prefix, _ in points], tag)
                if best is None or not np.isfinite(best["separation_sigma"]):
                    print(f"[UndrivenSingleShot] trace figure skipped for read {tag}: no blob fit")
                    continue
                win = pick_trace_window(
                    best["t_us"],
                    best["z"],
                    best["keep"],
                    best["separation_sigma"],
                    window_ms=_TRACE_WINDOW_MS,
                    smooth_us=_TRACE_SMOOTH_US,
                )
                if win["start"] is None:
                    print(
                        f"[UndrivenSingleShot] trace figure skipped for read {tag}: "
                        f"no {_TRACE_WINDOW_MS:g} ms window of kept shots"
                    )
                    continue
                prefix, volt = points[best_k]
                n_total = _trace_inputs(d, prefix, tag)[0].size
                bits = [
                    f"{qubit[1]} undriven single shot" if qubit else "undriven single shot",
                    when,
                ]
                if volt is not None:
                    bits.append(f"charge bias {volt * 1e3:.4g} mV")
                cfg = getattr(self, "cfg", None) or {}
                if cfg.get("pulse_gain") is not None:  # tells readout_gain_sweep points apart
                    bits.append(f"readout gain {cfg['pulse_gain']}")
                bits.append(f"shot period {best['dt_us']:.1f} µs")
                w = best["weights"]
                gate = (
                    f"{best['f0_hz']:.2f} Hz readout dropout gated out: "
                    f"{100 * best['kept_fraction']:.0f}% of shots kept"
                    if best["modulated"]
                    else "no readout dropout detected, all shots used"
                )
                subtitle = (
                    f"separation {best['separation_sigma']:.2f}"
                    + r"$\,\sigma$"
                    + f"  ·  populations {w[0]:.2f} / {w[1]:.2f}  ·  {gate}"
                )
                where = f"bias {best_k}  ·  " if volt is not None else ""
                used = (
                    f"{n_total:,} shots"
                    if best["n_used"] == n_total
                    else f"first {best['n_used']:,} of {n_total:,} shots"
                )
                footer = (
                    f"{self.titlename}  ·  read {tag}  ·  {where}{used}  ·  "
                    f"window at {best['t_us'][win['start']] * 1e-6:.3f} s"
                )
                stem = (
                    str(self.iname)[: -len(".png")]
                    if str(self.iname).endswith(".png")
                    else str(self.iname)
                )
                path = stem + ("_trace.png" if len(reads) == 1 else f"_trace_read{tag}.png")
                plot_trace_figure(best, win, path, "  ·  ".join(bits), subtitle, footer)
                print(
                    f"[UndrivenSingleShot] trace figure: {path} ({where}separation "
                    f"{best['separation_sigma']:.2f} sigma, populations {w[0]:.2f}/{w[1]:.2f})"
                )
        except Exception as err:  # the trace is a by-product: never fail the run over it
            print(f"[UndrivenSingleShot] trace figure skipped: {err!r}")

    def _parity_path(self):
        stem = str(self.iname)
        return (stem[: -len(".png")] if stem.endswith(".png") else stem) + "_parity.png"

    def _save_parity_figure(self, d):
        """`<data>_parity.png` of a pi_reference run (nothing otherwise); never raises.

        Single bias: per read, the undriven and pi clouds with the four fitted blobs, the pair
        table and the four-state HMM numbers. Charge sweep: per read, the |g> / |e> splittings
        vs bias with the 2e-period fit, the pair phi and the HMM rates.
        """
        try:
            reads = [str(int(r)) for r in np.atleast_1d(d["read_indices"])]
            sweep = "sweep_voltages" in d
            if sweep:
                if not any(f"sweep_pr_sep_g_sigma{r}" in d for r in reads):
                    return
                fig = self._parity_sweep_figure(d, reads)
            else:
                if not any(f"pr_means{r}" in d for r in reads):
                    return
                fig = self._parity_point_figure(d, reads)
            fig.savefig(self._parity_path(), dpi=150)
            plt.close(fig)
            print(f"[UndrivenSingleShot] parity figure: {self._parity_path()}")
        except Exception as err:  # a by-product: never fail the run over it
            print(f"[UndrivenSingleShot] parity figure skipped: {err!r}")

    def _parity_point_figure(self, d, reads):
        colours = ("tab:blue", "tab:red", "tab:cyan", "tab:orange")
        names = ("g, p0", "g, p1", "e, p0", "e, p1")
        fig, axes = plt.subplots(len(reads), 3, figsize=(15, 4.8 * len(reads)), squeeze=False)
        for row, r in enumerate(reads):
            ax = axes[row, 0]
            rng = np.random.default_rng(0)
            for key_i, key_q, colour, label in (
                ("i_raw", "q_raw", "0.55", "undriven"),
                ("pi_i_raw", "pi_q_raw", "tab:purple", "after pi"),
            ):
                i, q = np.asarray(d[key_i + r]), np.asarray(d[key_q + r])
                sel = rng.choice(i.size, size=min(i.size, 20_000), replace=False)
                ax.plot(i[sel], q[sel], ".", ms=1.5, alpha=0.25, color=colour, label=label)
            means, cov = np.asarray(d["pr_means" + r]), np.asarray(d["pr_cov" + r])
            w, v = np.linalg.eigh(cov)
            t = np.linspace(0, 2 * np.pi, 100)
            ring = (v * (2 * np.sqrt(np.maximum(w, 0)))) @ np.vstack([np.cos(t), np.sin(t)])
            for k in range(4):
                ax.plot(means[k, 0] + ring[0], means[k, 1] + ring[1], color=colours[k], lw=1.5)
                ax.plot(*means[k], "x", color=colours[k], ms=9, mew=2, label=names[k])
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_xlabel("I")
            ax.set_ylabel("Q")
            ax.legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.14))
            ax.set_title(
                f"read {r}: splitting |g> {float(d['pr_sep_g_sigma' + r]):.2f}, "
                f"|e> {float(d['pr_sep_e_sigma' + r]):.2f} sigma (2-sigma rings)",
                fontsize=10,
            )

            ax = axes[row, 1]
            table = np.asarray(d["pr_pair_table" + r])
            ax.imshow(table, cmap="Purples")
            for (a, b), n in np.ndenumerate(table):
                ax.text(b, a, str(int(n)), ha="center", va="center", fontsize=12)
            ax.set_xticks([0, 1], ["p0 after pi", "p1 after pi"])
            ax.set_yticks([0, 1], ["p0 before", "p1 before"])
            ok = bool(np.asarray(d["pr_pair_ok" + r]))
            ax.set_title(
                f"reps whose pi pulse flipped the qubit\nphi = {float(d['pr_pair_phi' + r]):.3f}"
                f" (control {float(d['pr_pair_phi_control' + r]):.3f} +/- "
                f"{float(d['pr_pair_phi_control_std' + r]):.3f}, "
                f"{float(d['pr_pair_z' + r]):.1f} sigma)\n"
                + ("blob survives the pi pulse" if ok else "not shown"),
                fontsize=10,
            )

            ax = axes[row, 2]
            ax.axis("off")
            lines = [
                f"pi reference {float(d['pi_freq_mhz']):.4f} MHz, "
                f"{float(d['pi_shot_offset_us']):.2f} us after the undriven read",
                f"|g>-|e> separation {float(d['pr_sep_ge_sigma' + r]):.2f} sigma, "
                f"P(e) after pi {float(d['pr_p_e_after_pi' + r]):.2f}, "
                f"pi contrast {float(d['pr_pi_contrast' + r]):.2f}",
            ]
            if int(np.asarray(d["pr_hmm_n_pairs" + r])):
                eta = np.asarray(d["pr_hmm_eta" + r])
                lines += [
                    f"four-state HMM, {int(np.asarray(d['pr_hmm_n_pairs' + r]))} reps:",
                    f"  parity p0->p1 {float(d['pr_hmm_gamma01_hz' + r]):.1f} "
                    f"+/- {float(d['pr_hmm_gamma01_err_hz' + r]):.1f} Hz",
                    f"  parity p1->p0 {float(d['pr_hmm_gamma10_hz' + r]):.1f} "
                    f"+/- {float(d['pr_hmm_gamma10_err_hz' + r]):.1f} Hz",
                    f"  qubit g->e {float(d['pr_hmm_gamma_up_hz' + r]):.0f} Hz, "
                    f"e->g {float(d['pr_hmm_gamma_down_hz' + r]):.0f} Hz",
                    f"  T1 {float(d['pr_hmm_t1_us' + r]):.1f} us, "
                    f"P_e {float(d['pr_hmm_p_e_thermal' + r]):.3f}",
                    f"  pi flip p0 {eta[0]:.3f}, p1 {eta[1]:.3f}",
                    "  fit ok" if int(np.asarray(d["pr_hmm_ok" + r])) else "  fit NOT ok",
                ]
            else:
                lines.append("four-state HMM not run (see the printed warnings)")
            ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=9)
        fig.suptitle(f"{self.titlename}: parity proof (pi-pulsed reference)")
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        return fig

    def _parity_sweep_figure(self, d, reads):
        v = np.asarray(d["sweep_voltages"], dtype=float)
        fig, axes = plt.subplots(3, len(reads), figsize=(8.5 * len(reads), 10), squeeze=False)
        vv = np.linspace(v.min(), v.max(), 600)
        for col, r in enumerate(reads):
            ax = axes[0, col]
            curves = [chr(c) for c in np.atleast_1d(d.get("pr_period_curves" + r, []))]
            for q, colour in (("g", "tab:blue"), ("e", "tab:red")):
                y = np.asarray(d[f"sweep_pr_sep_{q}_sigma{r}"], dtype=float)
                ax.plot(v * 1e3, y, "o", color=colour, label=f"|{q}> splitting")
                if q in curves and int(np.asarray(d.get("pr_period_ok" + r, 0))):
                    j = curves.index(q)
                    model = parity_split_model(
                        vv,
                        float(d["pr_period_v" + r]),
                        float(d["pr_period_v0" + r]),
                        float(np.asarray(d["pr_period_amp" + r])[j]),
                        float(np.asarray(d["pr_period_floor" + r])[j]),
                    )
                    ax.plot(vv * 1e3, model, "-", color=colour, lw=1.2)
            for x in np.atleast_1d(d.get("pr_period_nodes_v" + r, [])):
                ax.axvline(float(x) * 1e3, color="k", ls=":", lw=1)
            title = f"read {r}: blob splitting vs bias"
            if int(np.asarray(d.get("pr_period_ok" + r, 0))):
                title += (
                    f"\n2e period {float(d['pr_period_v' + r]) * 1e3:.4g} +/- "
                    f"{float(d['pr_period_err_v' + r]) * 1e3:.2g} mV, delta BIC "
                    f"{float(d['pr_period_delta_bic' + r]):.1f}: "
                    + (
                        "periodic"
                        if int(np.asarray(d["pr_period_periodic" + r]))
                        else "NOT periodic"
                    )
                )
                hint = float(np.asarray(d.get("pr_period_hint_v" + r, np.nan)))
                if np.isfinite(hint):
                    title += f" (expected {hint * 1e3:.4g} mV)"
            ax.set_title(title, fontsize=10)
            ax.set_ylabel("splitting (sigma)")
            ax.legend(fontsize=8)

            ax = axes[1, col]
            ax.plot(v * 1e3, d["sweep_pr_pair_phi" + r], "o-", color="tab:purple")
            ax.axhline(0, color="k", lw=0.8)
            ax.set_ylabel("pair phi (blob kept across pi)")

            ax = axes[2, col]
            rate = np.asarray(d["sweep_pr_hmm_gamma_parity_mean_hz" + r], dtype=float)
            if np.any(np.isfinite(rate)):
                ax.plot(v * 1e3, rate, "o-", label="parity")
                ax.set_ylabel("four-state HMM parity rate (Hz)")
                ax2 = ax.twinx()
                ax2.plot(v * 1e3, d["sweep_pr_hmm_t1_us" + r], "s--", color="0.5", label="T1")
                ax2.set_ylabel("T1 (us)", color="0.4")
            else:
                ax.set_xlim(v.min() * 1e3, v.max() * 1e3)
                ax.text(
                    0.5,
                    0.5,
                    "four-state HMM not run at any bias",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                    color="0.4",
                )
                ax.set_yticks([])
            ax.set_xlabel("charge bias (mV)")
            for a in axes[:, col]:
                a.grid(True, alpha=0.3)
        fig.suptitle(f"{self.titlename}: parity proof across the charge sweep")
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        return fig

    def _plot_timeseries(self, ax, d, tag, read_index, n_avg, rep_period_us, max_points):
        t_avg_us = np.asarray(d.get("ts_time_us" + tag, np.zeros(0)))
        proj = np.asarray(d["projection" + tag])
        t_raw_us = np.asarray(d.get("shot_time_us" + tag, t_avg_us))
        raw_proj = np.asarray(d.get("projection_raw" + tag, proj))
        states = np.asarray(d.get("ts_states" + tag, np.zeros(proj.size, int)))
        threshold = float(np.asarray(d.get("ts_threshold" + tag, np.nan)))
        means = np.asarray(d["blob_means_proj" + tag])
        n_blobs = int(np.asarray(d["n_blobs" + tag]))

        if t_avg_us.size == 0 or proj.size == 0:
            ax.set_title(f"Read {read_index}: no time series")
            return

        span_us = float(t_avg_us[-1] - t_avg_us[0]) if t_avg_us.size > 1 else 0.0
        unit, scale = self._time_unit(span_us)

        # Decimate only the drawing, never the analysis.
        step_raw = max(1, raw_proj.size // max_points)
        step_avg = max(1, proj.size // max_points)

        if n_avg > 1:
            ax.plot(
                t_raw_us[::step_raw] * scale,
                raw_proj[::step_raw],
                "-",
                color="0.85",
                linewidth=0.5,
                zorder=0,
                label="raw shots",
            )
        ax.plot(
            t_avg_us[::step_avg] * scale,
            proj[::step_avg],
            "-",
            color="0.45",
            linewidth=0.7,
            zorder=1,
        )
        if n_blobs == 2 and np.isfinite(threshold):
            for lbl, colour in ((0, "tab:blue"), (1, "tab:red")):
                sel = states[::step_avg] == lbl
                ax.plot(
                    t_avg_us[::step_avg][sel] * scale,
                    proj[::step_avg][sel],
                    ".",
                    markersize=3.0,
                    alpha=0.7,
                    color=colour,
                    zorder=2,
                    label=f"blob {lbl}",
                )
                if np.isfinite(means[lbl]):
                    ax.axhline(
                        means[lbl], color=colour, linestyle=":", linewidth=1.0, alpha=0.7, zorder=1
                    )
            ax.axhline(
                threshold, color="k", linestyle="--", linewidth=1.2, zorder=3, label="threshold"
            )
        else:
            ax.plot(
                t_avg_us[::step_avg] * scale,
                proj[::step_avg],
                ".",
                markersize=3.0,
                alpha=0.6,
                color="tab:blue",
                zorder=2,
            )
        ax.legend(markerscale=3, fontsize=8, loc="upper right", ncol=2)
        ax.set_xlabel(f"time ({unit})")
        ax.set_ylabel("projection onto blob axis")
        ax.grid(True, alpha=0.3)
        # Frame on the analysed trace, threshold and blob means (raw trace may spill out).
        lo, hi = float(proj.min()), float(proj.max())
        for extra in (threshold, means[0], means[1]):
            if np.isfinite(extra):
                lo, hi = min(lo, float(extra)), max(hi, float(extra))
        pad = 0.10 * max(hi - lo, 1e-12)
        ax.set_ylim(lo - pad, hi + 2.2 * pad)  # headroom for the legend

        dt_us = rep_period_us * n_avg
        bits = [f"sample {dt_us:.0f} us"]
        n_trans = int(np.asarray(d.get("ts_n_transitions" + tag, 0)))
        if n_blobs == 2 and np.isfinite(threshold):
            tau = np.asarray(d.get("ts_tau_dwell_us" + tag, np.array([np.nan, np.nan])))
            bits.append(f"{n_trans} crossings")
            bits.append(f"dwell {tau[0] * 1e-3:.2f}/{tau[1] * 1e-3:.2f} ms")
        else:
            bits.append("no second blob: no state assigned")
        acf_ok = bool(np.asarray(d.get("ts_acf_fit_ok" + tag, 0)))
        if acf_ok:
            tau_c = float(np.asarray(d["ts_acf_tau_corr_us" + tag]))
            bits.append(f"ACF tau_dwell {2 * tau_c * 1e-3:.2f} ms")
        ax.set_title(
            f"Read {read_index}: time series between the blobs\n" + ", ".join(bits), fontsize=10
        )

    def _plot_rate_vs_bin(self, ax, d, tag, n_avg):
        sizes = np.asarray(d.get("ts_bin_sizes" + tag, np.zeros(0)))
        rates = np.asarray(d.get("ts_bin_rate_hz" + tag, np.zeros(0)))
        if sizes.size == 0 or not np.any(np.isfinite(rates)):
            ax.text(
                0.5,
                0.5,
                "no bin-size sweep\n(blobs not resolved)",
                ha="center",
                va="center",
                transform=ax.transAxes,
                fontsize=9,
                color="0.4",
            )
            ax.set_xticks([])
            ax.set_yticks([])
            return
        ax.plot(sizes, rates, "o-", color="tab:purple", markersize=5)
        if n_avg in set(int(s) for s in sizes):
            k = int(np.flatnonzero(sizes == n_avg)[0])
            ax.plot(
                [n_avg],
                [rates[k]],
                "o",
                markersize=11,
                markerfacecolor="none",
                markeredgecolor="k",
                markeredgewidth=1.6,
                label=f"shot_average={n_avg}",
            )
            ax.legend(fontsize=8)
        ax.set_xscale("log", base=2)
        # Log axis when a noise-dominated sweep spans decades, so the plateau stays visible.
        good = rates[np.isfinite(rates) & (rates > 0)]
        if good.size and good.max() / good.min() > 20:
            ax.set_yscale("log")
        ax.set_xlabel("shots averaged per point")
        ax.set_ylabel("switch rate (Hz)")
        ax.grid(True, alpha=0.3, which="both")
        ax.set_title("rate vs averaging\n(plateau = real, falling = noise)", fontsize=9)

    def save_data(self, data=None):
        """Write the slimmed on-disk layout (see _disk_layout); self.data is left untouched.

        Every key is converted before the file is opened (see _disk_array), so one bad key
        raises TypeError naming it and nothing is written; re-saving a key replaces it.
        """
        if data is None:
            data = self.data
        print(f"Saving {self.fname}")
        _write_disk_layout(self, data["data"])
