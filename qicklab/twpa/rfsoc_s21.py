"""RFSoC transmission for flux_sweep, pump_sweep and gain_compare: the QICK readout chain as the VNA.

Each of those scripts has a TRANSMISSION_SOURCE constant, "pnax" or "rfsoc" (``--pnax`` /
``--rfsoc`` on the command line override it), that picks where its |S21| traces come from. The
sweep, the figure of merit, the npz and the state log are the same either way. With "rfsoc",
`RfsocS21.measure` returns one complex point per signal frequency: one CavitySpecFFProg (the
transmission-sweep program of qicklab.experiments.transmission, a constant tone covering the ADC
window) per frequency, averaged over reps x rounds shots. The values are ADC units, not a
calibrated S21: |S21| in dB carries an arbitrary offset, which cancels in a gain (ON - OFF) and in
a spread across bias. docs/experiments/twpa.md#rfsoc-transmission
"""

import numpy as np

from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.config import check_gain
from qicklab.experiments.transmission import CavitySpecFFProg
from qicklab.hardware.board import base_config
from qicklab.hardware.rfsoc import DEFAULT_TIMEOUT_S, make_proxy

SOURCES = ("pnax", "rfsoc")

# Board endpoint: the Setup defaults of qicklab.core.device, which the live device files use.
RFSOC_HOST = "192.168.0.103"
RFSOC_PORT = 8888
RFSOC_NAME = "myqick"

# Readout window [us]: the Device default ReadoutWindow(15, 0.3); the tone is ADC offset + window
# long (docs/concepts/readout_window.md). Shot spacing: build_context's cav_relax_delay.
READOUT_LENGTH_US = 15.0
ADC_OFFSET_US = 0.3
RELAX_DELAY_US = 30.0
SYNC_DELAY_US = 10.0  # CavitySpecFFProg's measure() syncdelay, counted in the time estimate


def transmission_source(default, argv):
    """Return "pnax" or "rfsoc": ``--pnax`` / ``--rfsoc`` in argv override `default`; both raise."""
    pnax, rfsoc = "--pnax" in argv, "--rfsoc" in argv
    if pnax and rfsoc:
        raise ValueError("Pass either --pnax or --rfsoc, not both.")
    source = "pnax" if pnax else "rfsoc" if rfsoc else default
    if source not in SOURCES:
        raise ValueError(f"TRANSMISSION_SOURCE must be one of {SOURCES}, got {source!r}.")
    return source


def signal_freqs_hz(meas_mode, f_start_hz, f_stop_hz, n_points, cw_freq_hz=None):
    """RFSoC signal grid [Hz]: "CW" -> [cw_freq_hz]; "BAND" -> n_points from start to stop.

    Validates the RFSOC_* constants it is given; raises ValueError naming them."""
    if meas_mode not in ("BAND", "CW"):
        raise ValueError("RFSOC_MEAS_MODE must be 'BAND' or 'CW'.")
    if meas_mode == "CW":
        if cw_freq_hz is None or cw_freq_hz <= 0:
            raise ValueError("RFSOC_CW_FREQ_HZ must be > 0.")
        return np.array([float(cw_freq_hz)])
    if f_start_hz <= 0 or f_stop_hz <= f_start_hz:
        raise ValueError("Require 0 < RFSOC_F_START_HZ < RFSOC_F_STOP_HZ.")
    if int(n_points) < 2:
        raise ValueError("RFSOC_N_FREQ_POINTS must be >= 2 in BAND mode.")
    return np.linspace(float(f_start_hz), float(f_stop_hz), int(n_points))


class RfsocS21:
    """Complex transmission at fixed signal frequencies from the RFSoC readout chain.

    freqs_hz: signal frequencies [Hz] (absolute; the board's cavity_LO is subtracted); gain:
    resonator-tone DAC gain, 0..32767; reps x rounds shots averaged per frequency. Construction
    validates and touches no hardware; `connect()` opens the Pyro4 proxy.
    """

    def __init__(
        self,
        freqs_hz,
        gain,
        reps,
        rounds=1,
        *,
        host=RFSOC_HOST,
        port=RFSOC_PORT,
        name=RFSOC_NAME,
        readout_length_us=READOUT_LENGTH_US,
        adc_offset_us=ADC_OFFSET_US,
        relax_delay_us=RELAX_DELAY_US,
    ):
        check_gain("RFSOC_GAIN", gain)
        if int(reps) < 1 or int(rounds) < 1:
            raise ValueError("RFSOC_REPS and RFSOC_ROUNDS must be >= 1.")
        if readout_length_us <= 0 or adc_offset_us < 0 or relax_delay_us < 0:
            raise ValueError("Readout length must be > 0 us; ADC offset and relax delay >= 0 us.")
        self.freqs_hz = np.atleast_1d(np.asarray(freqs_hz, dtype=float))
        if self.freqs_hz.size == 0 or not np.all(self.freqs_hz > 0):
            raise ValueError("RFSoC signal frequencies must be > 0 Hz.")
        self.gain, self.reps, self.rounds = int(gain), int(reps), int(rounds)
        self.host, self.port, self.name = host, int(port), name
        self.readout_length_us = float(readout_length_us)
        self.adc_offset_us = float(adc_offset_us)
        self.relax_delay_us = float(relax_delay_us)
        self.soc = self.soccfg = None

    def connect(self, timeout=DEFAULT_TIMEOUT_S):
        """Open the QICK Pyro4 proxy (qicklab.hardware.rfsoc.make_proxy); returns self."""
        self.soc, self.soccfg = make_proxy(
            host=self.host, port=self.port, name=self.name, timeout=timeout
        )
        return self

    def config(self, freq_hz):
        """CavitySpecFFProg cfg for one signal frequency: BASE_CONFIG + this tone and window."""
        cfg = base_config()
        cfg.update(
            reps=self.reps,
            rounds=self.rounds,
            readout_length=self.readout_length_us,
            adc_trig_offset=self.adc_offset_us,
            length=self.adc_offset_us + self.readout_length_us,  # tone covers the ADC window
            pulse_gain=self.gain,
            pulse_freq=(float(freq_hz) - cfg["cavity_LO"]) / 1e6,  # [MHz] + cavity_LO = signal
            cav_relax_delay=self.relax_delay_us,
        )
        return cfg

    def measure(self):
        """One complex trace across freqs_hz: averaged I + jQ of the first readout channel."""
        if self.soc is None:
            raise RuntimeError("RfsocS21.measure() before connect().")
        trace = np.empty(self.freqs_hz.size, dtype=complex)
        for k, f_hz in enumerate(self.freqs_hz):
            cfg = self.config(f_hz)
            # A fresh program per try (docs/concepts/averaging.md#the-stale-shot-counter-race).
            avg_i, avg_q = acquire_with_retry(
                lambda cfg=cfg: CavitySpecFFProg(self.soccfg, dict(cfg)),
                self.soc,
                label=f"twpa RfsocS21 f={f_hz / 1e6:.4f} MHz",
                load_pulses=True,
                readouts_per_experiment=1,
            )
            trace[k] = float(avg_i[0][0]) + 1j * float(avg_q[0][0])
        return trace

    def output_off(self):
        """Stop every generator (soc.reset_gens()); best effort, never raises.

        The program's tone ends with each shot, so this is the counterpart of the PNA-X
        ``SOUR:POW1:MODE OFF`` on exit, not a requirement."""
        if self.soc is None:
            return
        try:
            self.soc.reset_gens()
        except Exception as e:
            print(f"[twpa rfsoc] WARNING: reset_gens() failed: {e}")

    def trace_time_s(self):
        """Shot time of one trace [s]: points x reps x rounds x (tone + sync + relax).

        Excludes program compile / load and Pyro4 transfer, which add a fixed time per point."""
        shot_us = self.adc_offset_us + self.readout_length_us + SYNC_DELAY_US + self.relax_delay_us
        return self.freqs_hz.size * self.reps * self.rounds * shot_us * 1e-6

    def summary(self):
        """One line of the acquisition settings for the scripts' plan printout."""
        return (
            f"gain = {self.gain} DAC   reps x rounds = {self.reps} x {self.rounds}   "
            f"window {self.readout_length_us:g} us (+{self.adc_offset_us:g} us ADC offset)   "
            f"relax {self.relax_delay_us:g} us"
        )

    def settings(self):
        """Endpoint and acquisition settings: the state log's ``rfsoc`` entry."""
        board = base_config()
        return {
            "host": self.host,
            "port": self.port,
            "name": self.name,
            "f_start_hz": float(self.freqs_hz[0]),
            "f_stop_hz": float(self.freqs_hz[-1]),
            "n_points": int(self.freqs_hz.size),
            "gain": self.gain,
            "reps": self.reps,
            "rounds": self.rounds,
            "readout_length_us": self.readout_length_us,
            "adc_offset_us": self.adc_offset_us,
            "relax_delay_us": self.relax_delay_us,
            "res_ch": int(board["res_ch"]),
            "ro_ch": int(board["ro_chs"][0]),
            "nqz": int(board["nqz"]),
        }

    def npz_fields(self):
        """settings() with keys prefixed ``rfsoc_``: npz-safe scalars (no None)."""
        return {f"rfsoc_{k}": v for k, v in self.settings().items()}
