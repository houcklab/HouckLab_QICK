"""TWPA gain: |S21| across the signal band, pump OFF vs ON, interleaved over N_REPEATS.

|S21| comes from the PNA-X or the RFSoC readout chain (TRANSMISSION_SOURCE; --pnax / --rfsoc).
gain(f) = |S21|_on - |S21|_off (dB). The run ends with the pump off; with LEAVE_PUMP_ON a run
that completes leaves it ON at the ON point (``--off`` overrides). Reads the TWPA bias
read-only into the npz and appends the end state to the TWPA state log. See docs/experiments/twpa.md.
"""

import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pyvisa

from qicklab.core.io import write_provenance
from qicklab.hardware.synthhd import SynthHD, set_pump_channels
from qicklab.twpa.common import (
    TWPA_STATE_DIR,
    append_state,
    bias_npz_fields,
    pump_state,
    query_bias,
    timestamped_paths,
)
from qicklab.twpa.rfsoc_s21 import RfsocS21, signal_freqs_hz, transmission_source

PUMP_SYNTH_PORT = "COM5"  # SynthHD USB/serial COM port
PUMP_CHANNELS = [0]  # SynthHD channels to drive identically

# Pump ON operating point (the optimum from qicklab.twpa.pump_sweep for this band).
PUMP_ON_FREQ_GHz = 10.6883
PUMP_ON_POWER_dBm = -5  # per channel, identical
PUMP_POWER_MAX_dBm = 5.0  # hard ceiling — script refuses ON power above this
# True: after a run that completes, leave the pump ON at the ON point and the SynthHD port open
# (as set_pump does; closing switches RF off), unless '--off' is passed. Ctrl-C or an error always
# switches the pump off. False: always off at the end; run set_pump --on before qubit data.
LEAVE_PUMP_ON = False

F_SIGNAL_START_GHz = 2.0
F_SIGNAL_STOP_GHz = 10.0
N_SIGNAL_POINTS = 1001  # PNA-X linear-sweep points across the band

N_REPEATS = 10  # OFF/ON trace pairs to average (drift suppression)
SETTLE_AFTER_PUMP_S = 0.30  # PLL lock + thermal settle after toggling pump state

PNAX_ADDRESS = "GPIB0::16::INSTR"
PNAX_IF_BW_HZ = 1000.0
PNAX_POWER_dBm = -25.0  # keep low — signal must not saturate the TWPA
PNAX_TIMEOUT_MS = 60000

# Where |S21| comes from: "pnax" (the signal band and PNA-X settings above) or "rfsoc" (the QICK
# readout chain over its own band, the settings below; qicklab.twpa.rfsoc_s21). Same OFF/ON
# interleaving, gain and files either way. --pnax / --rfsoc on the command line override it.
TRANSMISSION_SOURCE = "pnax"
RFSOC_F_START_HZ = 6.5e9  # readout band (CSTQ03 resonators 6.84-7.65 GHz)
RFSOC_F_STOP_HZ = 8.0e9
RFSOC_N_FREQ_POINTS = 61  # one QICK program per point
RFSOC_GAIN = 1000  # readout-tone DAC gain (0..32767); keep low, like PNAX_POWER_dBm
RFSOC_REPS = 1000  # shots averaged per point and round
RFSOC_ROUNDS = 1  # software averaging rounds

SAVE_DIR = TWPA_STATE_DIR  # this cooldown's TWPA folder (set in qicklab.twpa.common)
RUN_TAG = "gain_on_vs_off"


def configure_pnax(pnax, f_start_hz, f_stop_hz, n_points, if_bw_hz, power_dbm, timeout_ms):
    pnax.timeout = timeout_ms
    pnax.write("*CLS")
    pnax.write("SYST:FPR")  # full preset
    pnax.write("CALC:PAR:DEL:ALL")
    pnax.write("CALC:PAR:DEF:EXT 'CH1_S21', 'S21'")
    pnax.write("CALC:PAR:SEL 'CH1_S21'")
    pnax.write("DISP:WIND1:STAT ON")
    pnax.write("DISP:WIND1:TRAC1:FEED 'CH1_S21'")
    pnax.write("CALC:FORM MLOG")
    pnax.write("SENS:SWE:TYPE LIN")
    pnax.write(f"SENS:FREQ:STAR {f_start_hz:.6e}")
    pnax.write(f"SENS:FREQ:STOP {f_stop_hz:.6e}")
    pnax.write(f"SENS:SWE:POIN {int(n_points)}")
    pnax.write(f"SENS:BWID {if_bw_hz:.6e}")
    pnax.write(f"SOUR:POW1 {power_dbm:.2f}")
    pnax.write("SOUR:POW1:MODE ON")
    pnax.write("SENS:AVER OFF")
    pnax.write("TRIG:SOUR IMM")
    pnax.write("SENS:SWE:MODE HOLD")
    pnax.query("*OPC?")


def read_freq_axis(pnax, f_start_hz, f_stop_hz, n_points):
    """Read the stimulus frequency axis from the PNA-X, falling back to a
    computed linspace if the instrument does not return a usable payload."""
    try:
        raw = pnax.query("SENS:X?")
        x = np.fromstring(raw, sep=",")
        if x.size == n_points:
            return x
    except Exception:
        pass
    return np.linspace(f_start_hz, f_stop_hz, n_points)


def measure_s21_trace(pnax, n_points):
    """Trigger one full linear sweep and return the complex S21 trace."""
    pnax.write("SENS:SWE:MODE SING")
    pnax.query("*OPC?")
    raw = pnax.query("CALC:DATA? SDATA")
    vals = np.fromstring(raw, sep=",")
    if vals.size != 2 * n_points:
        raise RuntimeError(
            f"Unexpected SDATA payload from PNA-X: {vals.size} values "
            f"(expected {2 * n_points} for {n_points} points)"
        )
    return vals[0::2] + 1j * vals[1::2]


def disable_pump_channels(channels):
    """Write rf_enable = False to every channel; True only if every write succeeded."""
    ok = True
    for ch in channels:
        try:
            ch.rf_enable = False
        except Exception as e:
            ok = False
            print(f"[twpa_gain_compare] WARNING: failed to disable a channel: {e}")
    return ok


def main():
    source = transmission_source(TRANSMISSION_SOURCE, sys.argv[1:])
    if PUMP_ON_POWER_dBm > PUMP_POWER_MAX_dBm:
        raise ValueError(
            f"PUMP_ON_POWER_dBm = {PUMP_ON_POWER_dBm:+.2f} dBm exceeds "
            f"PUMP_POWER_MAX_dBm = {PUMP_POWER_MAX_dBm:+.2f} dBm."
        )
    if PUMP_ON_FREQ_GHz <= 0:
        raise ValueError("PUMP_ON_FREQ_GHz must be > 0.")
    if source == "rfsoc":
        f_start_hz, f_stop_hz = RFSOC_F_START_HZ, RFSOC_F_STOP_HZ
        n_points = RFSOC_N_FREQ_POINTS
        rfsoc = RfsocS21(  # validates the RFSOC_* settings; no hardware yet
            signal_freqs_hz("BAND", f_start_hz, f_stop_hz, n_points),
            RFSOC_GAIN,
            RFSOC_REPS,
            RFSOC_ROUNDS,
        )
    else:
        if F_SIGNAL_START_GHz <= 0 or F_SIGNAL_STOP_GHz <= F_SIGNAL_START_GHz:
            raise ValueError("Require 0 < F_SIGNAL_START_GHz < F_SIGNAL_STOP_GHz.")
        f_start_hz = F_SIGNAL_START_GHz * 1e9
        f_stop_hz = F_SIGNAL_STOP_GHz * 1e9
        n_points = N_SIGNAL_POINTS
        rfsoc = None
    if N_REPEATS < 1:
        raise ValueError("N_REPEATS must be ≥ 1.")
    leave_on = LEAVE_PUMP_ON and "--off" not in sys.argv[1:]
    label = "RFSoC" if rfsoc is not None else "PNA-X"

    pump_on_hz = PUMP_ON_FREQ_GHz * 1e9

    s21_off = np.full((N_REPEATS, n_points), np.nan + 1j * np.nan, dtype=complex)
    s21_on = np.full((N_REPEATS, n_points), np.nan + 1j * np.nan, dtype=complex)

    print("=" * 72)
    print(f"TWPA GAIN: PUMP ON vs OFF  (|S21| across signal band, {label})")
    print(f"  SynthHD port    : {PUMP_SYNTH_PORT}    channels = {list(PUMP_CHANNELS)}")
    if rfsoc is not None:
        print(f"  RFSoC           : {rfsoc.name} @ {rfsoc.host}:{rfsoc.port}")
    else:
        print(f"  PNA-X           : {PNAX_ADDRESS}")
    print(
        f"  pump ON point   : {PUMP_ON_FREQ_GHz:.4f} GHz   {PUMP_ON_POWER_dBm:+.2f} dBm "
        f"(per channel, identical)"
    )
    print(f"  power ceiling   : {PUMP_POWER_MAX_dBm:+.2f} dBm")
    print(
        f"  signal band     : {n_points} pts  {f_start_hz / 1e9:.4f} → "
        f"{f_stop_hz / 1e9:.4f} GHz "
        f"(Δ = {(f_stop_hz - f_start_hz) / 1e6 / (n_points - 1):.3f} MHz)"
    )
    if rfsoc is not None:
        print(f"  RFSoC           : {rfsoc.summary()}")
        print(f"  RFSoC time      : ~{rfsoc.trace_time_s():.1f} s of shots per trace")
    else:
        print(f"  PNA-X           : IF BW = {PNAX_IF_BW_HZ:g} Hz   P = {PNAX_POWER_dBm:+.1f} dBm")
    print(f"  repeats         : {N_REPEATS}  (OFF/ON interleaved per repeat)")
    print(
        "  on exit         : "
        + (
            "pump left ON at the ON point if the run completes (OFF on Ctrl-C / error)"
            if leave_on
            else "pump RF OFF"
        )
    )
    print(f"  save dir        : {SAVE_DIR}")
    print()
    print("CONFIRM:")
    print("  [ ] DC bias is already at its operating point (twpa_set_bias.py).")
    print("  [ ] The SynthHD is wired to the pump line(s), nothing else is driving them.")
    if rfsoc is not None:
        print(f"  [ ] RFSoC readout tone safe at gain {RFSOC_GAIN} into the line.")
        print("  [ ] No qubit session is using the RFSoC.")
    else:
        print(f"  [ ] PNA-X RF output safe at {PNAX_POWER_dBm:+.1f} dBm into the line.")
    print("=" * 72)
    ans = input("Type 'yes' to proceed: ").strip().lower()
    if ans not in ("y", "yes"):
        print("[twpa_gain_compare] Aborted by user.")
        sys.exit(0)

    npz_path, png_path = timestamped_paths(SAVE_DIR, RUN_TAG)
    t_start = time.time()  # provenance start_time

    if rfsoc is not None:
        rfsoc.connect()  # before anything else opens: a failed connect leaves nothing open
        source_npz = rfsoc.npz_fields()
        source_log = {"meas_mode": "BAND", **rfsoc.settings()}
    else:
        source_npz = {"pnax_if_bw_hz": PNAX_IF_BW_HZ, "pnax_power_dbm": PNAX_POWER_dBm}
        source_log = {
            "address": PNAX_ADDRESS,
            "f_start_hz": f_start_hz,
            "f_stop_hz": f_stop_hz,
            "n_points": n_points,
            "if_bw_hz": PNAX_IF_BW_HZ,
            "power_dbm": PNAX_POWER_dBm,
        }
    rm = pyvisa.ResourceManager()
    # Read-only TWPA bias readback for the npz and the state log (never writes to the YOKO).
    bias = query_bias(rm, tag="twpa_gain_compare")
    pnax = rm.open_resource(PNAX_ADDRESS) if rfsoc is None else None

    def measure():
        """One complex trace across the signal band from the selected source."""
        if rfsoc is not None:
            return rfsoc.measure()
        return measure_s21_trace(pnax, n_points)

    synth = None  # connected inside the try, so a failed connect is logged too
    pump_channels = []

    freqs_Hz = None
    n_done = 0
    outcome = "error"  # -> "completed" after the last repeat, "interrupted" on Ctrl-C
    t0 = time.time()
    try:
        # Connecting disables RF on both channels and locks to the external 10 MHz reference.
        synth = SynthHD(PUMP_SYNTH_PORT)
        pump_channels = [synth[i] for i in PUMP_CHANNELS]

        # Park the pump at the ON point but RF disabled to start.
        set_pump_channels(pump_channels, pump_on_hz, PUMP_ON_POWER_dBm, rf_enable=False)

        if rfsoc is not None:  # one program per point inside measure(); the axis is the grid
            freqs_Hz = rfsoc.freqs_hz
        else:
            configure_pnax(
                pnax,
                f_start_hz,
                f_stop_hz,
                n_points,
                PNAX_IF_BW_HZ,
                PNAX_POWER_dBm,
                PNAX_TIMEOUT_MS,
            )
            freqs_Hz = read_freq_axis(pnax, f_start_hz, f_stop_hz, n_points)

        for r in range(N_REPEATS):
            # OFF: disable pump RF (freq/power left parked at the ON point).
            if not disable_pump_channels(pump_channels):
                raise RuntimeError(
                    "pump RF could not be switched off: the OFF trace would be taken with the "
                    "pump on and understate the gain"
                )
            time.sleep(SETTLE_AFTER_PUMP_S)
            s21_off[r] = measure()

            # ON: program the operating point and enable RF.
            set_pump_channels(pump_channels, pump_on_hz, PUMP_ON_POWER_dBm, rf_enable=True)
            time.sleep(SETTLE_AFTER_PUMP_S)
            s21_on[r] = measure()

            off_dB = 20 * np.log10(np.abs(s21_off[r]))
            on_dB = 20 * np.log10(np.abs(s21_on[r]))
            gain_dB = on_dB - off_dB
            elapsed = time.time() - t0
            print(
                f"  repeat [{r + 1:>2d}/{N_REPEATS}]  "
                f"mean gain = {np.nanmean(gain_dB):+6.2f} dB   "
                f"band-max = {np.nanmax(gain_dB):+6.2f} dB   "
                f"t={elapsed:6.1f}s"
            )

            # Incremental save so a crash mid-run keeps the partial dataset.
            np.savez(
                npz_path,
                freqs_Hz=freqs_Hz,
                s21_off=s21_off,
                s21_on=s21_on,
                completed_repeats=r + 1,
                **bias_npz_fields(bias),
                pump_on_freq_hz=pump_on_hz,
                pump_on_power_dbm=PUMP_ON_POWER_dBm,
                pump_power_max_dbm=PUMP_POWER_MAX_dBm,
                pump_synth_port=PUMP_SYNTH_PORT,
                pump_channels=np.array(PUMP_CHANNELS),
                transmission_source=source,
                **source_npz,
                scheme="identical_channels",
            )
            write_provenance(npz_path[: -len(".npz")], t_start=t_start)
            n_done = r + 1
        outcome = "completed"

    except KeyboardInterrupt:
        outcome = "interrupted"
        print("\n[twpa_gain_compare] Ctrl-C — disabling pump RF before exit.")
    finally:
        # Leave the pump ON only after a completed run; every other exit keeps the safety disable.
        pump_left_on = False
        rf_off_confirmed = False  # every rf_enable=False write, or close(), succeeded
        if leave_on and outcome == "completed":
            try:
                set_pump_channels(pump_channels, pump_on_hz, PUMP_ON_POWER_dBm, rf_enable=True)
                pump_left_on = True
            except Exception as e:
                print(
                    f"[twpa_gain_compare] WARNING: failed to re-enable the ON point ({e}); "
                    "switching the pump off."
                )
        if not pump_left_on:
            try:
                rf_off_confirmed = disable_pump_channels(pump_channels)
            except Exception as e:
                print(f"[twpa_gain_compare] WARNING: failed to disable pumps cleanly: {e}")
            try:
                if synth is not None:
                    synth.close()  # also disables RF on both channels
                    rf_off_confirmed = True
            except Exception:
                pass
        # else no synth.close(): it disables RF on both channels, and the pump must stay ON.
        # Logged pump RF: True = left ON; False = confirmed off; None = unknown (the connect
        # failed, or both the disable and close() failed after the pump may have been ON).
        if pump_left_on:
            rf_logged = True
        elif synth is not None and rf_off_confirmed:
            rf_logged = False
        else:
            rf_logged = None
        try:
            if rfsoc is not None:
                rfsoc.output_off()
            else:
                pnax.write("SOUR:POW1:MODE OFF")
        except Exception:
            pass
        append_state(
            "twpa_gain_compare",
            action="gain_compare",
            outcome=outcome,
            data_file=npz_path,
            completed_repeats=n_done,
            bias=bias,
            pump=pump_state(PUMP_CHANNELS, pump_on_hz, PUMP_ON_POWER_dBm, rf_logged),
            pnax=source_log if rfsoc is None else None,
            rfsoc=source_log if rfsoc is not None else None,
        )
        if pnax is not None:
            pnax.close()
        if pump_left_on:
            print(
                f"[twpa_gain_compare] Pump left ON at {PUMP_ON_FREQ_GHz:.4f} GHz, "
                f"{PUMP_ON_POWER_dBm:+.2f} dBm on channels {list(PUMP_CHANNELS)}."
            )
        elif synth is None:
            print("[twpa_gain_compare] SynthHD connect failed; pump RF state unknown.")
        elif rf_logged is None:
            print(
                "[twpa_gain_compare] WARNING: could not disable the pump RF or close the SynthHD; "
                "pump RF state unknown (it may still be ON). Run set_pump to switch it off."
            )
        else:
            print("[twpa_gain_compare] Pump RF disabled.")

    if freqs_Hz is None:
        freqs_Hz = np.linspace(f_start_hz, f_stop_hz, n_points)
    freqs_GHz = freqs_Hz / 1e9

    # Average in dB across completed repeats (NaN-safe).
    off_dB_all = 20 * np.log10(np.abs(s21_off))
    on_dB_all = 20 * np.log10(np.abs(s21_on))
    off_dB = np.nanmean(off_dB_all, axis=0)
    on_dB = np.nanmean(on_dB_all, axis=0)
    gain_dB = on_dB - off_dB

    fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(8, 7))

    ax1.plot(freqs_GHz, off_dB, "-", lw=1.2, color="C0", label="pump OFF")
    ax1.plot(freqs_GHz, on_dB, "-", lw=1.2, color="C3", label="pump ON")
    ax1.set_ylabel("|S21|  (dB)")
    ax1.grid(True, alpha=0.3)
    ax1.set_title(
        f"TWPA gain ({label}): pump ON vs OFF   "
        f"(pump {PUMP_ON_FREQ_GHz:.4f} GHz, {PUMP_ON_POWER_dBm:+.1f} dBm, "
        f"{N_REPEATS} reps)"
    )
    ax1.legend(loc="best", fontsize=9)

    ax2.plot(freqs_GHz, gain_dB, "-", lw=1.2, color="C2")
    ax2.axhline(0.0, ls="--", alpha=0.4, color="k")
    ax2.set_ylabel("gain = ON − OFF  (dB)")
    ax2.set_xlabel("Signal frequency  (GHz)")
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(png_path, dpi=140)
    print(f"[twpa_gain_compare] Saved: {npz_path}")
    print(f"[twpa_gain_compare] Saved: {png_path}")

    finite = np.isfinite(gain_dB)
    if finite.sum() >= 3:
        k_max = np.nanargmax(gain_dB)
        print("[twpa_gain_compare] Gain (pump ON − OFF):")
        print(f"  band-mean gain : {np.nanmean(gain_dB[finite]):+.2f} dB")
        print(f"  peak gain      : {gain_dB[k_max]:+.2f} dB  @ {freqs_GHz[k_max]:.4f} GHz")
        print(
            f"  ripple (max−min): {np.nanmax(gain_dB[finite]) - np.nanmin(gain_dB[finite]):.2f} dB"
        )
        if np.nanmean(gain_dB[finite]) < 1.0:
            print(
                "  ⚠ Band-mean gain < 1 dB → pump may be off-optimum, "
                "under-powered, or not reaching the TWPA."
            )
        else:
            print("  ✓ Net positive gain with the pump ON.")


if __name__ == "__main__":
    main()
