"""Bench session: RFSoC outputs in a cable loop, no refrigerator, no qubit, no charge source.

    python -m runners.bench --data D:/bench --dry-run      fake board, plays nothing
    python -m runners.bench --data D:/bench                the RFSoC, PLAN below
    python -m runners.bench --data D:/bench --step line --reference <h5 of the short cable>
    python -m runners.bench --data D:/bench --step hold_tone --mhz 1500       another carrier

Run sheet with the wiring of each step: docs/dev/READINESS.md. Without --dry-run this connects to
the board and plays tones on the outputs named in STEP: check first that they go into the loop
and not into the refrigerator.
"""

import argparse
import time

from qicklab.core.device import Device, Qubit, Readout, Setup
from qicklab.core.session import Session, run
from qicklab.runs import recipes as R

# 1. The loop
OUT_CH = 1  # generator under test: 1 is the qubit drive, 2, 4, 5, 6 are the flux lines
CARRIERS = (2000,)  # MHz; the band-pass filter in the loop has to pass every one of them
BASEBAND_CH = 2  # flux line of the *_baseband steps
BASEBAND_MHZ = 50  # its tone, inside the band of the balun (10 MHz to 1 GHz); no band-pass filter
# references of the drift run: two other generators, combined into the loop. At 2000 MHz they need
# baluns that pass it: flux lines may have the ones for 10 MHz to 1 GHz
REF_CHS = (5, 6)
# TO SET: delay of the whole loop, from a network analyzer: cable (0.005 per meter), band-pass filter
# (0.002 to 0.003), splitter, attenuators and board. Wrong by more than 10 % hides lines.
CABLE_DELAY_US = 0.005

RF = {"out_ch": OUT_CH, "out_freqs": CARRIERS}
BASEBAND = {"out_ch": BASEBAND_CH, "out_nqz": 1, "out_freqs": (BASEBAND_MHZ,)}
HOUR = {"ref_chs": REF_CHS, "interval_s": 20, "duration_s": 3600}
DAY = {"ref_chs": REF_CHS, "interval_s": 60, "duration_s": 86400}

# 2. The steps. One-qubit gates (gates-1q) ask for line, noise and drift at the qubit frequency; the
# choice of the coupler (gates-2q section 7) for the *_baseband steps. The printout says which.
STEP = {
    # a short cable first; then with the drive chain in place and --reference; seconds each
    "line": R.line_response(out_ch=OUT_CH, out_freq=CARRIERS[0]),
    # two readouts behind a splitter; a few minutes
    "noise": R.output_noise(**RF, cable_delay_us=CABLE_DELAY_US),
    # the same with 100 m of cable (about 0.5 us): only for the offsets it settles, 0.3 to 1.7 MHz
    "noise_long_cable": R.output_noise(**RF, cable_delay_us=0.5, out_gains=()),
    # noise that multiplies the height of a flux pulse, above and below 60 Hz, then noise added to
    # a held level
    "noise_baseband": R.output_noise(**BASEBAND, far_detuning=100, cable_delay_us=CABLE_DELAY_US),
    "noise_baseband_slow": R.output_noise(
        **BASEBAND, far_detuning=100, read_period_us=100, cable_delay_us=CABLE_DELAY_US
    ),
    "level_baseband": R.output_noise(**BASEBAND | {"out_freqs": (0,)}, level_ro_freq=330),
    # one hour first, to see the scatter; then a day
    "drift_hour": R.output_drift(**RF, **HOUR),
    "drift_day": R.output_drift(**RF, **DAY),
    "drift_hour_baseband": R.output_drift(**BASEBAND, **HOUR),
    "drift_day_baseband": R.output_drift(**BASEBAND, **DAY),
    # until Enter, for an instrument: phase-noise analyzer or power meter, then a DC voltmeter
    "hold_tone": R.output_hold(out_chs=(OUT_CH,), out_freqs=CARRIERS[:1]),
    "hold_level_baseband": R.output_hold(out_chs=(BASEBAND_CH,), out_freqs=(0,), out_nqz=1),
}
PLAN = [STEP["noise"]]


def bench_session(data_root):
    """A Session on a device without a sample: the qubit entry only fills the config."""
    empty = Qubit(freq=2000.0, gain=0, sigma=0.05, readout=Readout(freq=2000.0, gain=0))
    device = Device(
        name="bench",
        cooldown=time.strftime("%Y-%m-%d"),
        data_root=str(data_root).replace("\\", "/"),
        qubits={1: empty},
        setup=Setup(yoko_addr=None),
    )
    return Session(device, qubit_readout=1, qubit_pulse=1)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", required=True, help="folder for the data")
    parser.add_argument("--step", choices=STEP, help="this step instead of PLAN")
    parser.add_argument("--reference", help="--step line: h5 file of the run with the short cable")
    parser.add_argument("--mhz", type=float, help="--step hold_tone: another frequency")
    parser.add_argument("--dry-run", action="store_true", help="fake board, nothing is kept")
    args = parser.parse_args(argv)
    plan = [STEP[args.step]] if args.step else PLAN
    if args.reference:
        if args.step != "line":
            parser.error("--reference goes with --step line")
        plan = [R.line_response(out_ch=OUT_CH, out_freq=CARRIERS[0], reference=args.reference)]
    if args.mhz is not None:
        if args.step != "hold_tone":
            parser.error("--mhz goes with --step hold_tone")
        plan = [R.output_hold(out_chs=(OUT_CH,), out_freqs=(args.mhz,))]
    return run(bench_session(args.data), plan, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
