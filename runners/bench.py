"""Bench session: RFSoC outputs in a cable loop, no refrigerator, no qubit, no charge source.

    python -m runners.bench --data D:/bench --dry-run      fake board, plays nothing
    python -m runners.bench --data D:/bench                the RFSoC, PLAN below
    python -m runners.bench --data D:/bench --step line --reference <h5 of the short cable>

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
REF_CHS = (5, 6)  # references of the drift run: two other generators, combined into the loop
CABLE_DELAY_US = 0.0035  # analog delay of the loop, about 0.005 per meter of cable

# 2. The steps
STEP = {
    # a short cable first; then with the drive chain in place and --reference; seconds each
    "line": R.line_response(out_ch=OUT_CH),
    # two readouts behind a splitter; a few minutes
    "noise": R.output_noise(out_ch=OUT_CH, cable_delay_us=CABLE_DELAY_US),
    # the same with 100 m of cable (about 0.5 us): lower offsets
    "noise_long_cable": R.output_noise(out_ch=OUT_CH, cable_delay_us=0.5, out_gains=()),
    # one hour first, to see the scatter; then a day
    "drift_hour": R.output_drift(out_ch=OUT_CH, ref_chs=REF_CHS, interval_s=20, duration_s=3600),
    "drift_day": R.output_drift(out_ch=OUT_CH, ref_chs=REF_CHS, interval_s=60, duration_s=86400),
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
    parser.add_argument("--dry-run", action="store_true", help="fake board, nothing is kept")
    args = parser.parse_args(argv)
    plan = [STEP[args.step]] if args.step else PLAN
    if args.reference:
        if args.step != "line":
            parser.error("--reference goes with --step line")
        plan = [R.line_response(out_ch=OUT_CH, reference=args.reference)]
    return run(bench_session(args.data), plan, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
