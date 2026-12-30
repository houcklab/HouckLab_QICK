"""Set a voltage on the Keysight B2910CL and measure the current.

    python RunKeysightB2910.py            # read-only: identity, programmed level, output state, and a new
                                            # current measurement if the output is on
    python RunKeysightB2910.py --measure  # fresh current readings at the present level (output must already be on;
                                            # changes no settings and never switches the output)
    python RunKeysightB2910.py --apply    # output must already be on: configure, ramp from the present level to
                                            # each voltage in SETTINGS, measuring at every step so the front panel
                                            # updates (not printed), then measure and print at the final level.
                                            # If the output is off, warn and change nothing.

Edit SETTINGS below before using --apply. This script never switches the output on. If anything goes wrong
(including Ctrl+C) the output is left where it is; with leave_output_on=False a successful run ends by
ramping to 0 V and switching the output off.
"""
import argparse
from pathlib import Path
import sys
import time

for parent in Path(__file__).resolve().parents:
    if (parent / 'WorkingProjects').is_dir():
        if str(parent) not in sys.path:
            sys.path.insert(0, str(parent))
        break
else:
    raise RuntimeError('Could not find the HouckLab_QICK repo root (no WorkingProjects/ above this file).')

from WorkingProjects.TLS_Spectroscopy.Client_modules.PythonDrivers.KeysightB2910 import KeysightB2910

SETTINGS = {
    'address': 'USB0::10893::9220::MY65150190::0::INSTR',
    'voltage_limit_V': 20.0,          # software limit; any requested level beyond this is refused
    'current_compliance_A': 100e-9,    # instrument current limit
    'nplc': 1.0,                     # current-measurement integration time (power-line cycles)
    'voltages_V': [0.0],  # levels to visit, in order (ramped from the present level while the output is on)
    'settle_s': 0.5,                 # wait at each level before measuring
    'measurements_per_level': 1,
    'ramp_step_V': 0.001,            # ramp increment while the output is on
    'ramp_interval_s': 0.01,        # dwell per increment
    'measure_every_n_steps': 50,      # --apply: measure on every nth ramp step (updates the front panel; not printed).
                                     # 1 = every step, 0 = no measurements during the ramp
    'step_log_csv': None,            # e.g. r'C:\data\b2910_ramp.csv' to also save the ramp readings
    'leave_output_on': True,        # True: stay at the last level when done instead of ramping to 0 V and switching off
}


def read_only(smu):
    print(f'Identity:          {smu.idn}')
    print(f'Programmed level:  {smu.get_voltage():+.6g} V')
    output_on = smu.is_output_on()
    print(f'Output on:         {output_on}')
    print(f'Current limit:     {smu.get_current_compliance():.6g} A')
    errors = smu.get_errors()
    print(f'Error queue:       {errors if errors else "empty"}')
    if output_on:
        print(f'Current:           {smu.get_current():+.6e} A  (new measurement)')
    else:
        print('Current:           not measured (output off)')


def measure_only(smu, s):
    """Fresh current readings at whatever level the instrument is already sourcing."""
    if not smu.is_output_on():
        raise RuntimeError('Output is off; --measure only reads an output that is already on (use --apply to source)')
    level = smu.get_voltage()
    for _ in range(int(s['measurements_per_level'])):
        current = smu.get_current()
        print(f'  sourcing {level:+.4f} V | measured {current:+.6e} A'
              + ('  (CURRENT LIMIT REACHED)' if smu.compliance_tripped() else ''))


def apply(smu, s):
    """Ramp from the present level to each level in SETTINGS. Requires the output to already be on;
    if it is off, warn and change nothing. Returns True if the levels were applied."""
    if not smu.is_output_on():
        print('WARNING: output is off; nothing was changed. Switch the output on (e.g. from the front panel) '
              'and run --apply again.')
        return False
    smu.ramp_step_V, smu.ramp_interval_s = s['ramp_step_V'], s['ramp_interval_s']
    smu.configure_voltage_source(current_compliance=s['current_compliance_A'], nplc=s['nplc'])
    print(f"Configured: voltage source, current limit {s['current_compliance_A']:.3g} A, NPLC {s['nplc']:g}")
    rows = []
    t0 = time.time()
    warned = {'limit': False}
    every_n = int(s['measure_every_n_steps'] or 0)
    if every_n < 0:
        raise ValueError('measure_every_n_steps must be >= 0')
    counter = {'step': 0}

    def read_step(level):
        """Called by the driver after each ramp step. On every nth step, measures voltage and current so the
        front panel updates (and the readings can be saved to step_log_csv); prints only if the current limit is hit."""
        counter['step'] += 1
        if counter['step'] % every_n:
            return
        v, i = smu.measure_voltage(), smu.get_current()
        limited = smu.compliance_tripped()
        rows.append((time.time() - t0, level, v, i, int(limited)))
        if limited and not warned['limit']:
            warned['limit'] = True
            print(f'    WARNING: current limit reached at applied {level:+.4f} V (measured {i:+.6e} A)')

    try:
        for target in s['voltages_V']:
            start = smu.get_voltage()
            print(f'Ramping {start:+.4f} -> {target:+.4f} V')
            counter['step'] = 0   # count restarts for each target level
            # output is on, so this ramps from the present level; read_step measures on every nth step
            smu.set_voltage(target, on_step=read_step if every_n > 0 else None)
            print(f'Ramped {start:+.4f} -> {target:+.4f} V')
            time.sleep(s['settle_s'])
            for _ in range(int(s['measurements_per_level'])):
                v, i = smu.measure_voltage(), smu.get_current()
                print(f'  settled at {target:+.4f} V | measured {v:+.6f} V, {i:+.6e} A'
                      + ('  (CURRENT LIMIT REACHED)' if smu.compliance_tripped() else ''))
    finally:
        # Saved even if the ramp stops early (error or Ctrl+C), so partial ramps are kept.
        if rows and s['step_log_csv']:
            import csv
            with open(s['step_log_csv'], 'w', newline='', encoding='utf-8') as fh:
                writer = csv.writer(fh)
                writer.writerow(['time_s', 'applied_V', 'measured_V', 'measured_A', 'current_limit_reached'])
                writer.writerows(rows)
            print(f"Saved {len(rows)} ramp-step readings to {s['step_log_csv']}")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--apply', action='store_true', help='Actually apply the voltages in SETTINGS')
    mode.add_argument('--measure', action='store_true',
                      help='Take fresh current readings at the present level (output must already be on)')
    args = parser.parse_args()
    s = SETTINGS
    smu = KeysightB2910(s['address'], voltage_limit=s['voltage_limit_V'])
    try:
        read_only(smu)
        if args.measure:
            measure_only(smu, s)
            return
        if not args.apply:
            print('Read-only run: nothing applied. Use --measure to read the current, --apply to set voltages.')
            return
        if not apply(smu, s):
            return
        if s['leave_output_on']:
            print(f'Leaving output on at {smu.get_voltage():+.4f} V')
        else:
            print('Ramping to 0 V and switching the output off')
            smu.shutdown()
    finally:
        smu.close()


if __name__ == '__main__':
    main()
