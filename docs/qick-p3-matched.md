# RFSoC TLS setup and pulse validation

Use [TLSSpectroscopy.py](../WorkingProjects/TLS_Spectroscopy/Client_modules/Runners/TLSSpectroscopy.py) one stage at a time. The analysis and timing conventions follow Houck-Lab-Qua on marty-branch at da8b6e04. QICK uses its own tProcessor program, signed DAC counts, absolute MHz and microseconds. All acquisition flags start off. The example chip values in the runner belong to another setup.

## Establish the branch

1. Check the board, DAC routing and qubit profile. Save P1's resonator lookup and select it in P2. Verify the measured qubit trace across the proposed branch.
2. Set the park, target, drive, readout and frequency limits from this device. Keep the P2 fit in `P3_FLUX_FIT_PARAMS` when advancing `FLUX_FIT_PARAMS` to the corrected P4 fit. The same P2 fit must identify the correction throughout validation.

## Validate a step

Use the following switches in `P3_STEP_RESPONSE` separately.

| Switch | Purpose |
| --- | --- |
| `run_fit` | P3a records the uncorrected response, checks the tracked line and fits the correction. Set `fit_correction=False` for a diagnostic without a correction. Inspect the spectrum, coverage and fit. |
| `run_correct` | P3b applies the chosen `correction_json` and uses its saved frequency reference. Keep residual composition off for validation. If you fit a residual, validate the resulting JSON again. |
| `run_full_pulse` | Use the reviewed JSON to acquire target ON, target OFF, park ON and park OFF. Inspect the return and the baseline before advancing. |

The default P3a and P3b probes use 55 delays from 1 to 500 µs. The flux command for a hold of length H accounts for both edges. At return time r, its normalized value is m(H+r) − m(r). Allow 5 µs for recovery and 2500 µs for rearm by default.

Set `full_pulse.park_mhz` to an inclusive (low, high, step) window measured at park. A wider `uncorrected_mhz` must include the corrected grid with identical spacing. Park controls use the longest excursion. Negative times refer to the next rising edge. Leave time for both the probe and readout before it. Each park block discards one warm-up sweep.

The four programs compile before acquisition. Check signed DAC limits, program memory and saved timing if compilation fails. Each block saves independently. Inspect the raw maps as well as the comparison. A flat frequency near the sweet spot cannot by itself establish the sign of the returning flux.

## Advance to TLS

Pin the reviewed correction for P4 and check the new frequency map. Refresh single-shot calibration at park. For `P6_5PT_T1`, choose `dc_min` and `dc_max` on one measured monotonic P4 branch. Inspect the two reference populations and three survival points in both directions. The default duration gives one pass. Verify contrast, fitted lifetimes, the realized DAC grid and reset behavior before scheduling repeats.

Verify on the target RFSoC and device. Offline compiler tests and replays of Marty spectra do not calibrate another flux line.
