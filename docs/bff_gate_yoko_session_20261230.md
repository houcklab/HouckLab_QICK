# BFF session 2026-12-30: Yoko transmission sweep, Keysight gate driver, T1 vs flux vs gate

Branch `bff/tls-spectroscopy` (worktree `HouckLab_QICK-TLS`), chip `FTT02_AlOxJJ_GlobalGate`.

## What is on GitHub now

Pushed to `origin/bff/tls-spectroscopy` (a separate BFF branch; `origin/tls-spectroscopy` was not touched):

| Commit | Contents |
|---|---|
| `10541d04` | Code: Yoko transmission sweep in `GateCalibration.py`, Keysight B2910 driver + runner, standalone T1-vs-flux-vs-gate runner |
| `5246b1ee` | Measurement-PC settings: nameserver `192.168.1.130`, `initialize.py` readout/data folder, `GateCalibration.py` parameters for 6p77 |

`bff/tls-spectroscopy` was cut from `tls-spectroscopy` at `68dacdea`. Since then Rumman pushed
`2a3d1a2d` ("Match Marty P3 step validation and full-pulse timing on QICK") to `tls-spectroscopy`;
it is **not** in the BFF branch yet. It touches none of the files above, and a test merge with the
local `TLSSpectroscopy.py` edits was conflict-free.

**Not committed (on purpose):** local edits to `Runners/TLSSpectroscopy.py` (SET_YOKO, YOKO_VISA
`91PB12677` at 0.01 V, step-1 range). Keep `TLSSpectroscopy.py` out of BFF commits.

## New code and how to use it

All paths under `WorkingProjects/TLS_Spectroscopy/Client_modules/`.

### Yoko transmission vs DC flux: `Runners/GateCalibration.py`
- Turn on with `P_TRANSMISSION_VS_YOKO["run"] = True`. Uses the existing `TransmissionVsFlux`
  experiment with the `YOKOGS200` driver (Yoko `USB0::0x0B21::0x0039::91PB12677::0::INSTR`).
- `voltage_limit_v`: sweep refused before the Yoko is touched if any point exceeds it.
- `instant_set`: True writes each level in one command (hardware-limited); False ramps at 25 mV/s
  (driver default 0.5 mV / 20 ms). The `YOKOGS200` driver warns that a dwell below 1 ms has heated
  the fridge, so instant jumps carry that risk.
- `finish_at`: `"start"` (voltage before the sweep), `"zero"`, or `"last"`; also applied on error or Ctrl+C.
- Saves `.h5`, `.pkl`, |S21| map PNG and a dip-vs-voltage lookup CSV; prints a cosine fit of dip vs voltage.
- Loops frequency points from Python, so it is slow (freq_points x voltage_points acquisitions).

### Keysight B2910CL driver: `PythonDrivers/KeysightB2910.py`, `Runners/RunKeysightB2910.py`
- Copied from the QUA repo (`Houck-Lab-Qua`, `dorothy-branch`, commit `e6647b6`). Needs only `pyvisa`.
- Safety built in: never switches the output on; ramps; software voltage limit; spot measurements
  refuse to run with the output off.
- Runner modes: no arguments = read-only status; `--measure`; `--apply` (output must already be on).
  Settings (address `MY65150190`, 20 V limit, 100 nA compliance, voltages `[0]`) are Dorothy's.

### T1 vs flux vs gate voltage: `Runners/GateVoltageT1Map.py` + `Helpers/gate_t1_map.py`
- Port of the QUA `GateVoltageT1Map.py`. Gate loop, gate adapters (Keysight or Yokogawa) and the
  live Γ₁(gate, flux) map are the same. The QUA inner scan (`StaticFluxT1Scan`, OPX static DC flux)
  cannot run on QICK, so each gate voltage runs one pass of the QICK `T1FullCurveVsFlux` (the
  experiment behind TLSSpectroscopy step 6; fast-flux DAC targets).
- Per gate: ramp gate, wait `gate_settle_s`, read gate current, calibrate (OPX active-reset session
  if `RESET_MODE="active"`, else single-shot cal), run the flux scan, update map `.png/.npz/.csv`.
  `recalibrate_each_gate=False` calibrates only at the first gate.
- Safety: gate output must already be on; voltages and `gate_final_V` checked against
  `gate_voltage_limit_V` up front; flux-bias Yoko address refused as a gate source; on error or
  Ctrl+C the gate stays where it is; `--dry-run` (or `DRY_RUN = True`) touches nothing.
- **Placeholders to set before a real run:** flux range (-2000..+2000 DAC, step 200), gate voltages
  `[0, 0.5, 1.0]` V (limit 2 V), `QUBIT`, `FLUX_FIT_PARAMS` (None = no frequency axis), gate Yoko
  address `91S929899` (confirm it is the gate, not a flux line). Flux-tail compensation is off by
  default (needs a step-3 JSON).
- Tested offline only (fake board/gate/scans); not yet run on hardware.

#### Static Yoko flux bias: `FLUX_SOURCE = "yoko"` + `Helpers/static_flux_t1.py`
- `Helpers/static_flux_t1.py` is the QICK port of the QUA `StaticFluxT1Scan`: same plan / run / analyze
  structure and settings names, serpentine `n_passes`, joint `linear_p0` fit (shared P0 floor; QUA
  `fit_t1_joint` unchanged), per-pass fits + forward/reverse correlation, `_gamma1_vs_dc.csv` and 3-panel PNG.
- On QICK: the flux Yoko holds each DC voltage statically; each point is an `mCoherence.T1` at park (no flux
  pulse, follows `RESET_MODE`); qubit / reset / readout frequencies are shifted by their offset from the
  calibration point, from a QUA-style `flux_map_json` or QICK `qubit_flux_fit_params` (Yoko volts) and a
  `resonator_lookup_csv` (from the Yoko transmission sweep). Neither set -> frequencies stay fixed (warned).
- Runner, per gate voltage: gate ramp + settle -> flux Yoko to `calibration_V` (default: Yoko voltage at
  start) -> calibrate -> static scan -> map row (x axis = Yoko voltage).
- Safety: Yoko must already be in voltage mode (never switched); all voltages incl. the calibration point
  checked against `flux_dc_abs_limit_V`; no extrapolation beyond the resonator lookup; flux Yoko refused as
  the gate source; Yoko ends at `finish_at` (start / zero / last) also after an error or Ctrl+C.
- Ctrl+C keeps a partial 1D scan; a board error mid-scan loses that scan (as in the QUA version).
- Placeholders: range -0.1..+0.1 V step 0.01 V, limit 1 V, no frequency tracking. The time estimate omits
  QICK per-program overhead (one program per flux point and delay).
- Tested offline (fake T1 with a known Gamma1 peak: recovered within 3.6 %, pass correlation 0.996).

## Measurement run this session
- `GateCalibration.py` transmission, qubit 6p77, 6747-6787 MHz, 401 pts, 500 shots, gain 6500,
  10 us: resonator dip at **6756.8 MHz** (data under
  `Z:/FluxTeam/Data/FTT02_AlOxJJ_GlobalGate_2026_10_28/RFSOC/6p77`).

## Environment gotchas
- Run with **Python 3.10** (`C:\Program Files\Python310\python.exe`, has Pyro4/qick). The conda
  `qick_env` is Python 3.9 and fails on `dict | None` in `active_reset_OPX/production.py`.
  In VS Code: *Python: Select Interpreter*.
- PowerShell may have `Houck-Lab-Qua\qua-env` active; that env has no Pyro4.
- `GateCalibration.py` and `GateVoltageT1Map.py` add the repo root to `sys.path`, so they run
  directly from `Runners/`.
- The progress spinner crashes (`UnicodeEncodeError`, cp1252) when output is piped/redirected;
  set `PYTHONIOENCODING=utf-8`. In the first run this also made the board report
  "exception in readout loop"; the rerun with UTF-8 was clean.

## Open items
- Merge `origin/tls-spectroscopy` (`2a3d1a2d`) into the BFF branch when wanted.
- QUA repo (`Houck-Lab-Qua`), not pushed anywhere:
  - `codex/backup-before-power-20261127-203822`: 14 Rumman Dorothy bring-up commits (2026-11-27),
    on top of 2 unpushed `marty-branch` commits. Ask Rumman before pushing.
  - `Houck-Lab-Qua-Dorothy` worktree (`bff/dorothy-fttv03-alox`): 10 modified + 6 untracked files
    (BFF meta dict, Windfreak/LO drivers, tests), uncommitted.
  - `dorothy-branch` itself, including `StaticFluxT1Scan.py` and `GateVoltageT1Map.py`, is fully pushed.
- HouckLab_QICK: `QM_Team` has one 2024 commit (`a48ccddf`, Alex Place) on no remote.
