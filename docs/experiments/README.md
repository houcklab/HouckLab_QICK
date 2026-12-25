# Experiments

One page per **step**. A step is one entry in a session `PLAN`; it wraps one or more
experiment classes (`T1FF`, `QubitSpecSliceFF`, ...) and decides which config they
see, what they save and what they hand to later steps.

- New to the code base: read [running_a_session.md](../running_a_session.md) first, then
  the page of the step you want to run.
- Changing three numbers before a run: the recipe table at the top of the step page, or the
  [knobs table](../parameters.md#knobs-you-change-every-session) of the parameter reference.
- Each step page opens with a generated block: a **Recipe** line naming its `R.<step>`
  function, its regime, run function and session groups, then a table of every keyword with
  its default, units and meaning. The block sits between two `params:begin` / `params:end`
  HTML comments and is rewritten by `python scripts/gen_docs.py` from
  `qicklab/core/params.py` and the recipe signature; edit those, not the block. The CSTQ03
  values of every step are in the session runners, e.g. `runners/CSTQ03_nucell_fab2026_10_session.py` (`STEP[...]`).
- Every parameter, of every step, group and device field, is in
  [parameters.md](../parameters.md), generated from the same registry.

## Running a step

```python
from devices.CSTQ03_nucell_fab2026_10 import DEVICE
from qicklab.core.session import Session, run
from qicklab.runs import groups as G
from qicklab.runs import recipes as R

SESSION = Session(DEVICE, qubit_readout=5, qubit_pulse=5)

PLAN = [
    R.transmission_fit(),
    R.two_tone_spec(),
    R.amplitude_rabi(),
    R.t1(),
    R.t1(relax_delay=5000),        # repeats allowed; per-step override
]
run(SESSION, PLAN)                 # run(SESSION, PLAN, dry_run=True) compiles every program without hardware
```

The snippets on the experiment pages show only the `PLAN` lines; imports and `SESSION` are
as above. Values resolve as library recipe default < session group
(`Session(coherence=G.coherence(...))`, see
[shared groups](../running_a_session.md#shared-groups)) < keyword on the step. The
hand-written **Parameters** section further down each page describes the legacy keys the run
function reads (`T1_step`, `Shots`, ...); the recipe table at the top lists the keyword for
each, usually its snake_case form (`t1_step`, `shots`; `R.LEGACY_KEYS` holds the exact map).

## Config regimes A and B

Every step runs under one of two configs; `run()` rebuilds the config only when two
consecutive steps differ in regime. Details in
[concepts/config_regimes.md](../concepts/config_regimes.md).

| | Regime A (measurement) | Regime B (single shot) |
|---|---|---|
| Readout window | `Device.readout_window` (CSTQ03: 15 us window, 0.3 us ADC offset) | `Device.ss_window` / `single_shot` group |
| `qubit_gain` means | spectroscopy drive gain | pi-pulse gain |
| Carry-overs | `pulse_freq` (transmission steps) and `res_phase` (active-reset calibration) persist | dropped: rebuilt from `BASE_CONFIG` |

## Index

| Step | Class(es) | Regime | Purpose | Page |
|---|---|---|---|---|
| constant_two_tone | `ConstantTwoTone` | A | Resonator + qubit tones on continuously, no readout | [cw_tones.md](cw_tones.md) |
| constant_tone | `SingleTone` | A | Resonator tone only, no readout | [cw_tones.md](cw_tones.md) |
| output_noise | `OutputNoise` | A | Bench loop: noise of an output against offset, limits, gate error | [output_noise.md](output_noise.md) |
| output_hold | `OutputHold` | A | Bench: tones or levels held for an external instrument | [cw_tones.md](cw_tones.md#output_hold) |
| output_drift | `OutputDrift` | A | Bench loop: slow drift of an output against references | [output_drift.md](output_drift.md) |
| line_response | `LineResponse` | A | Bench loop: tails, echoes, compression and phase shift of the drive chain, for a 20 ns gate | [line_response.md](line_response.md) |
| transmission_fit | `CavitySpecFF` | A | Resonator sweep + hanger fit; carries the fit minimum to later steps | [transmission_fit.md](transmission_fit.md) |
| transmission_sweep | `CavitySpecFF` | A | Resonator sweep; carries dip (or peak) to later steps | [transmission_sweep.md](transmission_sweep.md) |
| two_tone_spec | `QubitSpecSliceFF` | A | Qubit spectroscopy, up to two peaks + Lorentzian fits | [two_tone_spec.md](two_tone_spec.md) |
| spec_gain_length_sweep | `QubitSpecSliceFF` | A | Two-tone spec on a grid of drive gain x drive length | [spec_gain_length_sweep.md](spec_gain_length_sweep.md) |
| trans_qubit_spec | `QubitSpecSliceFF` | A | The same two-tone spec repeated many times (time series) | [trans_qubit_spec.md](trans_qubit_spec.md) |
| chi_shift | `ChiShift` | A | Resonator sweep with and without a pi pulse; dispersive shift | [chi_shift.md](chi_shift.md) |
| amplitude_rabi | `AmplitudeRabiFF`, `AmplitudeRabiFF_N` | A | Drive-amplitude sweep; pi gain | [amplitude_rabi.md](amplitude_rabi.md) |
| t1 | `T1FF` | A | Energy relaxation | [t1.md](t1.md) |
| t2_ramsey | `T2R` | A | Ramsey T2*, fringe frequency | [t2_ramsey.md](t2_ramsey.md) |
| t2_echo | `T2EMUX` | A | Hahn / CPMG echo T2E | [t2_echo.md](t2_echo.md) |
| photon_dephasing | `PhotonDephasing` | A | Echo with a tone on the readout mode: 2chi, photon number, limit on thermal photons | [photon_dephasing.md](photon_dephasing.md) |
| noise_spectrum | `NoiseSpectrum` | A | T1, echo and CPMG / XY trains or spin locking in one record: noise spectrum, photon step | [noise_spectrum.md](noise_spectrum.md) |
| level_populations | `LevelPopulations` | A | Populations of levels 0, 1, 2 against temperature or after a burst, and the 1-2 heating rate | [level_populations.md](level_populations.md) |
| t1_t2e, t1_t2r_t2e | `T1FF`, `T2EMUX`, `T2R` | A | Back-to-back coherence sets, repeated | [coherence_combos.md](coherence_combos.md) |
| interleaved_coherence | `UndrivenSingleShot`, `T1FF`, `T2R`, `T2EMUX` | A, swaps to B per sub-step | Long unattended loop: undriven single shot, T1, T2R, T2E | [interleaved_coherence.md](interleaved_coherence.md) |
| two_tone_charge_dispersion_quasicw | `QubitSpecSliceFF`, `ChargeDispersionQuasiCW` | A | Find the parity doublet, then stream shots at it | [charge_dispersion.md](charge_dispersion.md) |
| modified_ramsey | `ModifiedRamsey` | A | Fixed-tau charge-parity Ramsey record + HMM | [modified_ramsey.md](modified_ramsey.md) |
| modified_ramsey_control | `ModifiedRamsey`, `QubitSpecSliceFF`, `SingleShotProgramFFMUX` | A | Sweet-spot control for modified_ramsey | [modified_ramsey_control.md](modified_ramsey_control.md) |
| charge_dispersion_quasicw | `ChargeDispersionQuasiCW` | A | Shot-resolved two-tone at a fixed qubit frequency | [charge_dispersion.md](charge_dispersion.md) |
| charge_dispersion_ramsey | `ChargeDispersion` | A | Fixed-wait Ramsey parity readout | [charge_dispersion.md](charge_dispersion.md) |
| charge_sweep | `QubitSpecSliceFF` | A | Two-tone spec vs charge bias | [charge_sweep.md](charge_sweep.md) |
| charge_transmission_sweep | `CavitySpecFF` | A | Resonator sweep vs charge bias | [charge_transmission_sweep.md](charge_transmission_sweep.md) |
| active_reset_verify | `ActiveResetVerify` | A | Verifies the measurement-based active reset ([how reset works](active_reset.md)) | [active_reset_verify.md](active_reset_verify.md) |
| single_shot | `SingleShotProgramFFMUX` | B | g/e IQ clouds, threshold, readout contrast | [single_shot.md](single_shot.md) |
| ef_calibration | `EFCalibration` | B | Anharmonicity and pi pulse of the 1-2 transition | [gate_tuneup.md](gate_tuneup.md) |
| gate_tuneup | `GateTuneup` | B | Joint tune-up of frequency, gain, derivative part and phase of a short pi/2 pulse | [gate_tuneup.md](gate_tuneup.md) |
| clifford_rb | `CliffordRB` | B | Standard, leakage and purity randomized benchmarking against gate and idle time | [clifford_rb.md](clifford_rb.md) |
| undriven_single_shot | `UndrivenSingleShot` | B | IQ clouds and switching with no qubit drive | [undriven_single_shot.md](undriven_single_shot.md) |
| t1_single_shot | `T1_SS` | B | Single-shot (thresholded) T1 | [t1_single_shot.md](t1_single_shot.md) |
| readout_optimize | `ReadOpt_wSingleShotFF` | B | Readout gain x frequency map | [readout_optimize.md](readout_optimize.md) |
| hidden_share | `HiddenShare` | B | Share of the parity switches hidden in a short read, over read length x gain | [hidden_share.md](hidden_share.md) |
| parity_recovery | `ParityRecovery` | B | Parity switching rate against the delay after a quasiparticle pulse | [parity_recovery.md](parity_recovery.md) |
| two_qubit_parity | `TwoQubitParity` | B | Parity switches and episodes shared by two qubits, both read in turn on two readout channels | [two_qubit_parity.md](two_qubit_parity.md) |
| undriven_readout_optimize | `UndrivenReadoutOptimize` | B | Undriven parity-blob separation over readout freq x gain, at the best charge park | [undriven_readout_optimize.md](undriven_readout_optimize.md) |
| qubit_optimize | `QubitPulseOpt_wSingleShotFF` | B | Qubit gain x frequency map | [qubit_optimize.md](qubit_optimize.md) |
| auto_coherence | `QubitSpecSliceFF`, `AmplitudeRabiFF`, `SingleShotProgramFFMUX`, `T1FF`, `T2R`, `T2EMUX` | B | Automated calibration, then T1/T2R/T2E | [auto_coherence.md](auto_coherence.md) |
| zero_span_parity | `ZeroSpanParity` | B | Zero-span two-tone parity switching | [zero_span_parity.md](zero_span_parity.md) |

Pages that are not steps: [active_reset.md](active_reset.md) (the reset block shared by
`modified_ramsey` and `active_reset_verify`) and [twpa.md](twpa.md) (standalone TWPA
bias/pump scripts, no session).

## Behaviour common to all steps

- **Files.** `outerFolder` is `<data_root>/Q{qubit_readout}//`. Each experiment instance
  writes `<outerFolder><path>/<path>_<YYYY_MM_DD>/<path>_<YYYY_MM_DD_HH_MM_SS>_data.h5`
  (+ `.png`, `.json`; `_1`, `_2`, ... is appended to all three if a run of the same `path`
  in the same second already took the name). The h5 holds one float64 dataset per numeric
  key of `data['data']` (complex keys as complex128, str keys as UTF-8 strings;
  [undriven_single_shot](undriven_single_shot.md#outputs) differs: float32/uint8 traces, SoftLinks for
  duplicates, regenerable axes dropped) and the config as a JSON string in
  `attrs["config"]`; the `.json` holds the same config. Each save also writes
  `<json stem>_provenance.json` and `attrs["provenance"]` (versions, board hash, git commit,
  session, last yoko level; [architecture](../architecture.md#provenance)). Each page gives
  its `path` and any filename suffix.
- **Saved config is the experiment's own copy after the run.** Several experiments write
  into it during acquire/display (`pulse_freq` at the last sweep point, `reps`, `rounds`,
  ...). Each page lists what changes.
- **Units.** Frequencies in MHz as programmed (absolute only while `cavity_LO = 0` and
  `mixer_freq = 0`), times in us, gains in DAC units (0..32767). Raw integers in pulse
  diagrams are tProc cycles (1 cycle = 2.32515 ns at the 430.08 MHz tProc clock of the
  current board). See [concepts/timing_and_units.md](../concepts/timing_and_units.md).
- **Waits.** Every wait in these programs runs from the end of one pulse to the start of the
  next ([timing_and_units](../concepts/timing_and_units.md#waits-are-between-pulse-edges)).
- **Plot windows.** Importing the analysis package currently switches matplotlib to Agg, so
  `plotDisp=True` does not open or block on a window; figures are only saved as PNG
  ([running_a_session](../running_a_session.md#plots)).
- **Fits.** Unless a page says otherwise, fit results are printed and drawn in the PNG
  title but are **not** written to the h5. Refit from the saved arrays if you need them.
- **PMOD pin 0.** Some programs fire a trigger on pin 0 around each qubit pulse
  (`trig_delay`, `trig_buffer_start/end`); others do not. Each page says which. The code
  does not say what pin 0 drives on the current setup; check
  [hardware.md](../hardware.md) before relying on it.
