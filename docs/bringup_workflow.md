# Bring-up workflow: characterising a new chip

The order in which a fresh device is characterised, from an amplifier that works to the
specialised charge-parity measurements. Each stage lists the step(s) to run, the knobs that
matter, what a good result looks like (with CSTQ03 numbers as examples) and what to write back
into the device file. Session mechanics are in [running_a_session.md](running_a_session.md);
device fields in [adding_a_device.md](adding_a_device.md); every knob named below, with units
and default, in [parameters.md](parameters.md) (its first table holds the ones most sessions
change).

```
0 device file + dry run
1 TWPA bias, then pump
2 transmission          -> Readout.freq, Readout.gain, cavity_min
3 two-tone spec         -> Qubit.freq (Qubit.spec_gain)
4 amplitude Rabi        -> Qubit.gain (pi), Qubit.sigma
5 single shot + optimise-> Readout.gain/freq, Qubit.pi2_gain, readout windows
6 coherence benchmark   -> Qubit.t1_us; T1, T2R, T2E recorded for the device
7 specialised           -> ParityParams, bias point; charge dispersion, Modified Ramsey,
                           zero span, undriven single shot
```

Stage 6 is not optional: T1, T2R and T2E are measured on every new device as the standard
benchmark before any specialised measurement.

## 0. Device file and dry run

Create `devices/<NAME>.py` with design values (resonator and qubit frequencies from design or a
VNA scan, placeholder gains). Run `DEVICE.validate()` and a dry run of the first plan. Fix
anything that fails before cooling down.

## 1. TWPA

Bias first, pump second. Scripts in `qicklab.twpa` are standalone and ask you to type `yes`
before touching an instrument. The order below ends with the bias at the operating point and the
pump ON: `flux_sweep` ends by ramping the bias to 0, so it runs before `set_bias`, and
`pump_sweep` always leaves the pump off.

| order | script | knobs | good |
|---|---|---|---|
| 1 | `python -m qicklab.twpa.flux_sweep` (calibration, once per cooldown) | +/-25 uA, pump off; ends at 0 uA | transmission enhancement near about 11 uA, strong suppression near about 25 uA. A spread under 0.5 dB means the DC path is open |
| 2 | `python -m qicklab.twpa.set_bias` | target current; ramp at most 300 nA/s from 0, pump OFF | reaches target without trapping flux |
| 3 | `python -m qicklab.twpa.pump_sweep` (if no operating point yet) | pump freq x power grid; one pump-OFF reference per frequency row; leaves the pump OFF | best band-mean gain against the row's pump-OFF trace; the script prints band-min gain and ripple there |
| 4 | `python -m qicklab.twpa.gain_compare` | pump off/on interleaved; a completed run leaves the pump ON at the ON point (`LEAVE_PUMP_ON = True`, `--off` to switch it off); Ctrl-C or an error leaves it OFF | broadband positive gain, often about 15-20 dB with modest ripple. Band-mean gain under 1 dB: pump off-optimum, under-powered or not reaching the TWPA |
| 5 | `python -m qicklab.twpa.set_pump --on` | `PUMP_SETTINGS` (`(freq_GHz, power_dBm)` per channel) | pump on, script leaves the port open on purpose (closing would switch RF off). Needed after `pump_sweep` or an interrupted `gain_compare`; after a completed `gain_compare` the pump is already on, and re-running parks `PUMP_SETTINGS` (connecting switches RF off for a moment). `DISABLE_PUMP = True` is committed, so without `--on` the script only turns the pump off |

Before qubit measurements, check the last line of `twpa_state.jsonl` in the TWPA calibration
folder: every TWPA script appends its end state there (bias readback, pump state, PNA-X or RFSoC
settings), and it is the only record of the pump state, because connecting to the SynthHD
switches the pump off. Details: [twpa](experiments/twpa.md#state-log).

`flux_sweep`, `pump_sweep` and `gain_compare` read |S21| from the PNA-X by default; `--rfsoc`
(or `TRANSMISSION_SOURCE = "rfsoc"`) takes it from the RFSoC readout chain instead, same sweep
and outputs ([RFSoC transmission](experiments/twpa.md#rfsoc-transmission)).

Keep the PNA-X at -25 dBm (or the RFSoC tone at a low gain, `RFSOC_GAIN`) so the probe does not
saturate the TWPA. Datasheet limits: nominal
bias about 11 uA; do not sweep well above that in normal operation (flux trapping, reduced
performance); 25 uA is for one-off calibration.

CSTQ03 (2026-10 cooldown): pump ch1 10.7165 GHz at -5.5 dBm. Bias history and open questions
are in [devices/CSTQ03.md](devices/CSTQ03.md#twpa). Details of the scripts:
[hardware.md](hardware.md).

## 2. Transmission: find the resonator

Pages: [transmission_fit](experiments/transmission_fit.md),
[transmission_sweep](experiments/transmission_sweep.md).
Steps: `transmission_fit` (hanger fit, writes the fitted curve's minimum into the session config) or
`transmission_sweep` (takes the min or max point). `constant_tone` plays a CW readout tone for
looking at the line on a spectrum analyser, until you press Enter (then `soc.reset_gens()`).

| knob | where | CSTQ03 value | notes |
|---|---|---|---|
| span | `transmission` group `span` | 5 MHz (+/-) | the sweep is `pulse_freq +/- span`; widen for a first search |
| points | `transmission` group `num_points` | 201 | |
| averaging | `reps`, `rounds` | 20 x 20 | see [concepts/averaging.md](concepts/averaging.md); prefer `reps` (hardware averaging in one program) over `rounds` (one program per round, each a chance to hit the stale-shot-counter race). 400 x 1 averages the same shots as 20 x 20 with 20x fewer program starts |
| readout gain | `Readout.gain` | 1000-4500 across Q1-Q6 | |
| dip or peak | `Device.cavity_min` | `True` (dip) | decides which extremum `transmission_sweep` tracks |

Good: a clear dip (for `cavity_min=True`) well inside the span, and a hanger fit that converges
(start values from the trace: f0 at the raw minimum, Qtot from the span, asymmetry 0; Qint =
\|1/(1/Qtot - 1/Qext)\|).

Readout gain: raise it until the response is clear, and stop below where it was judged
"too much". CSTQ03 examples (runner notes, undated): Q4 at 7288.48 MHz, 400 good and 420 too much;
with the directional coupler 1400 good and 1500 maybe too much; Q2 coarsely tuned to 4000 with
"behaviour at 4500". The gain is refined later by `readout_optimize` (stage 5).

Write back: `Readout.freq` from the calibration line `transmission_fit` prints. The in-session
`pulse_freq` carry-over is lost at the next switch to the single-shot regime, so the device file
must hold it. The kappa it prints is kappa_tot/2pi in MHz (total linewidth; kappa_ext/2pi is printed too):
use it for `Readout.kappa_mhz`, and note that `reset_readout_relax_delay` >= 6/kappa needs the angular
kappa, i.e. 6/(2 pi x kappa_tot/2pi) (0.19 MHz -> 5 us).

## 3. Two-tone spectroscopy: find the qubit

Pages: [two_tone_spec](experiments/two_tone_spec.md),
[spec_gain_length_sweep](experiments/spec_gain_length_sweep.md).
Step: `two_tone_spec` (QubitSpecSliceFF). The `spec` group is shared with every other
spectroscopy-type step and with the regime-A base config.

| knob | `spec` group key | CSTQ03 value | notes |
|---|---|---|---|
| span | `spec_span` (cfg `SpecSpan`) | 10 MHz (+/-) | centred on `Qubit.freq` |
| points | `spec_num_points` (cfg `SpecNumPoints`) | 201 | |
| drive gain | `gain` | 800 | the gain `two_tone_spec` actually plays (DAC units) |
| base-config spec gain | `qubit_gain` | 1000 | used by `constant_two_tone`, and by `charge_sweep`, `charge_dispersion_quasicw` and `two_tone_charge_dispersion_quasicw` when `gauss` is False; regime-A `qubit_gain` means spec gain, not pi gain |
| drive shape | `gauss` (cfg `Gauss`), `sigma`, `qubit_length` | flat 50 us (`gauss` False) | long weak drive = narrow line; `qubit_length` ignored when `gauss` is True |
| averaging | `reps`, `rounds`, `relax_delay` | 20, 10, 2500 us | |
| peak finding | `min_sep_mhz` | 0.2 MHz | minimum separation for two peaks (doublets) |

Good: after projection onto the principal IQ axis, a baseline near 0 and the qubit as a positive
bump. AutoCoherence's acceptance criterion is a useful number: peak SNR >= 4, where noise is
1.4826 x MAD about the median baseline. A charge-sensitive qubit away from its sweet spot shows a
doublet; the CSTQ03 runner carries a maximum splitting `cd_max_mhz` of 0.682 MHz (independent
calibration, qubit and date not recorded; see [devices/CSTQ03.md](devices/CSTQ03.md#doublet-measurements)).

Why projection and not magnitude ([concepts/iq_conventions.md](concepts/iq_conventions.md)):
Q6 2026-06-02 (device not recorded), the real feature sat in I near 3054 MHz
and `|I+iQ|` picked noise spikes at 3038/3069 MHz; CSTQ03 Q2 2026-09-02 12:03, a broad line near
3753 MHz was flipped into a dip by a whole-trace baseline. Centre the span on the expected line
so the outer 15% on each side is baseline.

If nothing is seen:

1. Check transmission first: no readout, no spectroscopy.
2. Widen `spec_span` (`G.spec(spec_span=...)`).
3. Run `spec_gain_length_sweep`: every `qubit_length` in `sweep_lengths` (CSTQ03: 10 to 100 us in
   10 us steps) times every gain in `sweep_gains` (200 to 5000 in steps of 100). That is 490
   spectra; trim the lists first.
4. CSTQ03 notes (undated): spec gain 750 works for Q5; flat length 9.5 us worked; "10 was the best
   for Q4".

`trans_qubit_spec` repeats spectroscopy `coherence.repetitions` times (1000 in the CSTQ03
session); set that group value deliberately before running it.

Write back: `Qubit.freq`; optionally `Qubit.spec_gain`.

## 4. Amplitude Rabi: pi gain

Page: [amplitude_rabi](experiments/amplitude_rabi.md).
Step: `amplitude_rabi` (AmplitudeRabiFF; AmplitudeRabiFF_N, a software sweep, when
`flattop_length` is set).

| knob | CSTQ03 value | notes |
|---|---|---|
| `max_gain` | 10000 | sweep runs 0..max_gain. Raise it if no oscillation is visible; also compare with the transmission data |
| `number_of_steps` | 101 | |
| `reps`, `rounds`, `relax_delay` | 10, 10, 3000 us | relax >= 3-5 x T1 once T1 is known |
| `Qubit.sigma` | 0.02-0.6 us across Q1-Q6 | shorter sigma needs more gain |

Good: at least about 0.75-1 period inside the sweep (fewer is flagged, bit 4; see the
Analysis section of [amplitude_rabi](experiments/amplitude_rabi.md#analysis)), with the pi point
well inside. CSTQ03 pi gains are 3800-5000 at sigma 0.02-0.6 us. A failed fit
returns a runaway period (flags 2 and 4) and the pi marker disappears off the plot. AutoCoherence's Rabi stage
uses `rabi_max_gain` 12000, 201 steps, and shrinks sigma by 0.70 when it sees more than 3
oscillation peaks.

Write back: `Qubit.gain`, and `Qubit.sigma` if changed. `pi2_gain` defaults to `gain // 2` until
stage 5.

Known: the gain step is `int(max_gain / number_of_steps)`, so 10000/101 gives step 99 and the sweep
ends at 9900; the flat-top path uses `flattop_relax_delay` (default 8000 us) instead of `relax_delay`.

## 5. Single shot and optimisation

Steps (regime B, single-shot window): [single_shot](experiments/single_shot.md),
[readout_optimize](experiments/readout_optimize.md),
[qubit_optimize](experiments/qubit_optimize.md).

| step | knobs (CSTQ03 values) | result |
|---|---|---|
| `single_shot` | `single_shot` group: 1000 shots, relax 6000 us, `number_of_pulses` 1; window `Device.ss_window` 15 us / 0.3 us | g and e blobs, threshold, rotation angle, contrast |
| `readout_optimize` | gain 3000..3600 in 7 points; frequency span 0.1 MHz (centred on `Readout.freq`) in 21 points | best readout gain and frequency |
| `qubit_optimize` | pi gain +/-500 in 21 points; frequency +/-2 MHz in 21 points; `number_of_pulses` 1 | best pi gain and drive frequency |

pi/2: set the gain to half the pi gain and optimise with `number_of_pulses=2` (two pi/2 pulses make
a pi). Write the result to `Qubit.pi2_gain`.

Good: the legacy printout called "Fidelity" is the contrast C = P(g|g) + P(e|e) - 1; the
assignment fidelity is (1 + C)/2. Warning thresholds used by the analysis: contrast below 0.3,
analog SNR below 1, fewer than 500 labelled shots per class. AutoCoherence targets 0.70 (warning
only). CSTQ03 Q2 on 2026-08-04 had analog SNR of about 0.77-1.05 across calibrations (0.91 in
the four-arm diagnostic), mostly below 1; that readout SNR is
what limited the parity analysis, so it is worth spending time here before stage 7.

Readout window: integrate longer for SNR until the window approaches T1. AutoCoherence can scan
it (integration 5-30 us in 6 points, ADC offset 0.2-3 us in 5 points) and adopts the winner.
CSTQ03 notes: Q2 readout length 5 us; single-shot Q1 15 us, Q5 5 us. Per-qubit windows go in
`Readout.window` / `Readout.ss_window`.

Known: `qubit_optimize` centres its frequency scan on the device-file value, not on a frequency
measured earlier in the session.

## 6. Coherence benchmark: T1, T2R, T2E

Run on every new device, before specialised work, and record the numbers in the device record.
Pages: [t1](experiments/t1.md), [t2_ramsey](experiments/t2_ramsey.md),
[t2_echo](experiments/t2_echo.md), [auto_coherence](experiments/auto_coherence.md),
[interleaved_coherence](experiments/interleaved_coherence.md).

| step | group | CSTQ03 session values | notes |
|---|---|---|---|
| `t1` | `coherence` | `t1_step` 5 us x 100 points, reps 20 x rounds 20, relax 3000 us | span should cover several T1 |
| `t2_ramsey` | `coherence` | `t2_step` 0.1 us x 100 points, `freq_shift` 0, `f_virt_mhz` None | 5 virtual fringes over the window by default ([t2_ramsey](experiments/t2_ramsey.md#virtual-detuning)) |
| `t2_echo` | `echo` | `t2_max_us` 20, 121 points, 25 x 25, relax 500 us, `num_pi_pulses` 1 | `num_pi_pulses` must be odd and >= 1 (`ValueError` otherwise; see [t2_echo](experiments/t2_echo.md#refocusing-condition)) |

<!-- lint-keywords: session:coherence session:echo -->
`repetitions` in the `coherence` and `echo` groups repeat the whole measurement (1000 and 3000 in
the CSTQ03 session, meant for long unattended runs). Use 1-3 for a benchmark.

<!-- lint-keywords: session:coherence session:echo -->
Rules of thumb: `relax_delay` >= 3-5 x T1 (CSTQ03 Q2 T1 was about 50 us on 2026-08-04, so 250 us
is 5 x T1); the T1 sweep should reach several T1.

<!-- lint-keywords: recipe:auto_coherence -->
Alternative: `auto_coherence` runs Rabi, readout and single-shot optimisation, then T1, T2 and T2E,
and writes a summary json with every calibrated value. CSTQ03 settings: `skip_sweet_spot_search`
True (use the device frequency and hold the bias), `calibrate_qubit_freq` False, `ss_gain_span_frac`
0.6, `ss_gain_pts` 100, `auto_readout_opt` True, `t1_step` 5 us, `t2_step` 0.1 us, `t2_expts` 401,
`t2e_max_us` 500, and 3 repetitions of each (`t1_repetitions`, `t2_repetitions`,
`t2e_repetitions`).

Outputs: the fitted T1/T2 values are in the png and console only (not in the h5) for `t1`,
`t2_ramsey` and `t2_echo`; the AutoCoherence summary json does hold them. Write `Qubit.t1_us`.

For drift: `interleaved_coherence` cycles undriven single shot -> T1 -> T2R -> T2E under the
same conditions.

## 7. Specialised measurements

Prerequisites for all of them: stages 2-6 done on this qubit, the device file current.

### Charge dispersion and bias point

- [`charge_sweep`](experiments/charge_sweep.md): two-tone spectroscopy at each bias in the `charge` group range
  (`voltage_start`, `voltage_end` exclusive, `voltage_step`, V). Gives the doublet splitting vs
  bias. Its fit of S(V) = cd_max \|cos(pi (V - V0)/P)\| gives `ParityParams.cd_max_mhz` and
  `cd_period_mv` = P, the splitting period ([charge period](concepts/charge_period.md); Qcage Q1:
  1.9 MHz and 6.37 mV). Choose the step well below the period (P/8): the session default
  0.005 V (5 mV) is close to one period and cannot resolve it.
- `charge_transmission_sweep`: resonator transmission at each bias (heatmap plus tracked
  frequency). Returns the bias to the start value on error or Ctrl-C.
- `two_tone_charge_dispersion_quasicw`, `charge_dispersion_quasicw`: quasi-CW telegraph at a
  chosen doublet peak. The parity rate comes from an HMM on the self-calibrated record; at the
  CSTQ03 relax delays there are under 3 samples per 2.5 ms dwell and the run warns.
- `charge_dispersion_ramsey`: needs tuned pi and pi/2, and a frequency at a charge-dispersion
  extremum. It currently fails with `KeyError: 'df'` on the CSTQ03 parameter set.
- Bias: record the chosen point in `Qubit.bias_v`. CSTQ03 note: 0.0059 V gave good T2R.

### Modified Ramsey (charge-parity rate)

Before the first record ([experiments/modified_ramsey.md](experiments/modified_ramsey.md)):

1. Measure the doublet independently and set `ParityParams.df_mhz` and `f_upper_mhz` (the upper
   branch, not the centre). The step does not search for it and never moves the bias.
2. Check df against sigma: df < 1/(8 sigma) without echo, 1/(16 sigma) with echo (sigma 0.1 us:
   1.25 MHz; 0.22 us: 0.57 MHz). Pick tau = k/(2 df) with odd k. The echo_null control needs
   tau > 8 sigma to be feasible, and it is a null only for pulses short against 1/df
   ([experiments/modified_ramsey.md](experiments/modified_ramsey.md#echo-is-a-null-only-for-short-pulses)):
   choose sigma and k so that the `echo_null` variant from `build_control_variants` has
   `mr_null_control_valid` True. See the CSTQ03 df = 2.7 MHz example in
   [devices/CSTQ03.md](devices/CSTQ03.md#modified-ramsey-at-df--27-mhz-timing-choice) (at sigma
   0.1 us the echo is infeasible at k = 3 and not a null at k = 5; at sigma 0.04 us, k = 3 it is
   a valid null).
3. Validate active reset with [`active_reset_verify`](experiments/active_reset_verify.md). Working reset: prep `|e>` with reset ON gives
   P(g) >= 0.9 x P(g) of prep `|g>` with reset ON, and recovery P(g | e, ON) - P(g | e, OFF) >= 0.3,
   flat across repeated reads. `reset_readout_relax_delay` >= about 6/kappa with kappa the
   angular linewidth, i.e. 6/(2 pi x kappa_tot/2pi) using the kappa_tot/2pi the transmission fit
   prints (0.19 MHz -> 5 us; 5 us on TATQ01/BFE; CSTQ03 kappa unmeasured).
4. Set `mr_relax_delay` to about 5 x T1 without active reset. The CSTQ03 Q2 2026-08-04 diagnostic
   showed incomplete inter-shot reset faking a kHz parity rate at relax 0.
5. Take many dwells (CSTQ03: 100k shots at 250 us relax, about 10 500 dwells), keep
   `hmm_min_emission_snr` at 0.7, and interleave the `flip_final_pi2` and `echo_null` controls.
   Good: flip preserves the telegraph and inverts occupancy, echo suppresses it (only decisive when
   the echo is a valid null, `mr_null_control_valid` True; otherwise it is reported as "not a null
   at these settings" and excluded), and HMM, ACF and PSD rates agree within 3x.

`modified_ramsey_control` repeats the measurement at the charge sweet spot as a null: the same
sequence and analysis, taken from the `R.modified_ramsey` Step passed as `ramsey=` (pass the
same Step the record used), so a valid null reads
`identifiable = False`, r(1) near 0 and a lag-covariance ratio to the MR record near 0 (its ACF
amplitude is NaN: there is nothing to fit).

### Zero-span parity

`zero_span_parity` ([experiments/zero_span_parity.md](experiments/zero_span_parity.md)): strobe
mode (one sample per rep) or decimated mode (continuous capture). Run the modulation check first:
it is the pipeline-sanity gate. Hard limits are checked at construction (sample period >= ADC
offset + read length + 1 us; at most 65535 cycles per period or capture; reps per chunk <= 2e7, a
memory cap, since the averages buffer is streamed; decimated samples <= 1024).

### Undriven single shot

`undriven_single_shot` ([experiments/undriven_single_shot.md](experiments/undriven_single_shot.md)):
no qubit pulse; looks for a second IQ blob and its switching in time. Parity dwells are a few ms,
so `relax_delay` 3000 us barely samples them; CSTQ03 runs 300 us and 1 000 000 shots. Set
`average_shots` on the plateau of the rate-vs-averaging panel.
