# Readiness of the measurement code, 2026-12-24

For the experimenter who decides on the merge of `task/audit-20261221-rfsoc` into `bfc_code` and then runs the new
measurements. Written while the refrigerator was warm. Nothing here has touched hardware: every number for a new
measurement is simulated, on an emulator of the board's processor.

State of this page: **merge on hold, 2026-12-25.** The tables below were written for code `7babdafb`. A second audit (seven fresh agents, model Fable) then
found faults in it; the code is now at `646d577a`. Read section 0 first: where it disagrees with a table below, section 0 is right. Not merged and not pushed.

## 0. After the second audit

**Before the merge, two runs are missing on `646d577a`:** the golden (both drivers) and the full test suite. `6669d848` changes an existing step
(`undriven_readout_optimize`), so the golden of `ae46be0a` does not cover it. The tests of every changed step passed one by one. The audit found no reason against the
fast-forward itself. If both runs pass, the verdict of section 1 (safe to merge) stands.

Fixed, one commit each. "Auditor" numbers were reproduced here before the fix:

| Commit | What was wrong | Now |
|---|---|---|
| `6669d848` | charge park: a slow excited state was still taken for parity at long T1 | follows the slow signal that changes with the bias: 5 of 288 simulated sweeps poor, 131 to 148 with the older rules. Replaces the 72-sweep table in section 1. Not run on recorded sweeps |
| `3f36b5a3`, `ec3407d3`, `e0f90782` | drift: 1/f noise taken for a random walk; jitter of a meter left out | both counted; give `read_log` the zero of the meter |
| `6557c745`, `383058f6` | output noise and drift against old limits | height noise judged to 10 MHz; the limits of gates-2q at 3ff9c9d: 0.018 % fast, 0.028 % slow |
| `77b5bead` | RB: an error that differs from shot to shot looked smaller and coherent | averaged over shots; errors about a sixth larger |
| `a045f442` | recovery: a 5 % disturbance gave a false recovery in 7 of 18 | 0 of 40 |
| `3f9693c9` | two qubits: common switches 150 us apart were called glitches | reported as `later_hz` |
| `da34d0e8` | hidden share: a hidden parity with a rate of its own was called a level; failed checks passed silently | verdict `third` with both readings; a warning |
| `4c331959` | `ef_calibration` said ok on a 1-2 line split by parity; at 30 MHz the anharmonicity was 15 MHz off | fails below 70 % moved, warns below 85 % |
| `b2d105f0` | level populations refused right data when level 3 reads like 0 or 1 | 0 of 31 refused |
| `b6bc574c` | line response called a chain with a 3 us tail good | no verdict |
| `646d577a` and the one before | photon step against a fixed 180 per s; noise with another corner taken for photons; wrong sign of 2chi with one tone frequency | against 7e-4 photons; refused; refused |

**Out of date below:**

- Section 1: "No commit of this branch touches tests/regression" holds only for `8bfab626..646d577a`; six audit commits do (9c4382e9, 819d8db7, 7fc38999, a4529943, 6c1591c3, 991a2339).
- Section 1.1: `R.modified_ramsey_control` and `run_modified_ramsey` keep their limit of 1.0 while the ratio scale fell to 0.70, so they accept 1.4 times more detuning than before.
- Row 1: the next coherence mask carries both variables and does not wait. 2chi comes first (it sets the coupler), then the photon number decides about the wiring at 7e-4.
- Row 3: marks 0.018 % (fast) and 0.028 % (slow), 0.005 % and 0.017 % for pairs 240 MHz apart; the study asks to resolve 0.003 %. White noise below -147 dBc/Hz. A loop sees only noise that multiplies the level.
- Row 6: **the repeat at half the readout power is required for both readouts.** 0.15 to 0.25 % of excitation per window passes every test and moves p1 = 0.2 % out of its interval.
- Row 8: `third` is a new verdict; the false-alarm rate holds for white noise only, look for 60 Hz lines first.
- Row 9: the limit holds for recovery times between one read and the read span; a "pulse" verdict can also be a population of level 1.
- Row 10: "0.02 % in 1 h" is one standard error; seen needs 0.06 %.
- Bench sheet: measure the delay of a long cable (100 m is about 0.39 us, not 0.5). A part below 5 ns in the first line-response file can be the converter: that is no fault of the loop.
- Cooldown sheet, day 2 row 1: the guess of the anharmonicity must be within 30 MHz, not 40. Day 3 row 7 writes about 11.5 GB.
- `output_noise.md` still quotes the older flux numbers in places (4.5 nPhi0 per root Hz, 150 dB Hz; now 6 and 147) and a height limit for the full band instead of 10 MHz.

**Still weak:** everything new is simulated only. The errors of kappa and 2chi in `photon_dephasing` are up to 1.3 times too small. The photon number takes kappa and 2chi as exact. A floor of the
population series can be a wrong thermometer. The fixes of this section were checked by their author and by the auditors' simulators, not by another fresh reader.

## 1. Can the audit branch be merged?

**Yes, together with the fixes on this branch.** Two agents that had not seen the audit's reasoning reviewed `0fb92799` and everything
after it: one the analysis commits, one the hardware and configuration commits. Neither found a reason to hold the merge.
They found seven things worth fixing. All are fixed here, in separate commits:

| Commit | What was wrong |
|---|---|
| `99b010c9` | The charge park could settle at a parity node when the qubit's T1 is above about 0.45 ms. **The only one that picks a wrong operating point without a message. Reduced, not removed, see below** |
| `23bbc173` | The optimizer advised more `confirm_shots`, but its rate fit never used more than 400k of them |
| `4a620f70` | Two confirmation records with rates of 100 and 600 Hz counted as "same rate" |
| `7e30490e` | A slow shot period (above 250 us) could be reported as a thermal excited state |
| `62640940` | A zero-span separator typed in by hand got the gain and phase of the cache file |
| `09b1f82b` | An error message of `ramp_current` did not say how to recover |
| `c1fbae26`, `e3e67d47` | 14 tests looked for files on the lab share |

`bfc_code` (`a3370102`) is an ancestor of both branches, so either merge is a fast-forward. `bfc_code..8bfab626` is the audit alone (43 commits).
The branch `task/readiness-20261224` is the audit, these fixes and the new measurements. **Merge this branch, not the audit alone.** The new measurements
are separate commits. They add steps and change no existing one. Two of them touch shared files: `d93540fa` lets a session run without a charge
source (with an address set, the source is opened and ramped by the same calls in the same order), and `f6abee0e` adds to `cw_tones.py`.

**One fix reduces its fault but does not remove it.** The charge park (`99b010c9`) tells parity from a thermal excited state by how slowly the state changes, and
that stops working at long T1. Of 72 simulated sweeps with 3 to 6 % excited state, this many were parked at a poor bias:

| T1 | audit alone | with the fix |
|---|---|---|
| 0.18 ms | 15 | 8 |
| 0.3 ms | 12 | 5 |
| 0.5 ms | 27 | 14 |
| 0.8 ms | 27 | 26 |

**On a qubit with T1 above 0.4 ms check every parked bias with the parity proof.**

The one check that could not be done: the new parking rule (`99b010c9`) was tested on 850 simulated sweeps, not on the 29 recorded ones, because they
are on V:. Before the next cooldown, run the park on them (`best_charge_bias` in `qicklab/experiments/undriven_single_shot.py`) and compare with the old choice.
Sweeps in which no bias reaches a slow fraction of 0.35, such as nucell Q1 on 17 to 19 November, are parked as before.

**Golden regression.** Passed with both drivers on `ae46be0a`, and before that on `99b010c9`, `0f8041be` and `1f15142b`. It was not run on the tip: in the
package only `hidden_share` changed after `ae46be0a` (two files), and no golden label plays that step. No commit of this branch touches `tests/regression`.

**Other tests.** On `08c610c8`: 2729 tests passed in two processes (28 min). One commit followed, `7babdafb`, again only in `hidden_share`. On it I ran the 25
tests of that step, 458 tests of the registry, generated docs, layering, imports, agent docs, recipes and session runner, the strict build of the website, compileall and ruff:
all passed. The full suite was not repeated on it. The 13 calls of the run sheet in section 4 run through as a dry run
on the fake board, with fewer shots and with gate times that the drive of the nucell device file allows.

### 1.1 What is different the day after the merge

Nothing changes in the pulses of any existing step, with two exceptions (first two rows). Saved arrays keep their names and shapes; some values change.

| You will notice | Where | Why |
|---|---|---|
| The `tau_offset` control plays a slightly different delay (2.309 to 2.316 us in one example), and fewer or other controls count as valid nulls | symmetric modified Ramsey | Its prediction assumed a Gaussian 1.41 times too wide |
| A zero-span run with its own readout gain or phase (`drive={"pulse_gain": ..., "res_phase": ...}`) now plays them in the calibration of its separator too. Without `drive` nothing changes | zero-span parity | The record was projected with a separator taken at another gain (`b4f94ffe`) |
| The saved `drive_bandwidth_ratio` is 0.70 of the old value. `R.modified_ramsey` refuses the same settings as before (limit 1.0). A runner with its own `max_drive_bandwidth_ratio` now admits 1.42 times more detuning; the archived runner has 1.4 | modified Ramsey | same |
| One blob reads separation 0 (it read about 1.5). Uneven blobs get other weights, labels and rates. Blob fits of long records take seconds instead of most of a minute | undriven single shot, live rate, optimizer, zero-span histograms | Fits now run to convergence |
| The charge park stays where it is when no bias shows two blobs, and prefers slow (parity-like) splitting | `charge_park_every`, optimizer | A one-blob sweep parked at random |
| The readout optimizer takes a few minutes longer, compares switching rates, and more often prints no device-file line | `undriven_readout_optimize` | A readout that changes the rate must not be recommended |
| With `yoko_fixed=True` no step moves the bias. With it off nothing changes | every step | It held only in some steps |
| `pr_period` says "not periodic" more often | parity proof | A drift or a step passed as a 2e period |
| Fewer doublets in T2* of noisy traces | Ramsey | Fit started at one peak only |
| The live switching rate reads up to 5 % low at 318 us per shot (it was 15 to 30 %) | live monitor | Calibration fit had not converged |
| The evidence report of a zero-span run is `<record>_EVIDENCE.md`, one per run (it was `EVIDENCE.md`, overwritten by the next) | zero-span parity | |
| A cached zero-span separator is refused when probe frequency, gain or phase differ from the run's | zero-span parity | It was used silently |
| `auto_coherence` keeps `f_ge` when it finds no line, and its spectra carry the bias they were taken at | auto coherence | |
| New errors instead of a silent wrong state: a single-shot group that names another drive qubit; `ramp_current` when the TWPA bias did not land; `gain_compare` when the pump stays on; `attenuator.py` and `rfsoc.py` started without an argument | | |
| New warning: `mr_relax_delay` below 0.5 us without active reset starts the first pulse late | modified Ramsey | |

Two sentences in section 4 of the audit's report are not right: "every tProc program is unchanged" (the first two rows above) and "file names are
unchanged" (the evidence report).

Old data: rates, weights and "one blob" verdicts of earlier undriven records with a minority below 0.3 should be refitted before they are reused. The audit
lists such questions in its section 7.

### 1.2 Listed, not fixed

- An exception after the bias ramp in `build_context` leaves the charge source open. It needs a hand-written group without `span`.
- `undriven_readout_optimize` saves its voltage as NaN when the bias is held (`current_voltage` in the config is right), and
  `modified_ramsey_control` held away from a sweet spot never runs its null.
- `fit_parity_period` can return a third or a quarter of the true period with only 8 to 10 bias steps per period. The runners' 0.5 mV grid is finer than that.
- Telling parity from a thermal excited state by the 500 us lag stops working at T1 of about 0.5 ms (table above).
- Ctrl-C during the optimizer's closing fit loses the confirmation values. The raw shots survive with `save_shots`.
- From the audit, for you to decide: is 1.3 the right limit for a changed rate; how to treat an inverted occupation; SynthHD channel 1; the placeholders `f_ge=3754.5, df=1`
  in the Qcage runner.

## 2. What the studies ask to have measured

Sources, read on 2026-12-24 and again at 22:40 because they were still changing: next-qubit `coherence` (commit 191a964), `gates-1q` (51330b0),
`gates-2q` (d6b75f3, provisional), next-detector (c5962d5) and the knowledge base's `open-questions.md` (e226464). The last
two were read through a filter that masks numbers next to the two blind chips.

### 2.1 Where the reports do not support the expected order

- **Phase noise decides the qubit frequency only in part.** The one-qubit report leaves it open between 1.45 and 2.4 GHz. Noise that stays flat above
  20 MHz would favor the low end, but whether the quality factor falls toward 2 GHz matters more. The report puts this measurement second, for what
  it says about a 1e-6 gate.
- **10 kHz to 50 MHz is too narrow.** The report asks for 10 kHz to 260 MHz. Noise near the anharmonicity, 90 to 200 MHz from
  the carrier, drives leakage.
- **The first measurement of the one-qubit report is the tune-up with randomized benchmarking**, on any transmon with T1 above about
  50 us. It decides whether the main route works.
- **Baseband drift does decide the coupler, and it is the first thing to measure for the two-qubit study:** it needs no chip and has to be known before the
  mask. The simple symmetric coupler leads as long as the pulse height holds to 0.04 or 0.05 % rms between calibrations. Above that the asymmetric one is better. That
  limit holds for two qubits 120 MHz apart; for 60 and 240 MHz it is about 0.02 and 0.01 %. The report changed its mind on this three times today.
- **At radio frequency the drift decides much less**: only how often a gate is retuned.
- **Missing from the expected list:** the noise spectrum of the qubits under CPMG and XY sequences. The coherence report asks for it in
  its first step, with 2chi and the photon number.
- The three parity measurements are supported as expected.

### 2.2 From measurement to decision

Ranked by the decision the result would change, then by time and needs. "Step" is the entry of a PLAN. **Status** is the same for all of them:
built, tested on the emulated board with simulated devices, never run on a board. `chi_shift` is an old step. Times are for one qubit and one
setting, shots included, program loading not (unknown, see section 5). Every row needs your go-ahead for the instrument; the last column lists what comes
on top. **Blind**: on a chip with a pending blind comparison, register the measurement before the comparison or run it after. That holds for both chips
of the next cooldown.

| # | Measurement | Decision it changes | Step | Status | Time, precision (simulated) | Wiring, instrument | Order and approval |
|---|---|---|---|---|---|---|---|
| 1 | Photon step of the noise spectrum, 2chi, linewidth | Next coherence mask: geometric mean of the step over about eight qubits below 180 per s, go to a lower E_C; above it fewer photons (2chi below 0.17 MHz) or a weaker coupler | `chi_shift`, [`photon_dephasing`](../experiments/photon_dephasing.md), [`noise_spectrum`](../experiments/noise_spectrum.md) with `rabi_freqs` | built, simulated only (`chi_shift`: in use) | 2chi to 3 kHz in 6 min. Step at T1 1 ms with "full": 19 to 25 per s in 40 min, 12 to 15 in 160 min; at T1 100 us 50 to 80. A true 250 per s is called "above 180" in 29 of 40 records of 40 min, a true 90 "below" in all. **Only "full" may enter the mean** | readout and drive | Blind. Wants eight 90 MHz qubits, so other chips than the next two; a parity detector does not answer it |
| 2 | Tune-up, then RB, leakage RB and purity RB against gate time and idle time | Whether 20 to 26 ns gates work with our electronics, and what limits them | `ef_calibration`, [`gate_tuneup`](../experiments/gate_tuneup.md), [`clifford_rb`](../experiments/clifford_rb.md) | built, simulated only | 3.5 min per gate time at T1 100 us: error within 1 % of the best this pulse can do (worst 2 %) at -200 MHz anharmonicity; at -100 MHz 1 % (worst 5 %) at 20.9 ns, 4 % (8 %) at 16.3 ns. RB at 1e-4: 1.1 % in 5 min; at 1e-5: 2.0 % in 47 min. A gate at 1e-2 reads right to 25 %. **No leakage number unless state 2 was prepared, and a wrong one if the anharmonicity is off by more than 3 MHz** (`ef_calibration` first) | readout and drive. From the pi pulses in the device files, a 20.9 ns gate fits all six Qcage qubits with 5 to 19 dB to spare and one of six nucell qubits; the other five lack 2 to 31 dB. Not between 3.2 and 3.8 GHz (image) | Blind. T1 above about 50 us |
| 3 | Baseband output: height over 24 h, noise 1 Hz to 1 GHz | **Which coupler goes on the first two-qubit mask:** the symmetric one if the height holds to 0.04 % rms (0.02 or 0.01 % for qubits 60 or 240 MHz apart) and its noise to 0.02 % rms, else the asymmetric one | [`output_drift`](../experiments/output_drift.md), [`output_hold`](../experiments/cw_tones.md#output_hold), bench steps `*_baseband` | built, simulated only; `output_hold` and the log analysis not reviewed | drift: 24 h, 0.0014 % rms if a point scatters by 0.001 %. Noise: minutes, below 0.0045 % rms from 60 Hz to 110 MHz; white part against -150 dBc/Hz | loop with a tone at 50 MHz: shows a drift of one output against the others and **can only rule the symmetric coupler out**. To rule it in: **held level on a DC-coupled output, 6.5-digit voltmeter on its 1 V range**; its noise below 10 MHz: FFT analyzer | Bench, now. Two nights: loop, then voltmeter |
| 4 | Step response, compression, phase shift of the drive chain | Predistortion or not; how much amplitude a gate may use | [`line_response`](../experiments/line_response.md) | built, simulated only | seconds; -68 dB or better 5 to 50 ns after the pulse, 0.001 dB, 0.007 degree | cable loop to our own ADC; with an amplifier in the chain a third file | Bench, now |
| 5 | Phase noise 10 kHz to 260 MHz, noise density, spurs | Whether a 1e-6 gate is possible at all with this converter | [`output_noise`](../experiments/output_noise.md), `hold_tone` for the analyzer | built, simulated only | minutes. A clean output gives an error per gate of at most 4e-7 with 64 records, 2.4e-7 with 256 (95 %, 13 ns gate). One readout alone cannot show 1e-6 | loop with splitter and band-pass for 1 to 200 MHz, delay measured. **10 kHz to 1 MHz: phase-noise analyzer with its own reference** | Bench, now |
| 6 | Populations of 0, 1, 2; rate 1 to 2; temperature series; after bursts | Shield and clamping before the next chip; the heating term of the gate budget | [`level_populations`](../experiments/level_populations.md) | built, simulated only | 10 min: p1 to 0.0003, p2 to 0.0001 (0.0004 if state 2 reads like 1); p2 absent: below 4e-5 (9e-4). **If state 2 reads like 1, a readout that excites the qubit looks like population:** compare two readout powers | readout and drive; thermometer reading typed in | Blind. Changing the temperature is a separate approval; TWPA only below 100 mK |
| 7 | Amplitude drift at radio frequency over a day | How often a gate must be retuned (0.1 % costs 1e-6. Published: 0.07 % in 16 h for a QICK board, 0.15 to 0.45 % in 24 h for another controller) | `output_drift` | built, simulated only | 0.0014 % rms in 1 h or 24 h, if a point scatters by 0.001 % | loop, two other outputs as references, baluns that pass 2 GHz. **Drift common to all outputs: power meter** | Bench, now, the third night |
| 8 | Share of parity switches hidden in a short read | Read power and length of the detector | [`hidden_share`](../experiments/hidden_share.md) | built, simulated only | 1 min per setting: 0.01 in the share. Absent: 95 % limits in 14 s of 0.18, 0.055 and 0.011 (medians) for a hidden state 0.25, 0.5 and 1 sigma from its blob; at slow or unequal rates up to 0.8, 0.36 and 0.12. **In 5 of 40 records of 14 s with a clear hidden state two shares fitted alike: no number then** | readout | Blind |
| 9 | Recovery of the switching rate after a timed pulse | Read spacing (below 1/a). The detector report expects no change of layout | [`parity_recovery`](../experiments/parity_recovery.md) | built, simulated only | 68 s: 2 to 10 % at a = 6e4 per s; absent: below 0.08 extra switches in 20 s, 0.02 in 5 min. Switches during the pulse are counted separately | readout; strong pulse on the readout line | Blind. Approve the pulse power |
| 10 | Two qubits read in turn | How many qubits must agree; whether false episodes are common | [`two_qubit_parity`](../experiments/two_qubit_parity.md) | built, simulated only | common switches: to 0.02 % of all in 1 h. Common episodes below 0.6 %: one night, **only if both qubits switch about once per second.** At 200 per second the search misses most bursts of 10 switches, and no run time answers the question. The step prints after its first record which burst lengths it can see | **readout 1 cabled**: splitter behind the last amplifier | Blind. Cabling |

The hourly loop of the coherence study (all qubits in turn for 24 h) needs no new code. It follows a step that a `"full"` record of the same cooldown has
established: with two Rabi frequencies the step cannot be told from heating by the drive, which made a true 250 per s read "below" in the simulation. Linewidth
and 2chi differ from qubit to qubit, so give each its own step:

```python
import dataclasses, time
from qicklab.core.session import run
from qicklab.runs import recipes as R
from runners.CSTQ03_qcage_fab2026_09_session import SESSION          # the runner of your chip
MODES = {1: (0.21, 0.10), 2: (0.20, 0.11)}              # qubit: linewidth, 2chi in MHz, from chi_shift
t0 = time.time()
for hour in range(24):
    for q, (kappa, chi2) in MODES.items():
        step = R.noise_spectrum(rabi_freqs="hourly", kappa_mhz=kappa, chi2_mhz=chi2, dispersion_mhz=0.04,
                                max_time=2000, relax_delay=5000)
        run(dataclasses.replace(SESSION, qubit_readout=q, qubit_pulse=q), [step])
    time.sleep(max(0, t0 + 3600 * (hour + 1) - time.time()))
```

At T1 1 ms a record of 2000 shots takes 6 min per qubit. Each holds T1, echo and both Rabi frequencies.

### 2.3 Named in the reports, not built

| Measurement | Would change | Why there is no code |
|---|---|---|
| Coupler population and T1 (gates-2q, ranked first there) | single or double coupler; whether every route needs a reset | needs a chip with a tunable coupler; the reports name none. The swap needs a flux pulse and its predistortion on a real line, so code now would be a guess. **A first number is possible without it:** `t1` and `level_populations` on a flux-tunable transmon of the same process at its idle flux, if there is a sample and a flux bias |
| Q and dephasing of data qubits with and without a coupler | the totals of all two-qubit routes | the chip is missing. `t1`, `t2_echo` and `noise_spectrum` measure it |
| Junction-energy and junction-ratio spread, second harmonic of the junctions | frequency plan; whether the asymmetric coupler can be designed. Wanted before the mask, like row 3 | probe station; the harmonic needs a cold flux-tunable transmon of the same process |
| Predistorted pulses in the gate | coherent error by 3 to 7 dB in two papers | `line_response` prints the correction in the study's form. Applying it is worth code only if the bench or the idle-time scan shows a tail |
| Gate-time scan on a low-E_C and a high-E_C transmon | whether control errors scale with gate time times anharmonicity | the same steps on two qubits |
| Amplified leakage: one pi/2 pulse repeated 100 to 300 times, the phase between them scanned, then state 2 | whether half of the leakage at 48 ns comes from the pulse or from heating | **the next one worth building.** New in the report since 15:06, and its formula for this pulse is not derived yet. `gate_sequence.play_sequences` can play it: a list of gates that differ in `vz_deg`. Until then leakage RB against gate time and idle time answers the question more slowly |
| T1 against frequency within 25 MHz of the 0-1 and the 1-2 line (Stark shift) | whether heating follows the loss at the 1-2 line | needs a calibrated Stark tone next to a T1. Second candidate |
| Images of the converter output, noise in its low-noise and high-linearity modes | output mode, low-pass filter | spectrum analyzer; `output_noise` sees only 260 MHz around the carrier. The converter modes are not reachable from this package. **A qubit below 3.44 GHz must be driven in zone 1 (`qubit_nqz=1`, the default): zone 2 would add about 1e-5 per gate, says the report** |
| Reflection of every unused line, carrier and gap dimensions, lid cavity width | loss at 2 GHz; package modes | network analyzer and ruler, refrigerator open: **can be done now** |
| Ta/Al contact, film gaps, contact test structure | number of Ta and Al sites | witness pieces, other cryostat |
| Common hits in the two halves of the next detector chip | all Ta, all Al, or stop | cooldown after the next |
| Muon tag | nothing in the next cooldown (excluded by the report) | the trigger output of `undriven_single_shot` exists, untested |
| TWPA pump on and off in 10 min blocks (open questions, 2 h) | whether the pump adds to the switching rate | two existing tools by hand: `twpa.set_pump`, `R.undriven_single_shot`. Worth a step if the first pair of blocks differs |
| Directional flips per read (1 h, any parity detector before production) | whether reads bias the parity | done on the last chip with a campaign script outside this package. Next candidate for a step; `hidden_share` against gain and `parity_recovery` with a longer `read_period` show the size of the effect |
| Spin lock at 10 to 36 MHz, drive in zone 1 against zone 2 | origin of the relaxation excess (partly answered on 28 November: it depends on the drive path on two qubits) | `noise_spectrum(rabi_freqs=[10, 20, 36])` with an in-run Rabi calibration, if the drive reaches it; the zone is `qubit_nqz` |
| Class-heralded 1-2 spectroscopy, sideband thermometry, Stark photon number with offset-charge control, onset gain against gate phase, resonator scan per parity | single open questions about the last chips | each needs the same sample cooled again, or decides nothing for the next mask |
| Helium fill, gate-line filter, temperature above 95 mK | origin of bursts and pickup | hardware changes. The last is excluded with this TWPA |

The tune-up adjusts drive frequency, amplitude, derivative weight and a phase after each pulse together. The phase does the work of the detuning inside the
pulse, which the one-qubit study tunes: both remove the same error, and the effect of the phase is known exactly. A version with the detuning as well did not converge.

I stopped after row 10 because every measurement left either lacks its chip, is not an RFSoC measurement, or can be done with existing steps.

### 2.4 Limits of the present firmware

| Limit | What it costs | What lifts it |
|---|---|---|
| Program memory: 8192 words (public tProc v1 source; the fake board says 65536, which is wrong). New steps check it before they start | RB up to about 3480 Cliffords, where the protocol wants 4500 at 1e-4 and 45000 at 1e-5; 440 reads per arm after a pulse | tProc v2, or circuits played from tables in data memory |
| One pulse lasts at most 65535 generator cycles, 152 us | spin locks and heating bursts are joined from pieces without a gap (bursts tried to 30 ms on the emulator); quasiparticle pulse 152 us | nothing needed |
| Pulse starts on a 2.33 ns grid | gate times 20.9, 23.3, 25.6 ns and so on | envelopes with a fractional shift |
| Shaped pulses reach half the amplitude of a constant tone | 6 dB less for short gates | constant or flat-top pulses with joined edges |
| Decimated record 1024 samples (3.3 us), accumulated buffer 16384 reads | gap in the noise spectrum between 250 kHz and 0.9 MHz; 0.66 s between two transfers at 40 us per read | longer buffers or the DDR4 buffer |
| One downconversion frequency per readout and program, two readouts | two parity qubits at most, and both ADC inputs | tProc-controlled or multiplexed readouts (qick has drivers) |
| Both readouts in one ADC tile (packaged firmware) | clock noise of that tile stays in the loop result | readouts in two tiles |
| Baluns on inputs and outputs | a held level cannot be measured in the loop | DC-coupled output and a voltmeter |
| Outputs: resonator 0, qubit 1, flux 2, 4, 5, 6 | the quasiparticle pulse shares the resonator output, so reads start 0.5 us after it | a second output with a combiner |

## 3. Run sheet: a day on the bench

No refrigerator, no charge source, no TWPA. **The outputs named in `runners/bench.py` must go into the loop, not into the refrigerator.**

Parts:

- For 2 GHz: a balun or connectorized output on output 1 and one on each readout (3 to 4 in all, passing 2 GHz), a band-pass filter about 0.5 GHz wide around each
  carrier you want (with one filter at 2 GHz measure 2 GHz only), a 2-way splitter.
- For 50 MHz: baluns for 10 MHz to 1 GHz on outputs 2, 5 and 6 and on both readouts, a splitter and a 3-way combiner that pass 50 MHz. No band-pass filter.
- Two 10 dB pads, 20 dB, some 1 to 6 dB pads; equal short cables; 10 m and 100 m of cable.
- Instruments: network analyzer for the loop delay; phase-noise analyzer; 6.5-digit voltmeter with a log; low-frequency FFT analyzer; power meter. For
  the two voltage measurements an output of the board that is **DC-coupled**.

| Time | Do | Look at |
|---|---|---|
| before | merge; `python -m runners.bench --data <folder> --dry-run`; `python -m pytest tests/test_bench_session.py` | all steps "ok" |
| 0:00 | `python -m qicklab.hardware.rfsoc --connect` and keep the printout | section 5, first table: generator type, program memory, readouts, tiles, outputs. Stop if the program memory or the generator type differs |
| 0:20 | output 1, balun, 10 dB, cable below 0.3 m, 10 dB, balun, readout 0. `--step line` | the printed ADC noise near -150 dBFS/Hz: if not, every dBFS number is off by the difference. Then the ADC level, -12 to -4 dBFS. No tail or echo in the short cable. If there is one, fix the loop first |
| 0:40 | put filters, attenuators and cables of the drive line in, change the last attenuator by 6 to 10 dB, `--step line --reference <h5>`. With an amplifier in the line take three files ([how](../experiments/line_response.md#how-to-run)) | verdict line for the chain; the correction if a tail is found |
| 1:00 | the short cable again | same result as at 0:20 |
| 1:15 | splitter behind the band-pass filter, equal cables to readouts 0 and 1, 20 dB first. **Measure the delay of this loop (filter and splitter included) on the network analyzer and write it into `CABLE_DELAY_US`**, 0.0045 to 0.006 is likely. `--step noise` | ADC level -8 to -3 dBFS; the headline, an upper limit at a qubit; the offsets that decide it; lines |
| 2:00 | splitter input terminated, the same step. It ends with "no usable tone": that is right | only the line "noise with the tone off", and the part common to both readouts from the snippet in [output_noise](../experiments/output_noise.md#how-to-run), step 6 |
| 2:15 | 10 m, then 100 m of cable: `--step noise_long_cable`, with its `cable_delay_us` at 0.05 and 0.5. 100 m loses about 20 dB at 2 GHz: take attenuators out until -8 to -3 dBFS | only the offsets it settles, 3 to 17 MHz and 0.3 to 1.7 MHz. Its headline is no result |
| 3:00 | phase-noise analyzer on output 1: `--step hold_tone --mhz 1500`, then 2000 and 2350. 10 kHz to 30 MHz, **own reference, not locked to the board**. Save as CSV | merge with `phase_noise.analyze(..., analyzer=...)`, no board needed. Limit -141 dBc/Hz for 1e-6 and -131 for 1e-5 at 13 ns |
| 4:00 | output 2 with the 50 MHz parts: `--step noise_baseband`, `noise_baseband_slow`, then `level_baseband` | "RMS OF THE HEIGHT" against 0.02 % |
| 5:00 | outputs **2**, 5 and 6 into the combiner, attenuator after it, one readout, no band-pass. Cover the cables. `--step drift_hour_baseband` | scatter of a point below 0.007 % for a limit of 0.01 % rms, below 0.028 % for 0.04 %; each output -10 to -6 dBFS |
| 6:00 to next day | the same wiring, `--step drift_day_baseband` | rms change relative to the reference against 0.01, 0.02 and 0.04 %, and the line of the output **by itself**. The `control` pair shows the floor of the loop |
| second night | **the one that settles the coupler:** DC-coupled output with a load, `--step hold_level_baseband`, voltmeter on its 1 V range, one reading per minute into a CSV, then `drift.analyze_log("<csv>")`. By day the FFT analyzer on the same level | rms change against 0.02 and 0.04 %. A 34401A is good for 0.004 % of 0.3 V over 24 h on the 1 V range, 0.015 % on the 10 V range |
| third night | outputs 1, 5 and 6 with baluns for 2 GHz: `--step drift_hour`, then `drift_day`; or `hold_tone` with a power meter | 0.1 % |

If only two hours are free: the two `line` runs, one `noise` run, and `drift_hour_baseband` followed by `drift_day_baseband` left running overnight.

**The loop can rule the symmetric coupler out, not in.** Outputs that drift together, with a shared reference voltage or temperature, look steady
in a ratio. Only the voltmeter sees that. One output at a time, so it takes a night of its own.

## 4. Run sheet: the first days of a cooldown

**Both chips of the next cooldown have blind predictions.** So none of the three tables below may be started on them as it stands. What is measured
first there, and that includes T1, 2chi, frequencies and undriven records, is set by the protocol registered for the comparison. I do not
know what was predicted (blinded), so the rule here is the strict one: *every* step waits until the comparison is done, or
until that measurement is registered. The tables are for any other chip, or for these two after the comparison.

Before closing the refrigerator: cable readout 1 behind the last amplifier if row 10 is wanted, and calibrate everything
with the splitter in place, because it changes levels by 3 dB.

**Drive attenuation.** Short gates want a strong drive line, the spin lock a weak one (0.1 MHz needs a gain of at least 20, or the step refuses).
Both fit if the 20.9 ns pi/2 pulse needs a gain between about 9000 and 32000. With the pi pulses in the device files that holds for nucell Q6 (and for Qcage Q3, but
see below). The other Qcage qubits need 2 to 8 dB more attenuation for the spin lock, the other nucell qubits 2 to 31 dB less for the gate. A step
attenuator at room temperature covers most of this. Changing it means a new pi pulse.

**Image of the drive.** The converter makes a second tone at 6881.28 MHz minus the drive frequency. The one-qubit study calls drive frequencies of
3.2 to 3.8 GHz unusable without a filter. For Qcage Q3 the image lies 6 MHz from the qubit: no short gates on it. Qcage Q1 and nucell Q2 are
in that range too.

**The times hold for the `shots` and T1 = 100 us written here, not for the defaults.** They grow with `relax_delay` (5 T1). `<ef>` is the path that
`ef_calibration` prints (`..._gates.json`). Numbers in the calls are examples: put in your own.

Day 1, bring-up as in the [guide](../bringup_workflow.md), nothing new:

| Step | Gives |
|---|---|
| TWPA bias and pump, `transmission_fit`, `two_tone_spec`, `amplitude_rabi`, `single_shot`, `readout_optimize` | device file |
| `t1`, `t2_ramsey`, `t2_echo` | benchmark; T1 for every wait below |
| `R.chi_shift(reps=200, relax_delay=500, trans_span=1)` | linewidth and 2chi, needed from here on. The default takes 10 shots per point, and its window (-0.8 to +1.2 MHz) misses a 2chi of -2.3 to -2.9 MHz, as on the Qcage chip: `trans_span=3.5, trans_num_points=176` there |

Day 2, any transmon with T1 above 50 us (3.5 h of shots for one qubit, plan 5 h):

| Order | Step | Time | Go on if |
|---|---|---|---|
| 1 | `R.ef_calibration(anharm_mhz=-200, relax_delay=500)`. `anharm_mhz` is required, a guess within 40 MHz | 25 s | "failed" is not printed; f01 was measured; state 2 has its own blob |
| 2 | `R.gate_tuneup(gate_cycles=(9, 10, 11, 21), ef="<ef>", relax_delay=500)`: 21, 23, 26 ns and the 48 ns reference | 14 min | status "tuned" or "unchanged" for at least one short gate. The step refuses a gate that needs more than the full gain: take attenuation out of the drive line, or a longer gate |
| 3 | `R.clifford_rb(gates="<json of 2>", t1_us=100, t2_us=100, relax_delay=500)` | 5 min per gate time at 1e-4 | total error against the coherence limit **of the same run**; the notes line. An incoherent error above the limit is slow frequency noise, a parity splitting or heating, not the pulse |
| 4 | 2 and 3 with `idle_cycles=4`, then 10 and 20 (9, 23, 47 ns), one gate time | 9 min each | error grows only as T1 and echo predict. If not: a tail or heating |
| 5 | `R.level_populations(ef="<ef>", t1_us=100, shots=80000)`, again with half the readout power | 10 min each | the coarse test passes (no "no result"), errors of the pulses below 5 %, same populations at both powers |
| 6 | `R.photon_dephasing(kappa_mhz=0.2, shots=4000)` | 6 min | 2chi agrees with `chi_shift` |
| 7 | `R.noise_spectrum(max_time=200, shots=8000)` | 7 min | "no model fits" is not printed |
| 8 | `R.noise_spectrum(rabi_freqs="full", kappa_mhz=0.2, chi2_mhz=0.1, dispersion_mhz=0.04, max_time=2000, relax_delay=5000, shots=5000)`. `dispersion_mhz` is 0 if not given: enter the real charge dispersion | 40 min at T1 1 ms | **For the 180 per s decision only near T1 1 ms.** At T1 100 us the step comes out with an error of 50 to 80 per s. The mask goes by the geometric mean of about eight qubits, never by one |
| 9 | `R.level_populations(ef="<ef>", t1_us=100, burst_freq=3100, burst_gains=(4000, 8000, 16000), burst_length=20, shots=80000)`, again with the tone twice as far away; then `burst_length=300`, and one gain with `burst_length=30000, shots=3000` | 22 min; 9 min for the last | heat stays when the tone is twice as far away; excitation by the tone itself falls to a quarter. "p1 RISES, HEAT OR THE TONE ITSELF" needs that second frequency |
| later | 2 and 5 again at other mixing-chamber temperatures: `mxc_mk=<reading>, series="warmup"` **from the first cold run on**. The fit of the series needs three temperatures | 1 h plus settling each | separate approval |

Day 3, a parity detector:

| Order | Step | Time | Go on if |
|---|---|---|---|
| 1 | `R.undriven_readout_optimize()`, which parks the charge bias first | about 20 min | blob separation above 3 sigma, rate unchanged at half the power. **If T1 is above 0.4 ms, check the parked bias with the parity proof** (section 1) |
| 2 | `R.hidden_share(read_lengths=(5, 10, 15, 25), shots=85000)`, then `gains=(...)` at one length | 4 min each | verdict `hidden` or `none`. "NO hidden parity switches" under `hidden`: the share is 0, the third state is an excited level near the other blob. `level` is an excited level, `unclear` says which check failed: no share then. "Two shares fit alike": take five times the reads, then another length or gain. Choose the read with the lowest burst cost |
| 3 | `R.parity_recovery(inject_gain=8000, inject_length=2, shots=5000)` | 1 min | the readout is back to normal before the first read used, and the TWPA with it. The default is a pulse of 20 us at nearly full output: **do not start with it** |
| 4 | the same with `inject_gain=30000, inject_length=20, shots=22000`; at half the gain; with a longer `read_period` | 5 min each | far-detuned arm shows no excess. Verdict `pulse`: the recovery is over before the first usable read. If nothing is seen, raise `inject_length` (up to 151 us); the gain is at its end |
| 5 | rows 1 and 2 for the second qubit too: `partner` is read at the frequency and gain of the device file | | both have two blobs at the *same* bias |
| 6 | `R.two_qubit_parity(partner=2, duration_s=3600)` | 1 h, 1.4 GB | both separations above 3 sigma. **The burst line comes after the first record, half a minute to a minute into the run:** "nearly blind" for the lengths you care about means stop. SIMULTANEOUS instead of SHARED: amplifier glitches, not parity |
| 7 | the same with `duration_s=8 * 3600` | one night, then 70 min of analysis | the reads are in the file before the analysis starts |

## 5. What only hardware can confirm

| To check first, with `--connect` and no pulse | If it differs |
|---|---|
| Generators are `axis_signal_gen_v6` (fake board). On `axis_sg_int4` qick adds a silent part after flat-top pulses | flat-top programs start the next pulse late |
| Program memory of the tProc. 8192 words is from the public source | the limits in 2.4 move; the check reads the smaller of the two numbers |
| Version of qick on the board (0.2.367 reported in the knowledge base, client 0.2.334) | the qubit and parity steps fetch data as the old steps do; two bench steps do not, see below |
| ADC scale (a full-scale tone reads 4224) and sign of the readout frequency, both read from public firmware | `output_noise` finds both out itself and warns |
| Two readouts, their tiles and connectors; **which outputs are behind which balun (10 MHz to 1 GHz, or one that passes 2 GHz)**; which can be DC-coupled | sections 2.2 and 3; `BASEBAND_CH`, `REF_CHS` in `runners/bench.py` |

Then, in the order in which they come up:

- `output_noise` and `line_response` are the first steps here that fetch decimated records (`acquire_decimated`). No existing step has shown that this works between our
  client and the board's version of qick.
- The time to load a program and to fetch data. No time in this document contains it. Steps with many programs are the RB, the photon
  dephasing (one per tone) and the noise loop (12 calls per record).
- Pin 0 may gate an RF switch on the drive line. The new steps with qubit pulses do not fire it. **If a new step sees no drive while `amplitude_rabi`
  does, this is the first suspect.**
- The sign of `drag`. Program and simulated qubit share one convention.
- That a constant pulse is twice as strong as a shaped one of the same gain (`rabi_scale` of the spin lock near 1).
- That gain and amplitude are proportional up to full scale (`line_response`).
- The start phase of a program between generator and readout. The analyses work either way.
- Whether the quasiparticle pulse breaks pairs, how long the resonator and the amplifiers ring after it, and heating.
- Whether state 2 has its own place in the I/Q plane at the readout point in use.
- Drift of T1 during a record, two-level systems, real noise shapes: the simulations have none.

## 6. Defects noticed, not fixed

- The fake board reports 65536 words of program memory (eight times too many) and an ADC rate of 4915.2 MS/s with a decimation of 2, against 2457.6 in the
  packaged firmware file. A program that is too long passes a dry run of an *old* step. On the board it fails with an error that the code
  takes for a network problem and retries.
- The first shot of `t1` starts 34 tProc cycles (79 ns) late, and of `t2_echo` its trigger 17 cycles, because the setup takes longer than the time left for it.
  One shot of a run, in the timing model of the emulator.
- `t2_echo` with several pi pulses waits as long at the ends as between the pulses. That is not the CPMG timing its page suggests. `noise_spectrum` plays CPMG.
- `add_DRAG` of qick has the sign and scale of its own convention; no step uses it.
- The registry test wants every program class in the file of its experiment; programs shared by two steps are noted in words only.
- `tests/refactor/equivalence.py` creates and prunes git worktrees while it runs.
- The docs check warns about the name `center` in `undriven_single_shot.md`.

## 7. Weak, unchecked, not examined

- **Nothing ran on a board.** The emulator executes the compiled program, but its instruction timing is read from public firmware source, not measured. The
  simulated devices and the analyses were written by the same agents, so a shared wrong convention can pass every test. The reviews looked for these.
- **The lab share.** Before I fixed the tests, 14 tests and 16 dry runs asked whether files exist on V: (`os.path.exists` through the data folder of a
  device file). Nothing there was opened, listed or written. That was against the limits of this task. Since `c1fbae26` the tests refuse
  such paths. The guard of this session does not catch `os.stat` calls, which is how they went through.
- **Not reviewed by a second pair of eyes.** Two rounds of independent review were allowed. Everything after `f56a737f` answers the second round. I checked it with
  tests and, for the parity and RB steps, with the reviewers' simulators at new rates and seeds, but no fresh agent has read it:
  - Bench: `output_hold` and `drift.analyze_log` (new), the measured rms of the pulse height, the loop delay with filter and splitter, the drift
    verdict as an rms, "no verdict" of `line_response` when the ADC would have to compress.
  - Gates: the check of `relax_delay` by successive shots, saving an interrupted RB run, the warning for a guessed 1-2 pulse, board times.
  - `level_populations`: the verdict for a rise that the tone itself could have made.
  - `hidden_share`: the search for the hidden state, motion of the blobs, the limits, and the refusal when two shares fit alike. **The largest rewrite of the list.** The last
    fault, a confident 0.85 for a true 0.215, came out only in the closing statistics, after both reviews. That is a reason to have this step read once more before its number
    decides anything.
  - `two_qubit_parity`: the simulated twin at unequal rates, moving blobs, the mark for glitches, the burst line after the first record.
  - `parity_recovery`: which reads are left out after the pulse, and the correction for what is left of the disturbance.
- The parking rule was not run on recorded sweeps, and it does not solve the case of a T1 above 0.4 ms (section 1).
- **Times are shots only.** Program loading and data transfer come on top and are not known.
- The design reports were edited all day; I followed them until 22:40. Row 3 and the first rows of 2.3 may still move.
- The detector report and the open questions were read through a filter. A measurement named only in a masked line would be missing here.
- The rank in 2.2 is a judgment. No value was computed for a decision.
- Simulations leave out: jumps of T1 within a record, amplitude noise and drift of the drive, heating by long drives, two-level systems at the drive
  frequency, crosstalk, more than one Gaussian width in the I/Q plane, glitches of the amplifier other than the simple ones.
- Precision tables hold for the stated contrast and T1. At another contrast scale the shots, not the error.
- The new steps are not in the golden. Their tests check physics and compiled timing, not a frozen fingerprint.

What the reviews left standing, by step:

| Step | Weak point |
|---|---|
| `output_noise` | The scale of the ADC and the sign of its frequency axis are read from firmware, not measured. The loop delay is typed in; an error of more than 10 % can hide a line near the null of the loop. `noise_long_cable` serves its settled offsets only, its headline says nothing |
| `output_drift` | Blind to a drift that all outputs share. A disturbance with the period of `interval_s` looks constant |
| `gate_tuneup` | Needs a readout contrast well above 0.4 at 200 shots. An interrupted tune-up saves nothing. The quoted error of the final gate error should be about a third larger. At T1 300 us, 50 shots tuned only 4 of 12: do not go below 200. The 48 ns reference: 12 simulated runs at T1 100 us, all within 0.2 % of the best, one of them "not converged" |
| `clifford_rb` | The 95 % limit on leakage fails in 12 % of cases when 2e-3 per gate really leaks. An interrupted run is saved without a result. A gate that ended as "not converged" goes into the hand-over file, and RB does not repeat that word |
| `ef_calibration` | Its error bars were tested in three runs only |
| `level_populations` | If 2 reads like 1, it cannot see that the readout excites the qubit. A T1 that is really 60 % of the one given is often only warned about |
| `noise_spectrum` | Noise falling as f^-0.3 adds about 70 per s to the photon step. The warning for a wrong linewidth fired in 3 of 8 records of 1.5 min. The hourly version cannot test for heating by the drive |
| `photon_dephasing` | One entry of the precision table came out differently for the reviewer (0.163 against 0.149 MHz) |
| `hidden_share` | The threshold for a hidden state: none of 280 simulated records without one reached it (largest gain 21, threshold 25), so false alarms are below 1.1 % per setting (95 %). **The share is not unique when as many switches enter the hidden state from one parity as from the other:** `unclear` in 5 of 40 clear and 9 of 30 weak records of 14 s. A level population of 1 to 2 % can make the verdict `unclear`, and the search misses some weak, short-lived excited levels (they are never called hidden). The limits hold for a hidden state that lives 5 read periods or longer. They held in 16 of 16 records with a weak hidden state, which only shows that at most 17 % of them are too low. The precision of 0.01 per minute is from the first version of the analysis, without drift |
| `parity_recovery` | False alarms: 1 to 2 % when nothing happens. When the pulse leaves the blobs a little closer or wider for some 30 us, 7 of 240 runs, up to 7 % for the shortest tail. An excess less than 2 above the threshold after reads were left out needs a second run |
| `two_qubit_parity` | Glitches of the amplifier that look like switches are marked, not removed: with 8 of them per s the rate read 7 per s for a true 4, and the rates of quiet qubits come out up to twice too high. Real bursts shorter than about 1 ms are marked in the same way. At 3000 switches per s both ways real sharing is called doubtful. Nearly blind to bursts when the qubits switch 200 times per s |
