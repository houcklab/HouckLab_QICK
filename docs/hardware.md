# Hardware

The instruments qicklab talks to, how they are wired into the code, and the rules that protect
the fridge and the sample. Addresses and per-setup values live in `Device.setup`
(`qicklab.core.device.Setup`); the values below are the lab setup of the 2026-10-01 CSTQ03
cooldown, which both device files of the 2026-10-29 cooldown start from (two CSTQ03 samples;
which charge line and RFSoC lines each one uses is still to be confirmed).

| Instrument | Address | Driver (`qicklab.hardware.*`) | Used by |
|---|---|---|---|
| RFSoC running QICK | Pyro4 nameserver `192.168.0.103:8888`, server name `myqick` | `rfsoc.make_proxy` | every step |
| Legacy RFSoC boards | Pyro4 nameservers `192.168.1.10`, `192.168.1.11`, `192.168.1.12`, `192.168.1.119` (port 8888, `myqick`) | `rfsoc.make_proxy(host=...)` | no current step |
| Yokogawa GS200, charge bias | `GPIB1::9::INSTR`, voltage mode | `yoko` | `connect()`, charge sweeps, sweet-spot search |
| Yokogawa GS200, TWPA bias | `GPIB1::12::INSTR`, current mode | `yoko` (`ramp_current`) | `qicklab.twpa` scripts only |
| Windfreak SynthHD, TWPA pump | `COM5` | `synthhd` | `qicklab.twpa` scripts only |
| Keysight PNA-X | `GPIB0::16::INSTR` | `pnax` | TWPA calibration only |
| Vaunix LDA attenuator | `VNX_atten64.dll`, serial 27786 | `attenuator` | no current step |

## RFSoC

`make_proxy(host="192.168.0.103", port=8888, name="myqick", timeout=300.0)` locates the Pyro4
nameserver, prints its full listing (on every connect), opens the `myqick` proxy and returns
`(soc, soccfg)`; `soccfg` is a `QickConfig` built from `soc.get_cfg()`. It sets the Pyro4 serializer
to pickle (protocol 4) globally. Nothing connects at import time; `connect(session)` or `run()`
does. `build_context` takes the same endpoint as `rfsoc_host`, `rfsoc_port`, `rfsoc_name` and
`rfsoc_timeout_s` (same defaults) and passes them through.

- Timeout: every remote call on the nameserver and on `soc` is bounded by `timeout` seconds
  (default `DEFAULT_TIMEOUT_S` = 300 s, set per proxy; the global `Pyro4.config.COMMTIMEOUT` is
  only raised while locating the nameserver). A board that reboots or drops off the network
  mid-run then raises `Pyro4.errors.TimeoutError` instead of hanging an unattended loop
  (AutoCoherence, an overnight repeat) forever. The longest legitimate call is `soc.poll_data()`,
  which waits for one streamer stride, `int(0.1 * avg_maxlen / reads_per_shot)` shots, about
  13 s at `avg_maxlen` 16384 and an 8 ms `relax_delay`; raise `timeout` if a run has a much longer
  shot period. `timeout=None` restores the old wait-forever behaviour. After a timeout the board's
  Pyro worker can stay blocked in `poll_data`; the next acquire's `start_readout` stops the tProc
  and drains the leftover readout. Nothing retries automatically.

- `python -m qicklab.hardware.rfsoc --connect` connects and prints the board configuration; without
  `--connect` it prints its usage and contacts nothing.
- Firmware: tProc v1. Client `qick` pinned at 0.2.334 (`pyproject.toml`); the regression golden
  records the version and fails on a mismatch. The board itself runs qick 0.2.367 (per the
  shot-buffer helper's notes).
- Clocks and buffer sizes: [timing and units](concepts/timing_and_units.md#clocks).
- Older boards: the legacy proxy module also had hard-coded helpers for `192.168.1.10`, `.11`,
  `.12` and `.119`; none was used, and they are gone (pass `host=` instead). Older documentation
  that names `192.168.1.7` is stale (the `.103` nameserver answered in the October 2026 audit).
- If `locateNS` fails you are not on the lab network or the board's nameserver is down.

### Channel map

From `qicklab.hardware.board.BASE_CONFIG` (override per device in `Setup.board_overrides`):

| Key | Value | Meaning |
|---|---|---|
| `res_ch` | 0 | readout DAC generator |
| `qubit_ch` | 1 | qubit drive DAC generator |
| `ro_chs` | [0] | ADC readout channel(s) |
| `nqz` | 2 | readout DAC Nyquist zone |
| `qubit_nqz` | 1 | qubit DAC Nyquist zone |
| `mixer_freq` | 0.0 MHz | readout DAC mixer (NCO) |
| `cavity_LO` | 0 Hz | external readout LO; 0 = none (an earlier value, 6.5e9, was left commented out in the legacy file) |
| `cavity_winding_freq`, `cavity_winding_offset` | 0, 0 | cable winding correction, off ([IQ conventions](concepts/iq_conventions.md#1-cable-winding-not-used-at-present)) |
| `trig_buffer_start`, `trig_buffer_end`, `trig_delay` | 0.02, 0.02, 0.082 us | pin-0 trigger timing, below |

Readout 0 maps to tProc input channel 0 (`soccfg["readouts"][0]["tproc_ch"] == 0`). Several
programs declare ADC channels `[0, 1]` regardless of `ro_chs` (see
[readout window](concepts/readout_window.md#known-issues)).

### Fast-flux channels

`FF_Qubits` maps fast-flux lines to generator channels and line delays. It is copied into every
config as metadata; **no active code reads it**, and no current step plays a fast-flux pulse
(the `FF` in class names is historical).

| FF qubit | Generator | `delay_time` (us) |
|---|---|---|
| 1 | 2 | 0.0215 (= 0.017 + 0.0045) |
| 2 | 4 | 0 |
| 3 | 5 | 0 |
| 4 | 6 | 0 |

This map has four entries while CSTQ03 has six qubits; it belongs to the setup, so it moves to
`Setup.ff_qubits`.

### Trigger pin 0 (PMOD)

Some programs raise tProc trigger pin 0 around every qubit pulse:

```
qubit pulse            |<--- 4 sigma (+ flattop_length) --->|
pin 0          |<-tbs->|<--------------------------------->|<-tbe->|
               start = pulse_t + trig_delay - trig_buffer_start
               width = trig_buffer_start + trig_buffer_end + 4 sigma (+ flattop_length)
```

`trig_delay` = 0.082 us compensates the latency between the trigger output and the DAC;
`trig_buffer_start` = `trig_buffer_end` = 0.02 us.

| Fires pin 0 | Does not |
|---|---|
| `AmplitudeRabiFF`, `AmplitudeRabiFF_N`, `T1FF`, `T2EMUX` (every pulse), `SingleShotProgram` (every pulse; so `single_shot`, `readout_optimize`, `qubit_optimize`, the apriori separator) | `CavitySpecFF`, `QubitSpecSliceFF`, `ChiShift`, `T2R`, `T1_SS`, `ChargeDispersion`, `ChargeDispersionQuasiCW`, `ModifiedRamsey`, `ActiveResetVerify`, `UndrivenSingleShot`, `ZeroSpanParity` |

What pin 0 drives in the current fridge wiring (an RF switch on the drive line, a scope trigger,
nothing) is not recorded in the code. If it gates the drive path, every experiment in the right
column plays its qubit pulses into a closed switch. Confirm on the bench before relying on either
behaviour.

### Event trigger (pin 1 by default)

`R.undriven_single_shot(event_trigger_shot=...)` pulses a marker pin (default 1, so not the
pin above) after the readout of chosen shots, to start an external instrument such as the
Agilent 33220A that makes an event: [event trigger](experiments/undriven_single_shot.md#event-trigger).
The pin index is the one in the `print(soccfg)` list of tProc output pins.

## Charge-bias yoko

Yokogawa GS200 at `GPIB1::9::INSTR` in voltage mode, connected to the charge line.

- `Setup(yoko_addr=None)` makes a session without a charge source, for a bench (`runners/bench.py`):
  nothing is opened, the bias must be 0, and a step that moves the bias raises `ChargeLineError`.
- `connect()` opens it with `open_charge_yoko(rm, address, start_voltage)` and then ramps to the
  session `bias_v`. `run()` closes the VISA session in `finally`. Closing does not turn the output
  off: the source keeps holding the last level.
- Bring-up order (`open_charge_yoko`, `qicklab.hardware.yoko`), so the output is never stepped:
  1. Refuse the TWPA bias address (`yoko.TWPA_YOKO_ADDRESS`, `GPIB1::12::INSTR`) before opening.
     GPIB addresses are compared by (board, primary address), so `GPIB1::12` and
     `GPIB1::12::0::INSTR` are refused too. A VISA alias (e.g. from NI MAX) is not resolved.
  2. Query `:OUTP?` (0/1), `:SOUR:FUNC?` (`VOLT`/`CURR`) and `:SOUR:LEV?`, and print them.
  3. Function `CURR` with the output on: raise without writing anything (the address points at a
     source that is biasing something else, e.g. the TWPA).
  4. Output off: `:SOUR:FUNC VOLT`. Then (both cases) read `:SOUR:RANG?` and raise if the range
     is above 10 V (the 30 V range resolves only 1 mV, coarser than the read-back tolerance below,
     and the charge line never needs it) or if |`bias_v`| exceeds 1.2x the range (the GS200
     maximum; above it the setpoint would be clipped). The range is never changed here; set it on
     the instrument with the output off.
  5. Output off: `:SOUR:LEV 0`, then `:OUTP ON`, so a stale stored setpoint is never applied.
     Output already on in `VOLT`: the level is left alone and `ramp_to` ramps from it.
- Always ramp. `ramp_to(yoko, target, step=0.001, delay=0.01)` reads the current level and steps
  1 mV every 10 ms, then lands exactly on the target. The legacy GS200 driver noted that the ramp
  interval must not go below 0.001 s, or the fridge heats up (the MATLAB default it copied is 0.01 s).
- 10 V guard: `ramp_to` rejects |target| > 10 V on both signs, before writing anything.
- Read-back: after landing, `ramp_to` queries `:SOUR:LEV?` and raises if the level differs from the
  target by more than 1e-4 V (`LEVEL_READBACK_TOL_V`; the 10 V range resolves 100 uV), e.g. when
  the active range clipped the setpoint. On the 30 V range (1 mV resolution) a target that is not
  a whole mV would trip it, so `open_charge_yoko` refuses that range at bring-up; the error message
  names both causes.
- Every ramp's target and read-back are kept in memory (`yoko.last_levels()["charge_yoko"]`) and
  written into the provenance of each later save as `bias.charge_yoko`
  ([architecture](architecture.md#provenance)). No extra GPIB query: it is the read-back above.
- Never park the bias. An aborted sweep must not leave the bias at an arbitrary point: every later
  measurement would silently run at that charge offset, while the cfg still records the session
  value. `undriven_single_shot` (charge sweep) and `charge_transmission_sweep` return to the start
  bias in `finally` (also on Ctrl-C). Other steps that move the bias do not; see Known issues.
- `yoko_fixed=True` in the session locks the bias: [below](#holding-the-bias-yoko_fixed).
- `build_context` checks the gains and the readout window before it touches any instrument, and closes
  the yoko again when its first ramp fails (the output stays on at the level it reached).
- Read the actual level with `:SOUR:LEV?` (`yoko.read_voltage`) when in doubt.

### Holding the bias (yoko_fixed)

With `Session(yoko_fixed=True)` the bias is ramped to `bias_v` once, at connect, and no step moves
it after that. `ctx.yoko` is then a `HeldYoko`: queries and close work, and any write raises
`BiasHeldError`, so a step (or `ramp_to(ctx.yoko, ...)` typed by hand) cannot move the bias by
mistake. To move it, make the session with `yoko_fixed=False` and connect again. The lock is in this
program only: it does not stop the front panel or another program.

The plan line at the start says `HELD`, and every step that would move the bias prints a line
`[...] yoko_fixed: bias held at 2.000 mV; ...` with what it does instead:

| step | with the bias held |
|---|---|
| `charge_sweep`, `charge_transmission_sweep` | the spectrum repeated in time, as many times as the voltage grid has points; the saved row axis is the repeat, not a voltage |
| `auto_coherence` (stage 1), `modified_ramsey_control` | one spectrum at the held bias instead of the sweet-spot search; f_ge is its line, or the midpoint of its doublet. `modified_ramsey_control` still runs its Ramsey null only if that spectrum shows a sweet spot |
| `two_tone_charge_dispersion_quasicw` | the search spectrum repeated at the held bias, up to `max_voltage_tries` per cycle, until it shows the doublet |
| `undriven_single_shot` | `charge_sweep` and `charge_park_every` are off: each pass is one ordinary acquisition |
| `undriven_readout_optimize` | runs as with `charge_scan=False`: no charge scans, no parking |

All other steps never move the bias. Every saved file records the flag and the last level in its
provenance ([architecture](architecture.md#provenance)). The TWPA scripts drive another source and
are not affected.

## TWPA instruments

The TWPA is run by standalone scripts (`python -m qicklab.twpa.<script>`), not by steps. Each asks
for `yes` before touching hardware. Order: set the bias first (pump off), then the pump. Each
script appends its end state (bias readback, commanded pump state) to `twpa_state.jsonl`, the only
record of the pump state: [twpa](experiments/twpa.md#state-log).

### Bias: GS200 at `GPIB1::12::INSTR`, current mode

A dedicated source, separate from the charge-bias yoko. It drives the TWPA bias port directly in
current mode; an earlier voltage-mode scheme with a series resistor was dropped because the
resistor value was unreliable.

- Ramp with the pump **off**, starting from 0.
- Maximum sweep rate 300 nA/s (TWPA datasheet; faster risks flux trapping). Do not raise it.
- Nominal operating point about 11 uA (about 15 uT internal field, impedance matched). The first
  flux period ends near 25 uA; go there only for a one-off flux calibration. Do not sweep well
  above about 11 uA in normal operation.
- GS200 current ranges are 1, 10, 100, 200 mA. A setpoint above the active range is silently
  clipped; `pick_current_range` chooses the range from the target.
- Bring-up order (`enable_current_output_safely(yoko, range_A)`, called by `set_bias` and
  `flux_sweep` before any ramp), so the output is never stepped:
  1. Query `:OUTP?`, `:SOUR:FUNC?` and `:SOUR:LEV?`, and print them (a stale setpoint is visible).
  2. Output off: `:SOUR:FUNC CURR`, `:SOUR:RANG <range_A>`, `:SOUR:LEV 0`, then `:OUTP ON`. The
     ramp starts from 0 A; the stored setpoint is discarded.
  3. Output on in `VOLT`: raise (switching function with the output on steps the output).
  4. Output on in `CURR`: keep the setpoint (it is the real output; the ramp starts there). Read
     `:SOUR:RANG?`; write `range_A` only if the level is 0 A. At a nonzero level a larger active
     range is kept, a smaller one raises (ramp to 0 first).
  `flux_sweep` ramps back to 0 in `finally` only if this step succeeded.
- `ramp_current(yoko, target_A, max_rate_A_per_s, dt=STEP_PERIOD_S)` steps linearly from the
  present `:SOUR:LEV?` every `dt` s (default `yoko.STEP_PERIOD_S` = 0.05 s; the twpa scripts pass
  `set_bias.STEP_PERIOD_S`, also 0.05 s); it assumes current-source mode. Its target and final
  `:SOUR:LEV?` read-back go into the provenance of later saves in the same process as
  `bias.twpa_bias` ([architecture](architecture.md#provenance)). It raises when that read-back is
  more than 100 nA (`CURRENT_READBACK_TOL_A`) from the target, e.g. a setpoint clipped by the active
  range; the bias stays where it landed. `set_bias` then logs the outcome `error` with the level it
  read, and `flux_sweep` ramps back to 0.
- The script refuses targets above 25 uA.

### Pump: Windfreak SynthHD on `COM5`

- Connecting (`SynthHD.__init__`) disables RF on **both** channels and locks to the external
  10 MHz reference; `SynthHD.close()` disables RF on both as well. The set-pump script therefore
  deliberately leaves the port open to keep the pump on. The gain-compare script does so only
  with `LEAVE_PUMP_ON = True`; as committed it ends with the pump off. Nothing reads the pump state back, since connecting
  would switch it off. Setting one channel switches the other
  off.
- Pump power ceiling 5 dBm in the set-pump and gain-compare scripts (the pump-sweep script uses
  20 dBm; inconsistent).

### PNA-X at `GPIB0::16::INSTR`

- Probe power -25 dBm so the signal does not saturate the TWPA (previously -20 dBm).
- Sweep time is about `n_points / IF_BW` per sweep times `n_avg`. A fixed 30 s VISA timeout was
  exceeded at low IF bandwidth with many averages; the pump sweep sizes its timeout as
  3 x estimate + 5 s with the configured timeout as a floor. The flux sweep still uses a fixed
  timeout.

TWPA results save as `<SAVE_DIR>/<YYYYmmdd_HHMMSS>_<RUN_TAG>.npz/.png` (not the
`ExperimentClass` layout). Operating points and bias history per cooldown: device pages.

## Attenuator (Vaunix LDA)

`set_attenuation(db, serial=27786, dll_dir=None, verbose=False)` sets channel 1 of the attenuator
through `VNX_atten64.dll` and returns the attenuation read back from the device, in dB. Python 3.8
and later do not search `PATH` for DLLs, so the DLL directory must be registered with
`os.add_dll_directory` before the DLL loads; the driver does this from `dll_dir` and keeps the
registration open until the DLL has loaded (with `dll_dir=None` the normal DLL search applies).
The DLL loads on the call, not at import, so the module imports on any OS. The DLL is not in the
repository. Attenuation is set in units of 0.05 dB (`round(db / 0.05)`). No current step uses the
attenuator. By hand: `python -m qicklab.hardware.attenuator 30` (dB; `--serial`, `--dll-dir`);
without a value it prints its usage and touches nothing.

- Every attached device is searched (the legacy driver looked at the first 5 only).
- No device with `serial`: `LookupError` listing the serials found.
- `db` outside the device's own `GetMinAttenuationHR`..`GetMaxAttenuationHR` range (models differ,
  e.g. 63 dB or 95.75 dB): `ValueError`, nothing is sent.
- A non-zero return code from `InitDevice`, `SetChannel`, `SetAttenuationHR` or `CloseDevice`, a
  negative readback, or a readback more than half a 0.05 dB step from the request: `RuntimeError`.
  The device is closed on every path.

The legacy driver registered the current working directory at import time, silently did nothing
when the serial was not found or a call failed, and raised `NameError` in verbose mode when the
readback was negative.

## SignalCore SC5510A (archived)

Archived 2026-10-29: the TWPA pump is the Windfreak SynthHD only. The Pyro5 client that was
`qicklab.hardware.sc5510a` now lives in `archive/hardware/sc5510a.py`, outside the package; its
server setup and how to restore it are in `archive/README.md`.

## Data paths

Every experiment writes four files with one timestamp:

    <outerFolder><path>/<path>_<YYYY_MM_DD>/<path>_<YYYY_MM_DD_HH_MM_SS>_data.h5   (+ .png, .json, _provenance.json)

- `outerFolder` = `Device.folder(qubit_readout)` = `f"{data_root}/Q{q}//"`. `data_root` is set per
  sample and cooldown, `V:/t1Team/Data/<YYYY-MM-DD>_BFC_cooldown/<device name>/RFSOC`, e.g.
  `V:/t1Team/Data/2026-10-29_BFC_cooldown/CSTQ03_nucell_fab2026_10/RFSOC`. The 2026-10-01
  cooldown used `V:/t1Team/Data/2026-10-01_BFC_cooldown/CSTQ03/RFSOC`.
- `outerFolder + path` is plain string concatenation, so the folder must end with `/`. The
  resulting mix of `/`, `//` and `\` is what is on disk; keep it (code compares these strings).
  Example: `V:/t1Team/Data/2026-10-29_BFC_cooldown/CSTQ03_nucell_fab2026_10/RFSOC/Q1//TransmissionFF\TransmissionFF_2026_10_29\TransmissionFF_2026_10_29_14_03_22_data.h5`.
- `path` (`"T1"`, `"QubitSpecFF"`, `"SingleShot"`, ...) is fixed per step and unchanged by the
  refactor. Some experiments append a suffix to the h5 name (`_Q{n}` for T1 and the soft-sweep
  Rabi, `_n{num_pi_pulses}` for T2E). If the names are already taken (two runs of the same
  `path` in the same second), `_1`, `_2`, ... is appended to the stem of every file
  (the provenance sidecar takes the json's stem)
  ([architecture](architecture.md#file-naming-must-stay-byte-identical)).
- Each save also writes `<stem>_provenance.json` and `attrs["provenance"]` (versions, board
  hash, git commit, session, last yoko level; [architecture](architecture.md#provenance)).
- The h5 holds one float64 dataset per numeric data key (complex data as complex128, strings
  as UTF-8; undriven single-shot also writes float32/uint8 traces and SoftLinks, see
  [its outputs](experiments/undriven_single_shot.md#outputs)) and the full cfg as a JSON
  string in `attrs["config"]`; the `.json` holds the same cfg. Load offline with h5py:
  `cfg = json.loads(f.attrs["config"])`.
- Scripts are intentionally not embedded in the h5 ("caused more trouble than convenience",
  Ge Yang, legacy comment).
- Calibration write-back: `<data_root>/Q{q}/calibrations.jsonl`; zero-span caches:
  `<data_root>/Q{q}/zsp_cache.json`.

## Known issues

- Steps that move the charge bias without restoring it: `auto_coherence` sweet-spot walk,
  `charge_sweep`, `two_tone_charge_dispersion_quasicw`, `modified_ramsey_control` (via the
  sweet-spot search); none of them with [`yoko_fixed`](#holding-the-bias-yoko_fixed). Later steps run at the new bias while
  their cfg shows `current_voltage` = session bias (the provenance `bias.charge_yoko` shows the
  level actually landed on).
- `pick_current_range` / the TWPA bias script: the 25 uA safety cap equals the hard limit, so the
  `ALLOW_CALIBRATION` branch is unreachable, and the "about 11 uA" guidance is not enforced.
- The set-pump script is committed with `DISABLE_PUMP = True`: run without `--on`, it only turns
  the pump off.
- `flux_sweep`, `pump_sweep` and `gain_compare` open the PNA-X before the `try` block
  (`flux_sweep` the yoko too; `pump_sweep` and `gain_compare` open and close the yoko briefly in
  `query_bias` first; `set_bias` opens only the yoko, `set_pump` opens nothing before its `try`),
  so a failure to open one instrument can leave another session open; it changes no TWPA state
  and writes no state-log line. The SynthHD connect is inside the `try` in `pump_sweep`,
  `gain_compare` and `set_pump`: a failed connect is logged and the PNA-X is still closed.
