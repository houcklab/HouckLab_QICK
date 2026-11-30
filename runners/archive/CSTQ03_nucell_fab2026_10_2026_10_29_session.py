"""Session runner of CSTQ03_nucell_fab2026_10 (neutrino cell, Oct 2026 fab), 2026-10-29 cooldown
(archived 2026-11-30 at the warm-up; a record, not run; only the DEVICE import differs from the live runner).

    python -m runners.CSTQ03_nucell_fab2026_10_session              # on the fridge
    python -m runners.CSTQ03_nucell_fab2026_10_session --dry-run    # fake board, keeps nothing
    python -m runners.CSTQ03_nucell_fab2026_10_session --stage 1    # one FINAL_STAGES stage (3b)

Device numbers: devices/CSTQ03_nucell_fab2026_10.py (carried over, not yet measured on this
sample). STEP holds every step with the 2026-10-01 CSTQ03 runner's values
(runners/archive/CSTQ03_2026_10_01_session.py); any recipe keyword changes one step
(R.t1(relax_delay=5000)). Before the first run: TWPA bring-up (docs/experiments/twpa.md).
Each step's effective parameters are printed before it runs. Guide: docs/running_a_session.md.
"""

import dataclasses
import sys
import time

from devices.archive.CSTQ03_nucell_fab2026_10_2026_10_29 import DEVICE
from qicklab.core.session import Session, connect, run, run_qubit_loop, run_step
from qicklab.runs import groups as G
from qicklab.runs import recipes as R

# ── 1. SESSION: qubits, bias, the groups every step shares ──────────────────
SESSION = Session(
    DEVICE,
    qubit_readout=1,
    qubit_pulse=1,
    bias_v=0.000,  # [V] charge yoko, held for the whole session
    yoko_fixed=False,  # True: charge_sweep holds the bias and repeats in time
    # resonator sweep of transmission_fit / transmission_sweep, centred on the readout freq
    transmission=G.transmission(
        span=3,  # [MHz] half-span: sweeps readout freq +- span (inclusive)
        num_points=501,  # frequency points (step = 2 * span / (num_points - 1)) = 12 kHz
        reps=20,  # hardware averages per point
        rounds=20,  # software repeats of the sweep
    ),
    coherence=G.coherence(repetitions=1000),
    echo=G.echo(repetitions=3000),
    # charge_sweep grid [V]: 0-9 mV in 0.5 mV steps (19 biases), > one Q1 period (7.6-8.3 mV)
    charge=G.charge_range(voltage_start=0.0, voltage_end=0.0095, voltage_step=0.0005),
)

# ── 2. STEP: every step, the 2026-10-01 runner's values ─────────────────────
# Q6 (2026-11-05): df from the 02:33 T2R beat (0.671 - 0.244 MHz), not yet confirmed as parity;
# f_ge = 3162 + df/2 takes the device freq as the doublet centre (the beat centre sits ~0.04 MHz
# off, sign unknown). Planner at sigma 0.04: tau 1.171 us, contrast 0.999, echo null 0.002.
_MODIFIED_RAMSEY = R.modified_ramsey(
    df=0.427,  # [MHz] branch splitting; tau = 1 / (2 df) = 1.171 us
    f_ge=3162.2135,  # [MHz] UPPER branch; symmetric drive at f_ge - df/2 = 3162.0
    f_ge_measured_at_v=0.0,  # [V] bias of the T2R it comes from (warns if the yoko moved)
    num_cycles=10,  # records; ~84 ms each at the settings below (+ controls, recalibrations)
    use_active_reset=True,  # True only after active_reset_verify says WORKING
    # [us] after the Ramsey readout, before the next shot's reset readout; 0.03 T1 (Q6 T1 ~185 us),
    # so shot independence rests on the reset: check echo_null / drive_off for lag-1 correlation
    mr_relax_delay=5.0,
    # diagnostics: short records; production 50_000. Rep period 42.1 us = reset 20.5
    # (readout + 5 us + pi) + Ramsey 21.7 (pulses + readout + mr_relax_delay)
    mr_reps=2000,
    validation_controls_every_n_cycles=5,  # controls on cycles 0 and 5
    ss_recalib_every_n_cycles=5,  # separator recalibrated on cycles 0 and 5
    parity_analysis_enabled=True,  # HMM / ACF / PSD rate on each record
    mapping_p_e_state0=0.2,  # HMM seeds only (not calibrated)
    mapping_p_e_state1=0.8,
    mapping_probabilities_calibrated=False,
    symmetric_ramsey=True,
)
_CHARGE_DISPERSION_QUASICW = R.charge_dispersion_quasicw(probe_freq=2306.567327)
_UNDRIVEN = R.undriven_single_shot(repeat=10000)

STEP = {
    # regime A: transmission, spectroscopy, coherence, charge parity
    "constant_two_tone": R.constant_two_tone(),
    "constant_tone": R.constant_tone(),
    # span / num_points: SESSION transmission group (shared with transmission_sweep);
    # a dip passing the carry-over gate replaces the readout freq for the later steps
    "transmission_fit": R.transmission_fit(
        reps=None,  # hardware averages (None: the transmission group's)
        rounds=None,  # software repeats (None: the transmission group's)
        # live window: point-by-point trace, waterfall of earlier sweeps, dip drift [kHz];
        # p pauses, s saves a snapshot (docs/experiments/transmission_fit.md#live-plot)
        live_plot=False,
    ),
    "transmission_sweep": R.transmission_sweep(),
    # centred on DEVICE.qubits[qubit_pulse].freq (edit the device file to move the window)
    "two_tone_spec": R.two_tone_spec(
        gain=2000,  # [DAC] drive gain played (spec group default; Qubit.spec_gain if set)
        qubit_length=50,  # [us] const drive length (gauss=False)
        gauss=False,  # True: Gaussian of sigma [us], 4 sigma long, instead of const
        spec_span=200,  # [MHz] half-width: sweeps freq +- spec_span (wide first search)
        spec_num_points=501,  # 0.2 MHz step at span 50
        reps=10,  # hardware averages per point
        rounds=10,  # software repeats of the sweep
        relax_delay=2500,  # [us] between shots
        min_sep_mhz=0.2,  # [MHz] smallest separation accepted as a parity doublet
        fit_window_mhz=0.5,  # [MHz] Lorentzian fit half-window per peak
        prominent_ratio=0.1,  # second peak >= this fraction of the first
    ),
    "spec_gain_length_sweep": R.spec_gain_length_sweep(),
    "chi_shift": R.chi_shift(),
    # the probe frequency it finds is written into charge_dispersion_quasicw's dict
    "two_tone_charge_dispersion_quasicw": R.two_tone_charge_dispersion_quasicw(
        num_cycles=1000,
        charge_dispersion=_CHARGE_DISPERSION_QUASICW.params["ChargeDispersion_params"],
    ),
    "modified_ramsey": _MODIFIED_RAMSEY,
    "modified_ramsey_control": R.modified_ramsey_control(
        num_cycles=1000, cd_max_mhz=0.682, cd_period_mv=4.37, ramsey=_MODIFIED_RAMSEY
    ),
    "charge_dispersion_quasicw": _CHARGE_DISPERSION_QUASICW,
    "charge_dispersion_ramsey": R.charge_dispersion_ramsey(),  # needs df: raises KeyError('df')
    # pulse shape from the device: Gaussian of DEVICE.qubits[qubit_pulse].sigma [us], 4 sigma long
    # (flattop_length set: software sweep AmplitudeRabiFF_N, flattop_relax_delay applies)
    "amplitude_rabi": R.amplitude_rabi(
        qubit_freq=None,  # [MHz] drive frequency (None: DEVICE.qubits[qubit_pulse].freq)
        max_gain=10000,  # [DAC] top of the gain sweep from 0 (<= 32767)
        number_of_steps=401,  # gain points (step = int(max_gain / number_of_steps))
        reps=20,  # hardware averages per point
        rounds=20,  # software repeats of the sweep
        relax_delay=3000,  # [us] between shots
        fit=True,  # cosine fit, pi gain = period / 2 (copy into Qubit(gain=...))
        flattop_relax_delay=8000,  # [us] relax_delay used only with a flat-top qubit pulse
    ),
    "t1": R.t1(),
    "t1_t2e": R.t1_t2e(),
    "t1_t2r_t2e": R.t1_t2r_t2e(),
    # Q6 parity check (2026-11-05): the 02:33 T2R beat at 0.244 / 0.671 MHz around f_virt 0.5;
    # f_virt 1.0 keeps both branches off DC for splittings up to ~2 MHz; 100 x 0.1 us window
    "t2_ramsey": R.t2_ramsey(
        f_virt_mhz=1.0,  # [MHz] virtual detuning (None: 5 fringes per window)
        t2_rounds=10,  # software repeats (coherence group: 20); ~60 s per T2R at relax 3000
        repetitions=1,  # T2Rs per bias (the SESSION coherence group's is 1000); +10 s sleep each
    ),
    "t2_echo": R.t2_echo(),
    "trans_qubit_spec": R.trans_qubit_spec(),
    "charge_sweep": R.charge_sweep(),
    "charge_transmission_sweep": R.charge_transmission_sweep(
        voltage_start=0, voltage_end=0.05, voltage_step=0.005
    ),
    # Q6 (2026-11-05): first functional test on this sample; 6 conditions x reps shots, ~30 s.
    # WORKING if P(g) of prep|e>+ON >= 0.9 x prep|g>+ON and >= prep|e>+OFF + 0.3 (printed verdict).
    # One feedback round pays the readout error twice: prep|e>+ON well below the thermal baseline
    # is still a working reset (see docs/experiments/active_reset_verify.md).
    "active_reset_verify": R.active_reset_verify(
        n_verify_reads=5,  # readouts after the reset (flat P(g) across them = QND)
        verify_relax_delay=5.0,  # [us] between verification reads
        reps=5000,  # shots per condition (P(g) s.e. ~0.007)
        reset_cycles=1,  # measure -> conditional pi rounds
        reset_readout_relax_delay=5.0,  # [us] after the reset readout; keep = modified_ramsey's
        post_reset_wait=0.0,  # [us]
        relax_delay=1000,  # [us] ~5 T1 (Q6 T1 ~185 us) before the next prep
        plot_disp=True,
    ),
    "interleaved_coherence": R.interleaved_coherence(cycles=10000, undriven=_UNDRIVEN),
    # regime B: single-shot family (the config switch happens automatically)
    "single_shot": R.single_shot(),
    # drive off: readout-only IQ cloud + telegraph time series (readout from DEVICE / ss_window);
    # its own recipe, not _UNDRIVEN (repeat=10000, interleaved_coherence's)
    "undriven_single_shot": R.undriven_single_shot(
        shots=20_000_000,  # single shots per pass (~720 MB of RAM each until the visit ends)
        relax_delay=5,  # [us] after each shot; sets the sampling period (None: single_shot group's)
        # relax_delay_sweep=(10, 20, 30, 40, 50, 60, 70, 80, 90, 100),  # [us] e.g. (20, 50, 100, 300): one acquisition each per pass
        min_separation_sigma=2.0,  # blob separation [combined sigma] to call two blobs
        average_shots=1,  # consecutive shots averaged per time-series point (1 = off)
        bin_sizes=(1, 2, 4, 8, 16, 32, 64),  # [shots] rate-vs-averaging sweep
        charge_sweep=False,  # True: one acquisition per bias of the voltage grid below
        # charge tracking: a sweep over the grid below, then park at the best-separated bias
        charge_park_every=5,  # passes per tracking sweep (None: off, fixed at SESSION.bias_v)
        charge_park_shots=100_000,  # shots per bias of the tracking sweep (~3% of a visit)
        voltage_start=0.0,  # [V] np.arange(start, end, step), end excluded; >= one 2e period
        voltage_end=0.008,  # [V] ~7.8 mV period (2026-11-05 nucell notes)
        voltage_step=0.0005,  # [V] 16 biases, <= period / 8
        charge_settle_s=1.0,  # [s] wait after each bias ramp
        # passes per qubit visit (RAM: ~720 MB each at 1e7 shots, held until the visit ends);
        # the qubit loop (section 4) does the repeating, one tracking sweep per visit
        repeat=1_000_000,
        pi_reference=False,
        plot_disp=False,  # no window: the loop runs unattended
        # live-rate monitor: rate + burst evidence while the shots stream in; press m (or space)
        # in its window when the external event is triggered (docs: #live-rate-monitor)
        live_rate=False,
        live_history_s=120,  # [s] strip-chart span; the bottom panel keeps the whole session
        live_burst_trace=False,  # no per-burst trace window: it lagged the live plot (None: on)
    ),
    "t1_single_shot": R.t1_single_shot(repetitions=3000),
    # Q6 (2026-11-05) grids around the device values (readout 7334.3 MHz / gain 1000,
    # qubit 3162 MHz / gain 8000); the printed recommendation is NOT written back
    "readout_optimize": R.readout_optimize(
        gain_start=500,  # [DAC] first readout gain
        gain_stop=2000,  # [DAC] last readout gain (inclusive)
        gain_pts=7,  # 250 DAC step
        span=0.5,  # [MHz] full width around the readout freq
        trans_pts=21,  # 25 kHz step
    ),
    # USS readout: parity-blob separation over readout freq x gain at the best charge park,
    # drift-corrected by the device readout point re-measured every ref_every points; prints a
    # paste-ready Readout(...) line, writes nothing back. ~30 min at these settings. Run it with
    # LOOP_QUBITS = None (the loop would repeat it). docs/experiments/undriven_readout_optimize.md
    "undriven_readout_optimize": R.undriven_readout_optimize(
        # Q1: the device says 6842.1, the 12 Nov USS runs used 6842.9; this grid has both inside
        freq_center=6842.5,  # [MHz] (None: the device readout freq)
        freq_span=2.0,  # [MHz] full width: 6841.5 .. 6843.5
        freq_pts=41,  # 50 kHz step
        gain_start=500,  # [DAC]
        gain_stop=3500,  # [DAC] (included); power ~ gain^2
        gain_pts=7,  # 500 DAC step
        shots=100_000,  # per point: 3.5 s at 35 us, long enough for the 2 Hz dropout gate
        relax_delay=20,  # [us] = the USS runs' shot period
        voltage_start=0.0,  # [V] charge grid: >= one 2e period (~7.8 mV)
        voltage_end=0.008,
        voltage_step=0.0005,
        charge_settle_s=1.0,
        ref_every=8,  # reference every 8 map points
        repark_below=0.75,  # re-run the charge scan when the reference drops below 75 %
        confirm_shots=1_000_000,  # recommendation / reference / recommendation at the end
        plot_disp=False,  # the png is saved either way
    ),
    "qubit_optimize": R.qubit_optimize(
        q_gain_span=2000,  # [DAC] gain +- span around Qubit.gain (6000..10000)
        q_gain_pts=21,  # 200 DAC step
        q_freq_span=2,  # [MHz] freq +- span around Qubit.freq
        q_freq_pts=21,  # 0.2 MHz step
    ),
    "auto_coherence": R.auto_coherence(
        skip_sweet_spot_search=True,
        calibrate_qubit_freq=False,
        ss_gain_span_frac=0.6,
        ss_gain_pts=100,
        t1_step=5,
        t1_repetitions=3,
        t2_expts=401,
        t2_repetitions=3,
        t2e_max_us=500,
        t2e_repetitions=3,
    ),
    "zero_span_parity": R.zero_span_parity(analysis={"classifier_method": "apriori_gmm"}),
}

# ── 3. PLAN: what to run, in order (repeats allowed) ────────────────────────
# Bring-up of a new sample, one stage at a time (paste the measured values into the device file):
#   transmission_fit -> two_tone_spec -> amplitude_rabi -> t1 -> t2_ramsey -> t2_echo
#   -> single_shot / readout_optimize
PLAN = [
    # live resonator monitor: one ~75 s sweep per loop visit (section 4); each visit reconnects,
    # so every sweep is centred on the device readout freq and the dip drift is comparable
    # STEP["transmission_fit"],
    # STEP["two_tone_spec"],
    # STEP["amplitude_rabi"],
    # STEP["t1_t2r_t2e"],
    STEP["undriven_single_shot"],
    # STEP["undriven_readout_optimize"],  # USS readout freq x gain at the best charge park (Q1)
    # STEP["t2_ramsey"],  # with BIAS_SWEEP_V below: Q6 Ramsey vs charge bias
    # Q6 single-shot bring-up: g/e clouds, then pulse and readout maps (regime B)
    # STEP["single_shot"],
    # STEP["qubit_optimize"],
    # STEP["readout_optimize"],
    # STEP["active_reset_verify"],  # does the reset work on Q6? (verdict printed)
    # STEP["modified_ramsey"],  # Q6 fixed-tau parity record (regime A), short diagnostic records
]

# ── 3b. END-OF-COOLDOWN STAGES (2026-11-30): nucell characterization before the warm-up ──
# The chip will not be cooled again: f01, E_C and coherence of Q1 (and Q6, Q3) are now or never.
# TWPA pump OFF (not recalibrated for this path), so averaged readout only. The device readout
# of Q1 (6841.5 MHz, gain 3000) is the helium-era USS point, where the g/e contrast is about the
# parity contrast (18 Nov). One stage per run, each on the go-ahead:
#   python -m runners.CSTQ03_nucell_fab2026_10_session --stage 1 [--dry-run]
# Paste each stage's results into the device file before the next stage: stages 2-4 read Q1's
# freq / sigma / pi gain from it, and their sweep ranges are refilled from the earlier stages.
FINAL_STAGES = {
    # resonators after the rewiring (dip, depth, helium shift); about a minute per qubit
    "0": ((1, 6, 3), [R.transmission_fit()]),
    # Q1: is there a coherent line near 2993 MHz, and how strong is the drive? (3 Nov Rabi:
    # pi ~23000-28000 at sigma 0.6, ~50x Q6's pulse area, only a first plateau)
    "1": (
        (1,),
        [
            # wide search, 20-us const drive, +-60 MHz in 0.2 MHz steps, ~2 min
            R.two_tone_spec(
                gain=3000,
                qubit_length=20,
                spec_span=60,
                spec_num_points=601,
                reps=20,
                rounds=5,
                relax_delay=2000,
            ),
            # gain grid +-10 MHz in 0.05 MHz steps, ~7 min: line width vs gain (saturation fit)
            # sets the drive strength, hence the Rabi range of stage 2
            R.spec_gain_length_sweep(
                sweep_lengths=(20,),
                sweep_gains=(100, 300, 1000, 3000, 10000),
                spec_span=10,
                spec_num_points=401,
                reps=20,
                rounds=5,
                relax_delay=2000,
            ),
        ],
    ),
    # Q1 Rabi at the device freq / sigma (0.6 us), 0-32000 in steps of 200, ~1 min
    "2": (
        (1,),
        [
            R.amplitude_rabi(
                max_gain=32000,
                number_of_steps=161,
                reps=20,
                rounds=10,
                relax_delay=1500,
                fit=True,
            )
        ],
    ),
    # Q1 coherence with the stage-2 pi: T1 0-1000 us, T2R 0-15 us (f_virt 1 MHz), echo 0-40 us;
    # 3 back-to-back runs (the SESSION coherence group's 1000 would loop), ~4 min each
    "3": (
        (1,),
        [
            R.t1_t2r_t2e(
                repetitions=3,
                t1_step=10,
                t1_expts=100,
                t2_step=0.1,
                t2_expts=150,
                f_virt_mhz=1.0,
                relax_delay=1500,
                t2e_max_us=40,
                t2e_expts=81,
                t2e_relax_delay=1500,
            )
        ],
    ),
    # Q1 charge dispersion: spectroscopy at each bias of the SESSION charge grid (0-9 mV) +
    # splitting fit, ~16 min (offset-charge jumps ~3/h: run it twice). Gain from stage 1.
    "4": ((1,), [R.charge_sweep(reps=20, rounds=5, gain=1000)]),
    # Q6: line at 3162 MHz (zone 1) and drive strength, then Rabi at the device sigma (0.04 us)
    "5": (
        (6,),
        [
            R.spec_gain_length_sweep(
                sweep_lengths=(20,),
                sweep_gains=(10, 30, 100, 300),
                spec_span=5,
                spec_num_points=201,
                reps=20,
                rounds=5,
                relax_delay=2000,
            ),
            R.amplitude_rabi(
                max_gain=16000,
                number_of_steps=101,
                reps=20,
                rounds=10,
                relax_delay=1500,
                fit=True,
            ),
        ],
    ),
    # Q3 (optional): search 2212-2812 MHz around the extrapolated 2470, 0.5 MHz steps, ~4 min
    "6": (
        (3,),
        [
            R.two_tone_spec(
                gain=300,
                qubit_length=20,
                spec_span=300,
                spec_num_points=1201,
                reps=20,
                rounds=5,
                relax_delay=2000,
            )
        ],
    ),
}


# ── 4. QUBIT LOOP (optional): the whole PLAN on each qubit in turn, round after round ──
# Set LOOP_QUBITS to e.g. (1, 2, 3, 4): PLAN runs on Q1 (readout = pulse = Q1), then Q2, ...,
# then the round starts again. SESSION.qubit_readout / qubit_pulse are then ignored. In a looped
# undriven_single_shot keep repeat small (the loop repeats; RAM is freed between visits) and
# plot_disp=False.
# LOOP_QUBITS = (1,)  # Q1 resonator, sweep after sweep in the live window (PLAN above)
LOOP_QUBITS = None  # undriven_readout_optimize runs once, on SESSION.qubit_readout (Q1)
LOOP_CYCLES = None  # until Ctrl-C
# LOOP_QUBITS = (1, 3, 5, 6)  # None: plain run(SESSION, PLAN)
# LOOP_CYCLES = 1_000_000  # rounds over LOOP_QUBITS; None = until Ctrl-C


# ── 5. BIAS SWEEP (optional): the whole PLAN at each charge bias, pass after pass ──
# One connect per bias (SESSION with bias_v = v): the yoko ramps there, waits BIAS_SETTLE_S,
# then every step runs; each file's json records the bias as current_voltage.
# None: no sweep. Takes precedence over LOOP_QUBITS.
# Q6 (2026-11-05): does the 0.43 MHz Ramsey beat vary periodically with bias (parity)?
# 0-10 mV in 0.5 mV steps, ~2 periods if the dispersion period is ~4-5 mV; ~25 min per pass.
BIAS_SWEEP_V = None  # [V]
# BIAS_SWEEP_V = tuple(round(0.0005 * k, 4) for k in range(11))  # [V]
BIAS_SETTLE_S = 1.0  # [s] after each ramp, before the first step
BIAS_PASSES = 1  # repeat the grid to tell bias dependence from offset-charge jumps


def run_bias_sweep(session, plan, voltages, settle_s=0.0, passes=1, dry_run=False):
    """run(session with bias_v = v, plan) for v in voltages, `passes` times; settle_s [s] after
    the ramp (connect) and before the first step. dry_run: each bias on the fakes."""
    for p in range(1, passes + 1):
        for i, v in enumerate(voltages, 1):
            print(
                f"\n[session] ===== bias sweep: pass {p}/{passes}, {i}/{len(voltages)}: {v} V "
                f"{time.strftime('%Y-%m-%d %H:%M:%S')} ====="
            )
            s = dataclasses.replace(session, bias_v=v)
            if dry_run:
                run(s, plan, dry_run=True)
                continue
            ctx = connect(s)  # ramps the yoko to v
            try:
                time.sleep(settle_s)
                for step in plan:
                    run_step(ctx, step)
            finally:
                ctx.yoko.close()


def final_stage(argv):
    """(qubits, plan) of FINAL_STAGES[N] for `--stage N` in argv, else None."""
    if "--stage" not in argv:
        return None
    i = argv.index("--stage") + 1
    key = argv[i] if i < len(argv) else None
    if key not in FINAL_STAGES:
        raise SystemExit(f"--stage {key}: choose one of {', '.join(FINAL_STAGES)}")
    return FINAL_STAGES[key]


if __name__ == "__main__":
    dry = "--dry-run" in sys.argv[1:]
    stage = final_stage(sys.argv[1:])
    if stage is not None:
        qubits, plan = stage
        run_qubit_loop(SESSION, plan, qubits, cycles=1, dry_run=dry)
    elif BIAS_SWEEP_V:
        run_bias_sweep(SESSION, PLAN, BIAS_SWEEP_V, BIAS_SETTLE_S, BIAS_PASSES, dry_run=dry)
    elif LOOP_QUBITS:
        run_qubit_loop(SESSION, PLAN, LOOP_QUBITS, cycles=LOOP_CYCLES, dry_run=dry)
    else:
        run(SESSION, PLAN, dry_run=dry)
