"""Charge-dispersion runs (quasi-CW two-tone, quasi-CW and Ramsey)."""

import os

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis.iq import kmeans_split, project_iq_signal
from qicklab.analysis.modified_ramsey import analyze_modified_ramsey_record
from qicklab.analysis.plotting import iq_separator_geometry, plot_separator, set_iq_limits
from qicklab.analysis.readout import calibrate_readout_from_record
from qicklab.analysis.spectroscopy import (
    MIN_PARTNER_SNR,
    choose_two_tone_freqs_from_lorentz_or_peaks,
    save_two_tone_plot,
)
from qicklab.core.experiment import finish
from qicklab.core.io import save_cycle_summary, save_record, timestamp
from qicklab.experiments.charge_dispersion import ChargeDispersion, ChargeDispersionQuasiCW
from qicklab.experiments.qubit_spec import QubitSpecSliceFF
from qicklab.hardware.yoko import bias_held, ramp_to
from qicklab.runs.charge_sweep import choose_next_voltage


# KMeans blob gate of the quasi-CW g/e split, as modified_ramsey_control's: below it the
# record is one blob, every shot is 0 and there is no parity analysis.
MIN_BLOB_SNR = 2.0
# Fewer samples than this per expected parity dwell and the record cannot resolve the
# dwells (docs/experiments/charge_dispersion.md#analysis): warn, never refuse.
MIN_SAMPLES_PER_DWELL = 10


def qcw_parity_analysis(raw_i, raw_q, rep_period_us, blob_snr, params, out_dir, base_name, tag):
    """Parity analysis of one quasi-CW record (docs/experiments/charge_dispersion.md#analysis).

    The shots are raw accumulator sums with no SingleShot calibration on their scale, so the
    readout is self-calibrated from the record (calibrate_readout_from_record) and the record
    goes through analyze_modified_ramsey_record with the mapping P(e | parity) FITTED,
    seeded at (w_e / 2, 3 w_e / 2) around the record's mean P(e) = w_e, never calibrated.
    dt is the program's scheduled rep period. Returns a dict (rep_period_us,
    samples_per_expected_dwell, blob_snr, feasibility_warning, analysed, reason, summary);
    an analysis error is reported in ``reason``, never raised, so the record is always saved.
    """
    expected_dwell_s = params.get("expected_parity_dwell_ms", 2.5) * 1e-3
    dt_s = rep_period_us * 1e-6
    out = {
        "rep_period_us": float(rep_period_us),
        "samples_per_expected_dwell": float(expected_dwell_s / dt_s),
        "blob_snr": None if blob_snr is None else float(blob_snr),
        "feasibility_warning": None,
        "analysed": False,
        "reason": None,
        "summary": None,
    }
    if out["samples_per_expected_dwell"] < MIN_SAMPLES_PER_DWELL:
        out["feasibility_warning"] = (
            f"{out['samples_per_expected_dwell']:.2f} samples per expected "
            f"{expected_dwell_s * 1e3:g} ms parity dwell (rep period {rep_period_us:.1f} us) "
            f"< {MIN_SAMPLES_PER_DWELL}: the record cannot resolve parity dwells; shorten "
            "relax_delay and use active reset"
        )
        print(f"[{tag}] WARNING: {out['feasibility_warning']}")
    if not (blob_snr is not None and blob_snr >= MIN_BLOB_SNR):
        out["reason"] = (
            f"g/e blobs not resolved (KMeans blob SNR {out['blob_snr']} < {MIN_BLOB_SNR}): "
            "no self-calibration, no parity analysis"
        )
        print(f"[{tag}] {out['reason']}")
        return out
    try:
        calibration = calibrate_readout_from_record(raw_i, raw_q)
        w_e = calibration["w_e"]
        seed = (max(0.005, 0.5 * w_e), min(0.99, max(0.015, 1.5 * w_e)))
        result = analyze_modified_ramsey_record(
            raw_i,
            raw_q,
            dt_s,
            calibration,
            expected_dwell_s=expected_dwell_s,
            mapping_probabilities=seed,
            mapping_probabilities_calibrated=False,
            fit_mapping=True,
            mapping_seed_source="self-calibrated: record mean P(e) split 1:3",
            out_dir=out_dir,
            base_name=base_name,
        )
    except Exception as exc:  # never lose the record to its analysis
        out["reason"] = f"parity analysis failed: {type(exc).__name__}: {exc}"
        print(f"[{tag}] {out['reason']}")
        return out
    summary = result["summary"]
    out["analysed"] = True
    out["summary"] = summary
    print(
        f"[{tag}] parity HMM: identifiable={summary['identifiable']}, "
        f"gamma={summary['gamma01_hz']:.1f} +/- {summary['gamma01_err_hz']:.1f} Hz, "
        f"fitted P(e|parity)=({summary['mapping_p_e_state0_fit']:.3f}, "
        f"{summary['mapping_p_e_state1_fit']:.3f}), {len(summary['warnings'])} warnings"
    )
    return out


def run_two_tone_charge_dispersion_quasicw(
    ctx, TwoToneChargeDispersion_params, Spec_relevant_params, ChargeDispersion_params
):
    cfg = ctx.working_config()
    save_dir = os.path.join(ctx.outerFolder, "TwoToneChargeDispersion")
    os.makedirs(save_dir, exist_ok=True)

    df_required = TwoToneChargeDispersion_params["df"]
    dV = TwoToneChargeDispersion_params["dV"]
    voltage_min = max(0.0, TwoToneChargeDispersion_params["voltage_min"])
    voltage_max = TwoToneChargeDispersion_params["voltage_max"]
    max_tries = TwoToneChargeDispersion_params["max_voltage_tries"]
    num_cycles = TwoToneChargeDispersion_params["num_cycles"]

    current_voltage = float(ctx.yoko.query(":SOUR:LEV?"))
    direction = +1
    held = bias_held(
        ctx.yoko,
        "TwoToneChargeDispersion",
        f"up to {max_tries} spectra per cycle in time at this bias, no voltage steps",
    )

    cycle_summary = []

    for cycle_idx in range(num_cycles):
        print(f"\n================ Cycle {cycle_idx + 1}/{num_cycles} ================")

        success = False
        chosen_probe_freq = None
        chosen_peak_sep = None

        for attempt_idx in range(max_tries):
            print(
                f"[TwoToneChargeDispersion] Cycle {cycle_idx + 1}/{num_cycles}, "
                f"attempt {attempt_idx + 1}/{max_tries}, V={current_voltage:.6f} V"
            )

            cfg["current_voltage"] = current_voltage
            cfg["reps"] = TwoToneChargeDispersion_params["reps"]
            cfg["rounds"] = TwoToneChargeDispersion_params["rounds"]
            cfg["Gauss"] = TwoToneChargeDispersion_params["Gauss"]
            cfg["relax_delay"] = TwoToneChargeDispersion_params["relax_delay"]

            if cfg["Gauss"]:
                cfg["sigma"] = TwoToneChargeDispersion_params["sigma"]
                cfg["qubit_gain"] = TwoToneChargeDispersion_params["gain"]

            cfg["qubit_length"] = TwoToneChargeDispersion_params["qubit_length"]
            cfg["SpecSpan"] = TwoToneChargeDispersion_params["SpecSpan"]
            cfg["SpecNumPoints"] = TwoToneChargeDispersion_params["SpecNumPoints"]
            cfg["step"] = 2 * cfg["SpecSpan"] / cfg["SpecNumPoints"]
            cfg["start"] = ctx.qubit_frequency_center - cfg["SpecSpan"]
            cfg["expts"] = cfg["SpecNumPoints"]

            Instance_specSlice = QubitSpecSliceFF(
                path="TwoToneChargeDispersion",
                cfg=cfg,
                soc=ctx.soc,
                soccfg=ctx.soccfg,
                outerFolder=ctx.outerFolder,
            )
            data_specSlice = QubitSpecSliceFF.acquire(Instance_specSlice)
            finish(
                QubitSpecSliceFF,
                Instance_specSlice,
                data_specSlice,
                plotDisp=False,
                figNum=2,
                min_sep=Spec_relevant_params["min_sep_MHz"],
                fit_window_mhz=Spec_relevant_params["fit_window_mhz"],
                prominent_ratio=Spec_relevant_params["prominent_ratio"],
            )

            x_pts = np.array(data_specSlice["data"]["x_pts"])
            avgi = np.array(data_specSlice["data"]["avgi"][0][0])
            avgq = np.array(data_specSlice["data"]["avgq"][0][0])
            avgamp0 = project_iq_signal(avgi, avgq)

            freq_choice = choose_two_tone_freqs_from_lorentz_or_peaks(
                data_specSlice,
                min_sep_mhz=Spec_relevant_params["min_sep_MHz"],
                min_partner_snr=TwoToneChargeDispersion_params.get(
                    "min_partner_snr", MIN_PARTNER_SNR
                ),
            )

            peak_info = freq_choice["peak_info_raw"]
            peak_info["peak_freqs"] = freq_choice["freqs"]
            peak_info["peak_sep"] = freq_choice["peak_sep"]
            peak_info["source"] = freq_choice["source"]

            save_base = save_two_tone_plot(
                x_pts=x_pts,
                avgi=avgi,
                avgq=avgq,
                avgamp0=avgamp0,
                peak_info=peak_info,
                attempt_idx=attempt_idx + cycle_idx * max_tries,
                save_dir=save_dir,
                current_voltage=current_voltage,
            )

            with open(save_base + "_summary.txt", "w") as f:
                f.write(f"cycle_idx: {cycle_idx}\n")
                f.write(f"attempt_idx: {attempt_idx}\n")
                f.write(f"current_voltage: {current_voltage:.9f}\n")
                f.write(f"peak_freqs: {peak_info['peak_freqs']}\n")
                f.write(f"peak_vals: {peak_info['peak_vals']}\n")
                f.write(f"peak_sep: {peak_info['peak_sep']}\n")
                f.write(f"df_required: {df_required}\n")

            center_peak_tol_mhz = TwoToneChargeDispersion_params.get("center_peak_tol_mhz", 0.05)

            peak_freqs = np.asarray(peak_info.get("peak_freqs", []), dtype=float)

            highest_peak_freq = None
            highest_peak_is_centered = False

            if len(peak_freqs) > 0:
                # Use the largest response in avgamp0 as the "highest peak".
                peak_indices = [int(np.argmin(np.abs(x_pts - f))) for f in peak_freqs]
                peak_heights = np.asarray([avgamp0[idx] for idx in peak_indices])
                highest_peak_freq = float(peak_freqs[int(np.argmax(peak_heights))])

                highest_peak_is_centered = (
                    abs(highest_peak_freq - ctx.qubit_frequency_center) <= center_peak_tol_mhz
                )

            if highest_peak_is_centered:
                # Calibration/centered mode: run quasi-CW on the centered strongest peak.
                chosen_probe_freq = highest_peak_freq
                chosen_peak_sep = (
                    float(peak_info["peak_sep"]) if peak_info["peak_sep"] is not None else 0.0
                )

                print(
                    f"[TwoToneChargeDispersion] Cycle {cycle_idx + 1}: centered highest peak found, "
                    f"highest_peak={highest_peak_freq:.6f} MHz, "
                    f"center={ctx.qubit_frequency_center:.6f} MHz, "
                    f"|diff|={abs(highest_peak_freq - ctx.qubit_frequency_center):.6f} MHz <= "
                    f"{center_peak_tol_mhz:.6f} MHz. Running quasi-CW with "
                    f"probe_freq={chosen_probe_freq:.6f} MHz"
                )

                success = True
                break

            elif peak_info["peak_sep"] is not None and peak_info["peak_sep"] >= df_required:
                # Normal mode: require two sufficiently separated peaks.
                if TwoToneChargeDispersion_params["use_upper_peak"]:
                    chosen_probe_freq = float(np.max(peak_info["peak_freqs"]))
                else:
                    chosen_probe_freq = float(np.min(peak_info["peak_freqs"]))

                chosen_peak_sep = float(peak_info["peak_sep"])

                print(
                    f"[TwoToneChargeDispersion] Cycle {cycle_idx + 1}: separated peaks found, "
                    f"peak separation = {chosen_peak_sep:.6f} MHz, "
                    f"probe_freq = {chosen_probe_freq:.6f} MHz"
                )

                success = True
                break

            if held:
                continue

            next_voltage, direction = choose_next_voltage(
                current_v=current_voltage,
                dv=dV,
                vmin=voltage_min,
                vmax=voltage_max,
                direction=direction,
            )

            if abs(next_voltage - current_voltage) < 1e-15:
                print("[TwoToneChargeDispersion] Voltage step stalled at bounds.")
                break

            ramp_to(ctx.yoko, next_voltage)
            current_voltage = next_voltage

        if not success:
            print(
                f"[TwoToneChargeDispersion] Cycle {cycle_idx + 1}: failed to find sufficient peak separation."
            )
            cycle_summary.append(
                {
                    "cycle_idx": cycle_idx,
                    "success": False,
                    "final_voltage": current_voltage,
                    "chosen_probe_freq": None,
                    "peak_sep": None,
                }
            )
            continue

        ChargeDispersion_params["probe_freq"] = chosen_probe_freq

        cfg["current_voltage"] = current_voltage
        cfg["reps"] = TwoToneChargeDispersion_params["qcw_repetitions"]
        cfg["rounds"] = 1
        cfg["Gauss"] = Spec_relevant_params["Gauss"]
        cfg["relax_delay"] = TwoToneChargeDispersion_params["qcw_relax_delay"]

        if cfg["Gauss"]:
            cfg["sigma"] = Spec_relevant_params["sigma"]
            cfg["qubit_gain"] = Spec_relevant_params["gain"]

        cfg["SpecNumPoints"] = 1
        cfg["SpecSpan"] = 0
        cfg["step"] = 0
        cfg["start"] = ChargeDispersion_params["probe_freq"]
        cfg["expts"] = 1

        Instance_qcw = ChargeDispersionQuasiCW(
            path="TwoToneChargeDispersion",
            cfg=cfg,
            soc=ctx.soc,
            soccfg=ctx.soccfg,
            outerFolder=ctx.outerFolder,
        )

        data_qcw = Instance_qcw.acquire(load_pulses=True, print_time=True)

        raw_i = np.ravel(np.array(data_qcw["data"]["raw_i"]))
        raw_q = np.ravel(np.array(data_qcw["data"]["raw_q"]))
        iq = np.column_stack([raw_i, raw_q])
        binary_states, c0, c1, normal, midpoint, scores, blob_snr = kmeans_split(
            iq, min_blob_snr=MIN_BLOB_SNR
        )

        rep_period_us = Instance_qcw.prog.scheduled_rep_period_us()
        elapsed_s = np.arange(len(raw_i)) * rep_period_us * 1e-6

        base = os.path.join(save_dir, f"Cycle_{cycle_idx:03d}_QuasiCW_{timestamp()}")
        parity = qcw_parity_analysis(
            raw_i,
            raw_q,
            rep_period_us,
            blob_snr,
            TwoToneChargeDispersion_params,
            save_dir,
            os.path.basename(base) + "_parity",
            "TwoToneChargeDispersion",
        )

        xlim, ylim, I_line, Q_line = iq_separator_geometry(raw_i, raw_q, midpoint, normal)

        plt.figure(figsize=(6, 6))
        plt.plot(raw_i, raw_q, ".", alpha=0.35, label="IQ data")
        plt.plot(c0[0], c0[1], "o", markersize=10, label="Blob center 0")
        plt.plot(c1[0], c1[1], "o", markersize=10, label="Blob center 1")
        plot_separator(midpoint, I_line, Q_line)
        plt.xlabel("I")
        plt.ylabel("Q")
        plt.title(
            f"Cycle {cycle_idx + 1}: QuasiCW IQ, V={current_voltage:.6f} V, "
            f"probe={chosen_probe_freq:.6f} MHz"
        )
        set_iq_limits(xlim, ylim)
        plt.legend()
        plt.tight_layout()
        plt.savefig(base + "_iq_separator.png", dpi=300, bbox_inches="tight")
        plt.close()

        plt.figure(figsize=(6, 6))
        plt.plot(
            raw_i[binary_states == 0], raw_q[binary_states == 0], ".", alpha=0.5, label="State 0"
        )
        plt.plot(
            raw_i[binary_states == 1], raw_q[binary_states == 1], ".", alpha=0.5, label="State 1"
        )
        plot_separator(midpoint, I_line, Q_line)
        plt.xlabel("I")
        plt.ylabel("Q")
        plt.title(f"Cycle {cycle_idx + 1}: QuasiCW IQ labeled")
        set_iq_limits(xlim, ylim)
        plt.legend()
        plt.tight_layout()
        plt.savefig(base + "_iq_labeled.png", dpi=300, bbox_inches="tight")
        plt.close()

        amps = np.abs(raw_i + 1j * raw_q) ** 2
        plt.figure(figsize=(10, 4))
        plt.plot(elapsed_s, amps, "-", linewidth=1)
        plt.xlabel("Time since start (s)")
        plt.ylabel("Amplitude$^2$")
        plt.title(f"Cycle {cycle_idx + 1}: Amplitude over time")
        plt.tight_layout()
        plt.savefig(base + "_amplitude_vs_time.png", dpi=300, bbox_inches="tight")
        plt.close()

        plt.figure(figsize=(10, 4))
        plt.step(elapsed_s, binary_states, where="post", linewidth=1.5)
        plt.plot(elapsed_s, binary_states, "o", markersize=2)
        plt.xlabel("Time since start (s)")
        plt.ylabel("assigned g/e (not parity)")
        plt.yticks([0, 1])
        plt.ylim(-0.1, 1.1)
        plt.title(f"Cycle {cycle_idx + 1}: QuasiCW binary trace")
        plt.tight_layout()
        plt.savefig(base + "_binary.png", dpi=300, bbox_inches="tight")
        plt.close()

        save_record(
            base,
            cfg,
            Instance_qcw,
            elapsed_s=np.array(elapsed_s),
            raw_i=np.array(raw_i),
            raw_q=np.array(raw_q),
            scores=np.array(scores),
            binary_states=np.array(binary_states),
            centers=np.array([c0, c1]),
            midpoint=np.array(midpoint),
            normal=np.array(normal),
            chosen_probe_freq=np.array(chosen_probe_freq),
            final_voltage=np.array(current_voltage),
            peak_sep=np.array(chosen_peak_sep),
            cycle_idx=np.array(cycle_idx),
            config=np.array(cfg, dtype=object),
            rep_period_us=np.array(rep_period_us),
            blob_snr=np.array(np.nan if blob_snr is None else blob_snr),
            parity_analysis=np.array(parity, dtype=object),
        )

        cycle_summary.append(
            {
                "cycle_idx": cycle_idx,
                "success": True,
                "final_voltage": current_voltage,
                "chosen_probe_freq": chosen_probe_freq,
                "peak_sep": chosen_peak_sep,
            }
        )

    save_cycle_summary(save_dir, cycle_summary)


def run_charge_dispersion_quasicw(ctx, ChargeDispersion_params, Spec_relevant_params):
    cfg = ctx.working_config()
    cfg["reps"] = ChargeDispersion_params["repetitions"]
    cfg["rounds"] = 1
    cfg["Gauss"] = Spec_relevant_params["Gauss"]
    cfg["relax_delay"] = ChargeDispersion_params["relax_delay"]

    if cfg["Gauss"]:
        cfg["sigma"] = Spec_relevant_params["sigma"]
        cfg["qubit_gain"] = Spec_relevant_params["gain"]

    # one-frequency mode
    cfg["SpecNumPoints"] = 1
    cfg["SpecSpan"] = 0
    cfg["step"] = 0
    cfg["start"] = ChargeDispersion_params["probe_freq"]
    cfg["expts"] = 1

    Instance_specSlice = ChargeDispersionQuasiCW(
        path="ChargeDispersion",
        cfg=cfg,
        soc=ctx.soc,
        soccfg=ctx.soccfg,
        outerFolder=ctx.outerFolder,
    )

    data_specSlice = Instance_specSlice.acquire(load_pulses=True, print_time=True)

    x_pts = np.array(data_specSlice["data"]["x_pts"])

    raw_i = np.ravel(np.array(data_specSlice["data"]["raw_i"]))
    raw_q = np.ravel(np.array(data_specSlice["data"]["raw_q"]))
    iq = np.column_stack([raw_i, raw_q])
    binary_amps, c0, c1, normal, midpoint, scores, blob_snr = kmeans_split(
        iq, min_blob_snr=MIN_BLOB_SNR
    )

    amps = np.abs(raw_i + 1j * raw_q) ** 2
    rep_period_us = Instance_specSlice.prog.scheduled_rep_period_us()
    elapsed_s = np.arange(len(raw_i)) * rep_period_us * 1e-6

    save_dir = os.path.join(ctx.outerFolder, "ChargeDispersion")
    os.makedirs(save_dir, exist_ok=True)
    base = os.path.join(save_dir, f"ChargeDispersionQuasiCW_{timestamp()}")
    parity = qcw_parity_analysis(
        raw_i,
        raw_q,
        rep_period_us,
        blob_snr,
        ChargeDispersion_params,
        save_dir,
        os.path.basename(base) + "_parity",
        "ChargeDispersionQuasiCW",
    )

    xlim, ylim, I_line, Q_line = iq_separator_geometry(raw_i, raw_q, midpoint, normal)

    # shown, never saved
    plt.figure(figsize=(6, 6))
    plt.plot(raw_i, raw_q, ".", alpha=0.35, label="IQ data")
    plt.plot(c0[0], c0[1], "o", markersize=10, label="Blob center 0")
    plt.plot(c1[0], c1[1], "o", markersize=10, label="Blob center 1")
    plot_separator(midpoint, I_line, Q_line)
    plt.xlabel("I")
    plt.ylabel("Q")
    plt.title("ChargeDispersionQuasiCW IQ blobs with straight-line separator")
    set_iq_limits(xlim, ylim)
    plt.legend()
    plt.tight_layout()
    plt.show()

    plt.figure(figsize=(6, 6))
    plt.plot(raw_i[binary_amps == 0], raw_q[binary_amps == 0], ".", alpha=0.5, label="State 0")
    plt.plot(raw_i[binary_amps == 1], raw_q[binary_amps == 1], ".", alpha=0.5, label="State 1")
    plt.plot(c0[0], c0[1], "o", markersize=10)
    plt.plot(c1[0], c1[1], "o", markersize=10)
    plot_separator(midpoint, I_line, Q_line)
    plt.xlabel("I")
    plt.ylabel("Q")
    plt.title("IQ blobs colored by straight-line separation")
    plt.legend()
    plt.tight_layout()
    plt.savefig(base + "_iq_blobs_labeled.png", dpi=300, bbox_inches="tight")
    plt.show()
    plt.close()

    plt.figure(figsize=(7, 5))
    plt.hist(scores, bins=100, alpha=0.7)
    plt.axvline(0.0, linestyle="--", linewidth=2, label="Decision boundary")
    plt.xlabel("Signed distance from separator")
    plt.ylabel("Counts")
    plt.title("Separator score histogram")
    plt.legend()
    plt.tight_layout()
    plt.savefig(base + "_separator_score_hist.png", dpi=300, bbox_inches="tight")
    plt.show()
    plt.close()

    plt.figure(figsize=(10, 4))
    plt.plot(elapsed_s, binary_amps, "-", linewidth=1.5)
    plt.xlabel("Time since start (s)")
    plt.ylabel("assigned g/e (not parity)")
    plt.yticks([0, 1])
    plt.ylim(-0.1, 1.1)
    plt.title("ChargeDispersionQuasiCW binary trace")
    plt.tight_layout()
    plt.savefig(base + "_binary.png", dpi=300, bbox_inches="tight")
    plt.close()

    save_record(
        base,
        cfg,
        Instance_specSlice,
        elapsed_s=np.array(elapsed_s),
        raw_i=np.array(raw_i),
        raw_q=np.array(raw_q),
        amps=np.array(amps),
        scores=np.array(scores),
        binary_amps=np.array(binary_amps),
        centers=np.array([c0, c1]),
        midpoint=np.array(midpoint),
        normal=np.array(normal),
        x_pts=np.array(x_pts),
        config=np.array(cfg, dtype=object),
        rep_period_us=np.array(rep_period_us),
        blob_snr=np.array(np.nan if blob_snr is None else blob_snr),
        parity_analysis=np.array(parity, dtype=object),
    )


def run_charge_dispersion_ramsey(ctx, T1T2_params, ChargeDispersion_params):
    cfg = ctx.working_config()
    repetitions = T1T2_params["repetitions"]
    for _ in range(repetitions):
        cd_cfg = {
            "df": ChargeDispersion_params["df"],
            "reps": 1,
            "rounds": 1,
            "pi2_gain": ctx.pi2_gain,
            "sigma": ctx.qubit_sigma,
            "flattop_length": ctx.qubit_flattop,
            "f_ge": ctx.qubit_frequency_center,
            "relax_delay": ChargeDispersion_params["relax_delay"],
            "Qubit_number": ctx.Qubit_Readout,
        }

        config_cd = cfg | cd_cfg
        iCD = ChargeDispersion(
            path="ChargeDispersion",
            cfg=config_cd,
            soc=ctx.soc,
            soccfg=ctx.soccfg,
            outerFolder=ctx.outerFolder,
        )
        dCD = ChargeDispersion.acquire(iCD)
        finish(ChargeDispersion, iCD, dCD, plotDisp=True, figNum=5)
