import os
import time

import matplotlib.pyplot as plt
import numpy as np
from qick import AveragerProgram
from tqdm.notebook import tqdm

from qicklab.analysis.fitting import fit_hanger_transmission, hanger_startpoint
from qicklab.core.acquisition import acquire_with_retry
from qicklab.core.experiment import ExperimentClass
from qicklab.core.readout import cover_readout_window


class CavitySpecFFProg(AveragerProgram):
    def initialize(self):
        cfg = self.cfg
        self.declare_gen(
            ch=cfg["res_ch"], nqz=cfg["nqz"], mixer_freq=cfg["mixer_freq"], ro_ch=cfg["ro_chs"][0]
        )
        cover_readout_window(self, cfg)
        for ch in cfg["ro_chs"]:
            self.declare_readout(
                ch=ch,
                length=self.readout_window_cycles[ch],
                freq=cfg["pulse_freq"],
                gen_ch=cfg["res_ch"],
            )
        freq = self.freq2reg(cfg["pulse_freq"], gen_ch=cfg["res_ch"], ro_ch=cfg["ro_chs"][0])
        self.set_pulse_registers(
            ch=cfg["res_ch"],
            style="const",
            freq=freq,
            phase=0,
            gain=cfg["pulse_gain"],
            length=self.readout_tone_cycles,
        )
        self.synci(200)

    def body(self):
        self.sync_all(200)
        self.measure(
            pulse_ch=self.cfg["res_ch"],
            adcs=self.cfg["ro_chs"],
            adc_trig_offset=self.adc_trig_offset_cycles,
            wait=True,
            syncdelay=self.us2cycles(10),
        )
        self.sync_all(self.us2cycles(self.cfg["cav_relax_delay"]))


class CavitySpecFF(ExperimentClass):
    """Resonator transmission vs probe frequency (one program per point), optional hanger fit.

    Sweep, fit and outputs: docs/experiments/transmission_fit.md.

    live (constructor argument, a LiveTransmissionLink): send every point to the live
    transmission window as it is measured, and the hanger fit after display()
    (docs/experiments/transmission_fit.md#live-plot). None: off; the measurement, its cfg and
    its files are the same either way.
    """

    live = None

    def __init__(
        self,
        soc=None,
        soccfg=None,
        path="",
        outerFolder="",
        prefix="data",
        cfg=None,
        config_file=None,
        progress=None,
        live=None,
    ):
        super().__init__(
            soc=soc,
            soccfg=soccfg,
            path=path,
            outerFolder=outerFolder,
            prefix=prefix,
            cfg=cfg,
            config_file=config_file,
            progress=progress,
        )
        if live is not None:
            self.live = live

    def acquire(self, progress=False, debug=False):
        fpts = np.linspace(
            self.cfg["pulse_freq"] - self.cfg["TransSpan"],
            self.cfg["pulse_freq"] + self.cfg["TransSpan"],
            self.cfg["TransNumPoints"],
        )
        results = []
        start = time.time()
        live = self._live_start(fpts)
        # with the live plot on, the wall clock [unix s] of every point is saved too
        stamps = ([], []) if self.live is not None else None
        try:
            for f in tqdm(fpts, position=0, disable=True):
                self.cfg["pulse_freq"] = f
                if stamps is not None:
                    stamps[0].append(time.time())
                # One program per point: retry the stale-shot-counter race
                # (docs/concepts/averaging.md#the-stale-shot-counter-race).
                results.append(
                    acquire_with_retry(
                        lambda: CavitySpecFFProg(self.soccfg, self.cfg),
                        self.soc,
                        label=f"CavitySpecFF f={f:.4f} MHz",
                        load_pulses=True,
                        readouts_per_experiment=1,
                    )
                )
                if stamps is not None:
                    stamps[1].append(time.time())
                if live is not None:
                    live = self._live_point(live, len(results) - 1, results[-1])
        except BaseException as err:
            if live is not None:
                live.send(dict(kind="stop", reason=f"aborted: {err!r}", wall=time.time()))
            raise
        if live is not None:
            live.send(dict(kind="stop", reason="done", n=len(results), wall=time.time()))
        print(f"Time: {time.time() - start}")
        results = np.transpose(results)
        data = {"config": self.cfg, "data": {"results": results, "fpts": fpts}}
        if stamps is not None:
            # point k was averaged between point_wall_start[k] and point_wall_end[k] (unix s;
            # a retried point spans its retries): lines a point up with an external event
            data["data"]["point_wall_start"] = np.asarray(stamps[0], dtype=float)
            data["data"]["point_wall_end"] = np.asarray(stamps[1], dtype=float)
        self.data = data

        sig = data["data"]["results"][0][0][0] + 1j * data["data"]["results"][0][0][1]
        avgamp0 = np.abs(sig)
        peak_loc = np.argmin(avgamp0)
        self.peakFreq_min = data["data"]["fpts"][peak_loc]
        peak_loc = np.argmax(avgamp0)
        self.peakFreq_max = data["data"]["fpts"][peak_loc]

        return data

    # The live hooks never raise: a failure switches the live plot off for this sweep, the
    # measurement goes on.

    def _live_start(self, fpts):
        """The live link (started, told the sweep grid) or None when the live plot is off."""
        live = self.live
        if live is None:
            return None
        try:
            if hasattr(live, "ensure_started"):
                live.ensure_started()  # reopens a window closed by hand
            cfg = self.cfg
            fname = str(self.fname)
            live.send(
                dict(
                    kind="start",
                    label=os.path.basename(fname).replace("_data.h5", ""),
                    fname=fname,
                    fpts_mhz=np.asarray(fpts, dtype=float),
                    lo_mhz=float(cfg.get("cavity_LO", 0.0)) / 1e6,
                    bias_v=cfg.get("current_voltage"),
                    reps=cfg.get("reps"),
                    rounds=cfg.get("rounds"),
                    gain=cfg.get("pulse_gain"),
                    wall=time.time(),
                )
            )
        except Exception as err:
            print(f"[live] transmission window switched off: {err!r}")
            return None
        return live

    @staticmethod
    def _live_point(live, i, result):
        """Send one point; returns the link, or None once sending failed."""
        try:
            # (avg_di, avg_dq) in the layout acquire() saves: [read][ro_ch][I/Q][freq]
            iq = np.transpose([result])[0][0]
            live.send(
                dict(kind="point", i=i, I=float(iq[0][0]), Q=float(iq[1][0]), wall=time.time())
            )
        except Exception as err:
            print(f"[live] transmission window switched off: {err!r}")
            return None
        return live

    def _live_fit(self, fit_result):
        """The display fit (or its failure) to the live window."""
        live = self.live
        if live is None:
            return
        try:
            msg = dict(kind="fit", failed=fit_result is None, wall=time.time())
            if fit_result is not None:
                d = self.data["data"]
                msg.update(
                    f_min_mhz=float(d["hanger_fit_min_freq_mhz"]),
                    f0_mhz=float(d["hanger_fit_f0_mhz"]),
                    kappa_mhz=float(d["hanger_fit_kappa_tot_mhz"]),
                    qint=float(d["hanger_fit_Qint"]),
                    qext=float(d["hanger_fit_Qext"]),
                )
            live.send(msg)
        except Exception as err:
            print(f"[live] transmission fit not sent: {err!r}")

    def display(self, data=None, plotDisp=False, figNum=1, fit=True, **kwargs):
        if data is None:
            data = self.data

        avgi = np.asarray(data["data"]["results"][0][0][0], dtype=float)
        avgq = np.asarray(data["data"]["results"][0][0][1], dtype=float)
        fpts = np.asarray(data["data"]["fpts"], dtype=float)  # MHz IF-style axis

        x_pts = (fpts + self.cfg["cavity_LO"] / 1e6) / 1e3  # GHz absolute axis
        sig = avgi + 1j * avgq
        amp = np.abs(sig)
        y_db = 20 * np.log10(amp)

        raw_min_idx = np.argmin(y_db)
        raw_min_freq_mhz = float(fpts[raw_min_idx])
        raw_min_freq_ghz = float(x_pts[raw_min_idx])
        raw_min_val_db = float(y_db[raw_min_idx])

        fit_result = None

        if fit:
            try:
                # [f0 = raw minimum, Qtot from span/10, Qext from the dip depth, asym 0,
                # offset = edge level]; the fit itself runs in (f0, Qint, Qext, asym, offset).
                startpoint = hanger_startpoint(fpts, y_db)

                fit_result = fit_hanger_transmission(freq=fpts, amp_db=y_db, startpoint=startpoint)

                popt = fit_result["popt"]
                perr = fit_result["perr"]

                f0_fit, Qtot_fit, Qext_fit, asym_fit, offset_fit = popt
                df0_fit, dQtot_fit, dQext_fit, dasym_fit, doffset_fit = perr
                Qint_fit = fit_result["Qint"]
                dQint_fit = fit_result["Qint_err"]
                # kappa/2pi in MHz: the hanger model's Lorentzian FWHM is |f0|/Qtot on the fit
                # axis (fpts, MHz). With a nonzero cavity_LO the Qs are relative to that IF axis,
                # not physical Qs, but |f0_fit|/Q is still the correct width in MHz.
                kappa_tot_mhz = abs(f0_fit) / Qtot_fit  # total linewidth
                kappa_ext_mhz = abs(f0_fit) / Qext_fit  # coupling (external) rate
                dkappa_tot_mhz = fit_result["kappa_tot_err"]  # full-covariance errors
                dkappa_ext_mhz = fit_result["kappa_ext_err"]

                x_fit_dense = np.linspace(np.min(fpts), np.max(fpts), 4000)
                y_fit_dense = fit_result["model"](x_fit_dense, *popt)
                fit_min_idx = np.argmin(y_fit_dense)
                fit_min_freq_mhz = float(x_fit_dense[fit_min_idx])
                fit_min_freq_ghz = float((fit_min_freq_mhz + self.cfg["cavity_LO"] / 1e6) / 1e3)
                fit_min_val_db = float(y_fit_dense[fit_min_idx])

                self.cfg["pulse_freq"] = fit_min_freq_mhz
                self.peakFreq_min = fit_min_freq_mhz

                data["data"]["hanger_fit_popt"] = np.asarray(popt)
                data["data"]["hanger_fit_perr"] = np.asarray(perr)
                data["data"]["hanger_fit_pcov"] = np.asarray(fit_result["pcov"])
                data["data"]["hanger_fit_f0_mhz"] = np.asarray(f0_fit)
                data["data"]["hanger_fit_min_freq_mhz"] = np.asarray(fit_min_freq_mhz)
                data["data"]["hanger_raw_min_freq_mhz"] = np.asarray(raw_min_freq_mhz)
                data["data"]["hanger_fit_Qtot"] = np.asarray(Qtot_fit)
                data["data"]["hanger_fit_Qext"] = np.asarray(Qext_fit)
                data["data"]["hanger_fit_Qint"] = np.asarray(Qint_fit)
                data["data"]["hanger_fit_kappa_tot_mhz"] = np.asarray(kappa_tot_mhz)
                data["data"]["hanger_fit_kappa_ext_mhz"] = np.asarray(kappa_ext_mhz)
                data["data"]["hanger_fit_Qtot_err"] = np.asarray(dQtot_fit)
                data["data"]["hanger_fit_Qext_err"] = np.asarray(dQext_fit)
                data["data"]["hanger_fit_Qint_err"] = np.asarray(dQint_fit)
                data["data"]["hanger_fit_kappa_tot_mhz_err"] = np.asarray(dkappa_tot_mhz)
                data["data"]["hanger_fit_kappa_ext_mhz_err"] = np.asarray(dkappa_ext_mhz)

                print("Hanger resonator fit:")
                print(
                    f"  raw minimum      = {raw_min_freq_mhz:.6f} MHz / {raw_min_freq_ghz:.9f} GHz, {raw_min_val_db:.3f} dB"
                )
                print(f"  fit f0 parameter = {f0_fit:.6f} ± {df0_fit:.6f} MHz")
                print(
                    f"  fit minimum      = {fit_min_freq_mhz:.6f} MHz / {fit_min_freq_ghz:.9f} GHz, {fit_min_val_db:.3f} dB"
                )
                print(f"  Qtot             = {Qtot_fit:.6e} ± {dQtot_fit:.6e}")
                print(f"  Qext             = {Qext_fit:.6e} ± {dQext_fit:.6e}")
                print(f"  Qint             = {Qint_fit:.6e} ± {dQint_fit:.6e}")
                print(
                    f"  kappa_tot/2pi    = {kappa_tot_mhz:.6f} ± {dkappa_tot_mhz:.6f} MHz (|f0|/Qtot)"
                )
                print(
                    f"  kappa_ext/2pi    = {kappa_ext_mhz:.6f} ± {dkappa_ext_mhz:.6f} MHz (|f0|/Qext)"
                )
                print(f"  asym             = {asym_fit:.6e} ± {dasym_fit:.6e}")
                print(f"  offset           = {offset_fit:.6e} ± {doffset_fit:.6e}")

            except Exception as err:
                print(f"Hanger fit failed: {err}")
                fit_result = None

        self.data = data
        if fit:
            self._live_fit(fit_result)

        # a fresh figure: one an earlier run left open (plotDisp under a non-blocking backend,
        # e.g. the previous qubit of run_qubit_loop) would otherwise be drawn over
        plt.close(figNum)
        fig = plt.figure(figNum)
        plt.plot(x_pts, avgi, ".-", color="Green", label="I")
        plt.plot(x_pts, avgq, ".-", color="Blue", label="Q")
        plt.plot(x_pts, amp, color="Magenta", label="Amp")
        plt.axvline(
            raw_min_freq_ghz,
            linestyle=":",
            color="blue",
            label=f"Raw min = {raw_min_freq_ghz:.9f} GHz",
        )
        plt.ylabel("a.u.")
        plt.xlabel("Cavity Frequency (GHz)")
        plt.title(self.iname)
        plt.legend()
        plt.tight_layout()
        plt.savefig(self.iname)

        if plotDisp:
            plt.show(block=True)
            plt.pause(0.1)
        else:
            fig.clf(True)
            plt.close(fig)

        if fit_result is not None:
            popt = fit_result["popt"]

            x_fit = np.linspace(np.min(fpts), np.max(fpts), 4000)
            y_fit = fit_result["model"](x_fit, *popt)

            x_plot = (fpts + self.cfg["cavity_LO"] / 1e6) / 1e3
            x_fit_plot = (x_fit + self.cfg["cavity_LO"] / 1e6) / 1e3

            fit_min_idx = np.argmin(y_fit)
            fit_min_freq_mhz = float(x_fit[fit_min_idx])
            fit_min_freq_ghz = float(x_fit_plot[fit_min_idx])
            fit_min_val_db = float(y_fit[fit_min_idx])

            plt.close(figNum + 1)  # fresh, as above
            fig = plt.figure(figNum + 1)
            plt.plot(
                x_plot,
                y_db,
                "o",
                label=f"Data | raw min = {raw_min_freq_ghz:.9f} GHz, {raw_min_val_db:.2f} dB",
            )
            plt.plot(
                x_fit_plot,
                y_fit,
                "-",
                linewidth=2,
                label=f"Fit | fit min = {fit_min_freq_ghz:.9f} GHz, {fit_min_val_db:.2f} dB",
            )
            plt.axvline(
                raw_min_freq_ghz,
                linestyle=":",
                color="blue",
                linewidth=2,
                label=f"Raw minimum = {raw_min_freq_ghz:.9f} GHz",
            )
            plt.axvline(
                fit_min_freq_ghz,
                linestyle=":",
                color="red",
                linewidth=2,
                label=f"Fit minimum = {fit_min_freq_ghz:.9f} GHz",
            )
            plt.xlabel("Cavity Frequency (GHz)")
            plt.ylabel("Transmission (dB)")
            plt.title("Transmission sweep with hanger fit")
            plt.legend()
            plt.tight_layout()
            plt.savefig(self.iname[:-4] + "_hanger_fit.png")

            if plotDisp:
                plt.show(block=True)
                plt.pause(0.1)
            else:
                fig.clf(True)
                plt.close(fig)

    def save_data(self, data=None):
        print(f"Saving {self.fname}")
        super().save_data(data=data["data"])
