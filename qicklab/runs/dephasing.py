"""Where the dephasing of a qubit comes from: photons in the readout mode, the noise spectrum."""

import numpy as np

from qicklab.core.experiment import finish
from qicklab.experiments.noise_spectrum import NoiseSpectrum
from qicklab.experiments.photon_dephasing import PhotonDephasing

RABI_FREQS = {"full": (0.1, 1.9, 10), "hourly": (0.11, 1.2, 2)}  # MHz: first, last, how many
DEFAULT_TONES = (-1.0, 0.0, 1.0)  # tone frequencies from the mode center, in units of kappa
DEFAULT_GAINS = (0.025, 0.05)  # tone gains as a share of the readout gain: a readout with 10 to 100
#                                photons gives tones of 0.006 to 0.25 photons


def _pulse_cfg(ctx, params):
    """Working cfg with the session's Gaussian qubit pulses."""
    return ctx.working_config(
        {
            "shots": int(params["shots"]),
            "relax_delay": float(params["relax_delay"]),
            "f_ge": ctx.qubit_frequency_center,
            "sigma": ctx.qubit_sigma,
            "pi_gain": ctx.qubit_gain,
            "pi2_gain": ctx.pi2_gain,
            "flattop_length": ctx.qubit_flattop,
        }
    )


def _run(cls, ctx, cfg, plot_disp):
    inst = cls(
        path=cls.__name__, outerFolder=ctx.outerFolder, cfg=cfg, soc=ctx.soc, soccfg=ctx.soccfg
    )
    data = inst.acquire()
    finish(cls, inst, data, plotDisp=plot_disp)
    ctx.soc.reset_gens()
    return data


def _list_of_times(name, values):
    values = np.atleast_1d(np.asarray(values, float))
    if not values.size or not np.all(values > 0):
        raise ValueError(f"{name} must be positive times in us, got {values}")
    return np.unique(values)


def run_photon_dephasing(ctx, PD_params):
    """2 chi, photons per tone power and the limit on thermal photons, from an echo with a weak
    tone on the readout mode. Returns the data dict. Keys: docs/experiments/photon_dephasing.md
    """
    cfg = _pulse_cfg(ctx, PD_params)
    kappa = PD_params["kappa_mhz"]
    if kappa is None or not kappa > 0:
        raise ValueError("photon_dephasing needs kappa_mhz, the linewidth from R.chi_shift")
    center, freqs = PD_params["tone_center"], PD_params["tone_freqs"]
    cfg["kappa_mhz"] = float(kappa)
    cfg["tone_center"] = float(cfg["pulse_freq"] if center is None else center)
    if freqs is None:
        freqs = cfg["tone_center"] + cfg["kappa_mhz"] * np.array(DEFAULT_TONES)
    cfg["tone_freqs"] = np.atleast_1d(np.asarray(freqs, float))
    gains = PD_params["tone_gains"]
    if gains is None:
        gains = cfg["pulse_gain"] * np.array(DEFAULT_GAINS)
    cfg["tone_gains"] = np.atleast_1d(np.asarray(gains, float))
    if not cfg["tone_gains"].size or not np.all(cfg["tone_gains"] > 0):
        raise ValueError("tone_gains must be positive; the echo without a tone is always added")
    cfg["times"] = _list_of_times("times", PD_params["times"])
    return _run(PhotonDephasing, ctx, cfg, PD_params["plot_disp"])


def run_noise_spectrum(ctx, NS_params):
    """T1, Hahn echo and either CPMG and XY trains or spin locks in one record: the noise spectrum,
    or the photon step. Returns the data dict. Keys: docs/experiments/noise_spectrum.md
    """
    cfg = _pulse_cfg(ctx, NS_params)
    rabi_freqs, dispersion = NS_params["rabi_freqs"], float(NS_params["dispersion_mhz"])
    kappa, chi2 = NS_params["kappa_mhz"], NS_params["chi2_mhz"]
    if rabi_freqs is not None:
        if not (kappa and chi2):
            raise ValueError("spin locking needs kappa_mhz and chi2_mhz: they hold the corner")
        if isinstance(rabi_freqs, str):
            if rabi_freqs not in RABI_FREQS:
                raise ValueError(f"rabi_freqs: MHz or one of {[*RABI_FREQS]}, got {rabi_freqs!r}")
            first, last, number = RABI_FREQS[rabi_freqs]
            rabi_freqs = np.geomspace(max(first, 1.5 * dispersion), last, number)
        rabi_freqs = np.asarray(rabi_freqs, float)
        kappa, chi2 = float(kappa), float(chi2)
    cfg.update(rabi_freqs=rabi_freqs, kappa_mhz=kappa, chi2_mhz=chi2, dispersion_mhz=dispersion)
    cfg["max_time"] = float(NS_params["max_time"])
    cfg["time_shares"] = np.atleast_1d(np.asarray(NS_params["time_shares"], float))
    spacings = NS_params["spacings"]
    if spacings is None:  # doubling from the shortest the pulses allow
        spacings = max(0.5, 8.1 * cfg["sigma"]) * 2.0 ** np.arange(12)
        spacings = spacings[spacings <= cfg["max_time"] / 10]
    cfg["spacings"] = _list_of_times("spacings", spacings)
    cfg["trains"] = [str(k).lower() for k in np.atleast_1d(NS_params["trains"])]
    return _run(NoiseSpectrum, ctx, cfg, NS_params["plot_disp"])
