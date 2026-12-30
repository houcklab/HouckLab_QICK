"""T1 vs DC flux with the flux held STATICALLY at each point (no flux pulses), on the QICK.

Port of the QUA repo's StaticFluxT1Scan (Houck-Lab-Qua, dorothy-branch, LabCode/Control/Flux_Tunable/
StaticFluxT1Scan.py). Same plan / run / analyze structure, settings names and analysis; the acquisition
runs on the QICK instead of a QUA program:

  QUA (dorothy-branch)                        QICK (here)
  set_dc_offset(flux) on the OPX              flux.set(V): a DC source such as a Yokogawa GS200
  update_frequency(qubit / resonator IF)      qubit_pi_freq / read_pulse_freq (and reset freqs) shifted per point
  2 x X90 -> wait t -> measure -> reset       mCoherence.T1 at park (no flux pulse) -> P(e) vs delay
  _fit_T1_map (independent fits)              mCoherence._fit_exp_decay per DC point

  for pass (serpentine):  for DC:  set flux, settle, frequencies -> P(e) for every delay (shots_per_pass)

Frequencies follow the flux relative to the calibration point (where BaseConfig's qubit/readout frequencies
and the single-shot / reset calibration are valid), like the QUA version anchors its map at park:
  qubit:   flux_map_json (QUA FluxSettlingAutoCal map: poly_coeffs in GHz vs V, dc_range) or
           qubit_flux_fit_params (QICK flux_fit 5/6-tuple or dict in the same volts), or neither (fixed)
  readout: resonator_lookup_csv (TransmissionVsFlux *_resonator_lookup.csv), or fixed
"""
import contextlib
import copy
import csv
import io
import json
import time
from datetime import datetime
from pathlib import Path

import numpy as np

SETTINGS = {
    'flux_dc_abs_limit_V': 0.2,     # refuse any flux DC point (and the calibration point) with |V| above this
    'dc_min': -0.150,
    'dc_max': -0.130,
    'dc_step': 0.00025,
    'calibration_V': None,          # flux where the base frequencies / calibration are valid; None -> caller decides
    'flux_map_json': None,          # QUA-style settled flux map (poly_coeffs GHz vs V, dc_range)
    'qubit_flux_fit_params': None,  # or a QICK flux_fit parameter set (volts); None and no map -> fixed qubit drive
    'resonator_lookup_csv': None,   # dc_offset_V, resonator_dip_freq_MHz; None -> fixed readout frequency
    't_min_us': 5.0,                # delays << T1 add little once P0 is constrained jointly
    't_max_us': 400.0,              # keep long delays: they pin the floor P0
    't_points': 11,                 # log-spaced
    'fit_model': 'linear_p0',       # 'linear_p0': one joint fit, P0 = a + b*DC shared by all points (P1, T1 per point)
                                    # 'independent': P0, P1, T1 fitted separately at every DC point
    'shots': 1600,                  # total per DC point and delay, split evenly over n_passes
    'n_passes': 4,                  # >1: sweep the DC range this many times (serpentine), shots/n_passes each,
                                    #     so slow drifts average across the scan; each pass is also fitted alone
    'overhead_per_measurement_us': 200.0,  # time estimate only: readout + reset/relax per shot and delay
    'first_settle_s': 0.1,          # extra wait at the very first DC point
    'dc_settle_s': 0.02,            # wait after every DC step (on top of the source's own ramp)
    'return_to_calibration': True,  # end the scan at calibration_V (the QUA program returns to park)
    'max_relative_error': 0.5,
    'max_fit_t1_us': 1000.,
}


# ----------------------------------------------------------------------------- flux source
class YokoFluxBias:
    """DC flux from a Yokogawa GS200 (this repo's YOKOGS200 driver), with a software voltage limit."""

    def __init__(self, address, voltage_limit_V, instant_set=False, ramp_step_V=0.0005, ramp_interval_s=0.02):
        import pyvisa as visa
        from WorkingProjects.TLS_Spectroscopy.Client_modules.PythonDrivers.YOKOGS200 import YOKOGS200
        self.yoko = YOKOGS200(address, rm=visa.ResourceManager())
        self.yoko._rampstep = float(ramp_step_V)
        self.yoko._rampinterval = float(ramp_interval_s)
        self.instant = bool(instant_set)
        self.limit = float(voltage_limit_V)

    def check_ready(self):
        # GetMode first: the driver's GetVoltage would switch the source to voltage mode by itself.
        if self.yoko.GetMode() != 'voltage':
            raise RuntimeError('flux Yoko is not in voltage mode; refusing to switch it (set it by hand first)')

    def get(self):
        return self.yoko.GetVoltage()

    def set(self, volts):
        volts = float(volts)
        if not np.isfinite(volts) or abs(volts) > self.limit:
            raise ValueError(f'flux {volts} V exceeds the limit of +/-{self.limit} V')
        if self.instant:
            self.yoko.OutputOn()
            self.yoko.session.write(':SOURce:LEVel:AUTO %.8f' % volts)
        else:
            self.yoko.SetVoltage(volts)

    def close(self):
        self.yoko.session.close()


# ----------------------------------------------------------------------------- plan
def delays_us(s):
    return np.unique(np.round(np.geomspace(float(s['t_min_us']), float(s['t_max_us']), int(s['t_points'])), 3))


def dc_grid(s):
    return np.round(np.arange(s['dc_min'], s['dc_max'] + s['dc_step'] / 2, s['dc_step']), 6)


def plan(s, base_qubit_freq_mhz, base_read_freq_mhz, calibration_V):
    """DC grid, frequencies at every point (shifts relative to calibration_V), delays and a time estimate."""
    dc = dc_grid(s)
    cal = float(calibration_V)
    flux_limit = float(s.get('flux_dc_abs_limit_V', 0.2))
    pts = np.r_[cal, dc]
    if not np.all(np.isfinite(pts)) or np.any(np.abs(pts) > flux_limit + 1e-9):
        raise ValueError(f'Flux DC range {dc.min():+.4f}..{dc.max():+.4f} V or calibration point {cal:+.4f} V '
                         f'exceeds |V| <= {flux_limit} V')
    tracks_qubit = True
    if s.get('flux_map_json'):
        fmap = json.loads(Path(s['flux_map_json']).read_text(encoding='utf-8'))
        lo_dc, hi_dc = fmap['dc_range']
        if pts.min() < lo_dc or pts.max() > hi_dc:
            raise ValueError(f'DC range {pts.min()}..{pts.max()} V is outside the flux map {lo_dc}..{hi_dc} V')
        fq = 1e3 * np.polyval(fmap['poly_coeffs'], pts)
    elif s.get('qubit_flux_fit_params') is not None:
        from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers import flux_fit as fx
        fq = 1e3 * np.asarray(fx.estimate_fit_frequency_ghz_array(s['qubit_flux_fit_params'], pts), dtype=float)
    else:
        fq, tracks_qubit = np.zeros(pts.size), False
    if not np.all(np.isfinite(fq)):
        raise ValueError('The qubit frequency map is not finite over the flux range')
    dq = fq[1:] - fq[0]          # anchored at the calibration point (absorbs any map offset)
    dr = np.zeros(dc.size)
    if s.get('resonator_lookup_csv'):
        tbl = np.genfromtxt(s['resonator_lookup_csv'], delimiter=',', names=True)
        x = np.atleast_1d(tbl['dc_offset_V']).astype(float)
        y = np.atleast_1d(tbl['resonator_dip_freq_MHz']).astype(float)
        order = np.argsort(x)
        x, y = x[order], y[order]
        if pts.min() < x[0] - 1e-9 or pts.max() > x[-1] + 1e-9:
            raise ValueError(f'Flux range {pts.min():+.4f}..{pts.max():+.4f} V is outside the resonator lookup '
                             f'{x[0]:+.4f}..{x[-1]:+.4f} V; refusing to extrapolate the readout frequency')
        fr = np.interp(pts, x, y)
        dr = fr[1:] - fr[0]
    t = delays_us(s)
    n_passes = int(s['n_passes'])
    if n_passes < 1:
        raise ValueError('n_passes must be >= 1')
    shots_per_pass = int(np.ceil(int(s['shots']) / n_passes))
    per_shot_us = np.sum(t) + t.size * float(s['overhead_per_measurement_us'])
    est_s = (float(s['first_settle_s'])
             + n_passes * dc.size * (float(s['dc_settle_s']) + shots_per_pass * per_shot_us * 1e-6))
    f_mhz = float(base_qubit_freq_mhz) + dq
    return dict(dc=dc, calibration_V=cal, dq_mhz=dq, dr_mhz=dr, f_mhz=f_mhz, f_ghz=f_mhz / 1e3,
                read_mhz=float(base_read_freq_mhz) + dr, tracks_qubit=tracks_qubit,
                t_us=t, est_s=est_s, n_passes=n_passes, shots_per_pass=shots_per_pass)


def point_cfg(base_cfg, dq_mhz, dr_mhz, shots):
    """Config at one DC point: the calibrated frequencies shifted by the map (qubit/reset by dq, readout by dr)."""
    cfg = dict(base_cfg)
    for key in ('qubit_pi_freq', 'reset_pi_freq', 'post_reset_pi_freq'):
        if cfg.get(key) is not None:
            cfg[key] = float(cfg[key]) + float(dq_mhz)
    for key in ('read_pulse_freq', 'reset_read_pulse_freq'):
        if cfg.get(key) is not None:
            cfg[key] = float(cfg[key]) + float(dr_mhz)
    cfg['shots'] = cfg['reps'] = int(shots)
    cfg['ff_gain'] = float(cfg.get('ff_park_gain', 0) or 0)   # no flux pulse: T1 at the static (park) point
    return cfg


# ----------------------------------------------------------------------------- run
def run(s, p, soc, soccfg, flux, base_cfg, calib_params, outer_folder, qubit, suffix='StaticFluxT1'):
    """Static-flux T1 scan. base_cfg: BaseConfig with the reset session applied (calibrated at calibration_V).
    flux: object with set(V). Ctrl+C stops the scan, keeps the points measured so far, and still analyzes/saves.
    Returns the ExperimentClass record (data incl. Gamma1_per_ms / Gamma1_err_per_ms, files saved)."""
    from WorkingProjects.TLS_Spectroscopy.Client_modules.CoreLib.Experiment import ExperimentClass
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mCoherence import T1

    record = ExperimentClass(path=qubit, outerFolder=outer_folder, suffix=suffix, cfg=dict(base_cfg))
    dc, t = p['dc'], p['t_us']
    P_passes = np.full((p['n_passes'], dc.size, t.size), np.nan)
    total, done = p['n_passes'] * dc.size, 0
    interrupted = False
    start = time.time()
    try:
        first = True
        for pass_index in range(p['n_passes']):
            # Serpentine: odd passes run high -> low, so a pass starts where the previous one ended.
            order = np.arange(dc.size) if pass_index % 2 == 0 else np.arange(dc.size)[::-1]
            for i in order:
                flux.set(dc[i])
                if first:
                    time.sleep(float(s['first_settle_s']))
                    first = False
                time.sleep(float(s['dc_settle_s']))
                cfg = point_cfg(base_cfg, p['dq_mhz'][i], p['dr_mhz'][i], p['shots_per_pass'])
                exp = T1(soc=soc, soccfg=soccfg, path=qubit, outerFolder=outer_folder, suffix=f'{suffix}_point',
                         cfg=cfg, calib_params=calib_params, t_vec_us=t, ff_gain=cfg['ff_gain'],
                         reset_mode=cfg['reset_mode'], live_plot=False, save=False)
                with contextlib.redirect_stdout(io.StringIO()):
                    exp.acquire(progress=False)
                P_passes[pass_index, i] = exp.data['population_pe']
                done += 1
                eta = (time.time() - start) / done * (total - done)
                print(f'\r  pass {pass_index + 1}/{p["n_passes"]}, DC point {done}/{total} '
                      f'({dc[i]:+.4f} V, f_q {p["f_mhz"][i]:.2f} MHz)  ETA {eta / 60:.1f} min', end='', flush=True)
    except KeyboardInterrupt:
        interrupted = True
        print('\n  static-flux T1 scan interrupted; keeping the points measured so far.')
    finally:
        print()
        if s.get('return_to_calibration', True):
            try:
                flux.set(p['calibration_V'])
            except Exception as exc:
                print(f'  could not return the flux to the calibration point ({exc})')
    with np.errstate(invalid='ignore'), _quiet_nanmean():
        P = np.nanmean(P_passes, axis=0)
    record.data = dict(settings=copy.deepcopy(s), dc_V=dc, f_GHz=p['f_ghz'], qubit_freq_MHz=p['f_mhz'],
                       read_freq_MHz=p['read_mhz'], calibration_V=p['calibration_V'], tracks_qubit=p['tracks_qubit'],
                       t_us=t, P=P, P_passes=P_passes, n_passes=p['n_passes'], shots_per_pass=p['shots_per_pass'],
                       calib_params=calib_params, reset_mode=base_cfg.get('reset_mode'), interrupted=interrupted,
                       elapsed_s=time.time() - start, time=datetime.now().strftime('%Y-%m-%d %H:%M:%S'))
    analyze(record, s, qubit)
    record.pickle_data()
    return record


@contextlib.contextmanager
def _quiet_nanmean():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', category=RuntimeWarning)
        yield


# ----------------------------------------------------------------------------- analysis
def fit_t1_joint(P, t_us, dc, gamma_seed_per_ms):
    """Joint fit of every DC row: P_i(t) = P0(V_i) + (P1_i - P0(V_i)) exp(-Gamma_i t), P0(V) = a + b (V - mean)/10mV.

    P0 is the ground-state floor (readout misassignment + residual population), which should be nearly
    flux-independent; sharing it removes the P0/Gamma degeneracy of independent fits (errors 1.6-2.9x
    smaller on 2026-11-18 QUA data). Returns Gamma and its error in ms^-1. (Unchanged from the QUA version.)
    """
    from scipy.optimize import least_squares
    from scipy.sparse import lil_matrix
    P = np.asarray(P, float)
    n, m = P.shape
    x = (np.asarray(dc, float) - np.mean(dc)) / 0.01
    seed = np.where(np.isfinite(gamma_seed_per_ms) & (gamma_seed_per_ms > 0), gamma_seed_per_ms,
                    np.nanmedian(gamma_seed_per_ms) if np.any(np.isfinite(gamma_seed_per_ms)) else 10.0)

    def resid(q):
        p0 = q[0] + q[1] * x
        p1, g = q[2:2 + n], q[2 + n:]
        return (p0[:, None] + (p1[:, None] - p0[:, None]) * np.exp(-t_us[None, :] * g[:, None]) - P).ravel()

    sparsity = lil_matrix((n * m, 2 + 2 * n), dtype=int)
    for i in range(n):
        rows = slice(i * m, (i + 1) * m)
        sparsity[rows, 0:2] = 1
        sparsity[rows, 2 + i] = 1
        sparsity[rows, 2 + n + i] = 1
    lo = np.r_[-1., -1., np.zeros(n), np.full(n, 1e-4)]
    hi = np.r_[1., 1., np.full(n, 1.2), np.ones(n)]
    q0 = np.clip(np.r_[np.median(P[:, -1]), 0., P[:, 0], seed / 1e3], lo + 1e-9, hi - 1e-9)
    r = least_squares(resid, q0, bounds=(lo, hi), jac_sparsity=sparsity, x_scale='jac')
    J = r.jac.toarray()
    dof = r.fun.size - (2 + 2 * n)
    cov = np.linalg.pinv(J.T @ J) * (np.sum(r.fun ** 2) / max(dof, 1))
    return dict(gamma=1e3 * r.x[2 + n:], gamma_err=1e3 * np.sqrt(np.diag(cov)[2 + n:]), P1=r.x[2:2 + n],
                P0_coeffs=r.x[:2].tolist(), P0=r.x[0] + r.x[1] * x, success=bool(r.success), dof=int(dof))


def _independent_fits(P, t_us):
    """Gamma and error (ms^-1) from a separate exponential fit per DC row (QICK mCoherence fit)."""
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mCoherence import _fit_exp_decay
    g, g_err = np.full(P.shape[0], np.nan), np.full(P.shape[0], np.nan)
    for i, row in enumerate(P):
        fit = _fit_exp_decay(t_us, row)
        if fit is None or not fit.get('decaying', True) or not np.isfinite(fit['tau_us']) or fit['tau_us'] <= 0:
            continue
        g[i] = 1000. / fit['tau_us']
        g_err[i] = 1000. * fit['tau_err_us'] / fit['tau_us'] ** 2
    return g, g_err


def analyze(exp, s, qubit=''):
    """Fits, validity, per-pass comparison, CSV and PNG (the QUA StaticFluxT1Scan analysis)."""
    d = exp.data
    model = s.get('fit_model', 'independent')
    t_us = np.asarray(d['t_us'], float)
    dc = np.asarray(d['dc_V'], float)

    def fit(P):
        """Gamma, Gamma error (ms^-1), independent-fit Gamma (+ error), joint-fit dict. Rows with any NaN
        (not measured) are skipped."""
        P = np.asarray(P, float)
        g_ind, g_ind_err = _independent_fits(P, t_us)
        complete = np.all(np.isfinite(P), axis=1)
        g, g_err, joint = g_ind.copy(), g_ind_err.copy(), None
        if model == 'linear_p0' and complete.any():
            j = fit_t1_joint(P[complete], t_us, dc[complete], g_ind[complete])
            g, g_err = np.full(dc.size, np.nan), np.full(dc.size, np.nan)
            g[complete], g_err[complete] = j['gamma'], j['gamma_err']
            P0 = np.full(dc.size, np.nan)
            P0[complete] = j['P0']
            joint = dict(j, P0=P0)
        return g, g_err, g_ind, g_ind_err, joint

    g, g_err, g_ind, g_ind_err, joint = fit(d['P'])
    with np.errstate(invalid='ignore', divide='ignore'):
        valid = (np.isfinite(g) & (g > 1000. / s['max_fit_t1_us']) & np.isfinite(g_err)
                 & (g_err <= s['max_relative_error'] * g))
        gamma, gamma_err = np.where(valid, g, np.nan), np.where(valid, g_err, np.nan)
        T1, err = 1000. / g, 1000. * g_err / g ** 2
    d.update(T1_us=T1, T1_err_us=err, valid=valid, Gamma1_per_ms=gamma, Gamma1_err_per_ms=gamma_err,
             Gamma1_independent_per_ms=g_ind, Gamma1_independent_err_per_ms=g_ind_err, fit_model=model)
    if joint is not None:
        d.update(P0_coeffs=joint['P0_coeffs'], P0_vs_dc=joint['P0'], P1=joint['P1'])
    # Per-pass fits (complete passes only): a feature fixed in frequency appears in every pass;
    # a temporal fluctuation in only some.
    passes = np.asarray(d['P_passes'], dtype=float)
    gamma_passes = np.full((passes.shape[0], passes.shape[1]), np.nan)
    d['pass_correlation'] = np.nan
    if passes.shape[0] > 1:
        for i, P_pass in enumerate(passes):
            if not np.all(np.isfinite(P_pass)):
                continue
            g_i = fit(P_pass)[0]
            with np.errstate(invalid='ignore'):
                ok_i = np.isfinite(g_i) & (g_i > 1000. / s['max_fit_t1_us'])
            gamma_passes[i] = np.where(ok_i, g_i, np.nan)
        with _quiet_nanmean():
            forward, backward = np.nanmean(gamma_passes[0::2], axis=0), np.nanmean(gamma_passes[1::2], axis=0)
        both = np.isfinite(forward) & np.isfinite(backward)
        if both.sum() > 3:
            d['pass_correlation'] = float(np.corrcoef(forward[both], backward[both])[0, 1])
    d['Gamma1_per_pass_per_ms'] = gamma_passes

    stem = Path(exp.pname).with_suffix('')
    with open(f'{stem}_gamma1_vs_dc.csv', 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['dc_V', 'qubit_freq_GHz', 'read_freq_MHz', 'T1_us', 'T1_err_us', 'Gamma1_per_ms',
                    'Gamma1_err_per_ms', 'valid', 'Gamma1_independent_per_ms', 'Gamma1_independent_err_per_ms',
                    'P0_fit'])
        p0_col = d.get('P0_vs_dc', np.full(dc.size, np.nan))
        w.writerows(zip(dc, d['f_GHz'], d['read_freq_MHz'], T1, err, gamma, gamma_err, valid.astype(int),
                        g_ind, g_ind_err, p0_col))
    _plot(f'{stem}.png', d, s, qubit, valid, gamma, gamma_err, gamma_passes, joint, model)
    with _quiet_nanmean():
        msg = (f"Valid fits {valid.sum()}/{valid.size} ({model}); "
               + (f"median T1 {np.nanmedian(T1[valid]):.1f} us; Gamma1 {np.nanmin(gamma):.2f}.."
                  f"{np.nanmax(gamma):.2f} ms^-1; median Gamma1 error {100 * np.nanmedian(gamma_err / gamma):.1f}%"
                  if valid.any() else "no valid fits"))
    print(msg)
    if joint is not None:
        print(f"  P0 = {joint['P0_coeffs'][0]:.4f} {joint['P0_coeffs'][1]:+.4f} per 10 mV from the scan centre")
    if np.isfinite(d['pass_correlation']):
        print(f"Forward vs reverse pass Gamma1 correlation r = {d['pass_correlation']:.2f} "
              '(features fixed in frequency give r near 1; temporal fluctuations lower it)')
    print(f'Saved {stem}.png and {stem}_gamma1_vs_dc.csv')


def _plot(path, d, s, qubit, valid, gamma, gamma_err, gamma_passes, joint, model):
    # Figure + Agg canvas directly: does not switch the global matplotlib backend.
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    dc, t_us = np.asarray(d['dc_V'], float), np.asarray(d['t_us'], float)
    fig = Figure(figsize=(11, 10), constrained_layout=True)
    FigureCanvasAgg(fig)
    ax = fig.subplots(3, 1, sharex=True, gridspec_kw=dict(height_ratios=[3, 3, 1.2]))
    if dc.size > 1 and np.any(np.isfinite(d['P'])):
        m = ax[0].pcolormesh(dc, t_us, np.ma.masked_invalid(np.asarray(d['P']).T), shading='nearest')
        fig.colorbar(m, ax=ax[0], label='P(e)')
    ax[0].set(yscale='log', ylabel='Delay (µs)',
              title=f"{qubit} static-flux T1 vs DC ({d['elapsed_s'] / 60:.1f} min"
                    + (', interrupted' if d.get('interrupted') else '') + ')')
    title = f'{valid.sum()}/{valid.size} valid fits, fit: {model}'
    if joint is not None and np.any(np.isfinite(joint['P0'])):
        title += f" (P0 {np.nanmin(joint['P0']):.3f}..{np.nanmax(joint['P0']):.3f})"
    if gamma_passes.shape[0] > 1:
        for i, g_i in enumerate(gamma_passes):
            ax[1].plot(dc, g_i, '-', lw=.8, alpha=.45, color='tab:blue' if i % 2 == 0 else 'tab:orange',
                       label=('forward passes' if i == 0 else 'reverse passes' if i == 1 else None))
        r = d.get('pass_correlation', np.nan)
        title += (f"; {gamma_passes.shape[0]} passes x {d.get('shots_per_pass')} shots"
                  + (f", forward/reverse correlation r = {r:.2f}" if np.isfinite(r) else ''))
    ax[1].errorbar(dc[valid], gamma[valid], yerr=gamma_err[valid], fmt='k.', ms=4, lw=.7, capsize=2,
                   label='all passes combined')
    if gamma_passes.shape[0] > 1:
        ax[1].legend(fontsize=8)
    ax[1].set(ylabel='Γ₁ (ms⁻¹)', title=title)
    ax[1].grid(alpha=.25)
    ax[2].plot(dc, d['f_GHz'], 'b-')
    ax[2].set(xlabel='DC flux (V, held static)',
              ylabel='f (GHz)' + ('' if d.get('tracks_qubit', True) else ' (fixed)'))
    ax[2].grid(alpha=.25)
    fig.savefig(path, dpi=140)
