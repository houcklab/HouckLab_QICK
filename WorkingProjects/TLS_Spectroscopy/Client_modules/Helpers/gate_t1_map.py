"""Gate-electrode DC sources and the Gamma1(gate, flux) map for a T1-vs-flux-vs-gate measurement.

Ported from the QUA repo (Houck-Lab-Qua, dorothy-branch, LabCode/Control/Flux_Tunable/GateVoltageT1Map.py).
The gate source sits behind a small adapter (check_ready / get_voltage / set_voltage / measure_current /
measure_voltage / close), so switching between the Keysight B2910 and a Yokogawa GS200 is one setting.

Safety (unchanged from the QUA version): the gate output must already be on; nothing here switches it on.
"""
import csv
from datetime import datetime
from pathlib import Path

import numpy as np


# ----------------------------------------------------------------------------- gate sources
class KeysightGate:
    """Gate electrode on a Keysight B2910 (voltage source, current measure)."""

    def __init__(self, s):
        from WorkingProjects.TLS_Spectroscopy.Client_modules.PythonDrivers.KeysightB2910 import KeysightB2910
        self.name = 'Keysight B2910'
        self.smu = KeysightB2910(s['keysight_address'], voltage_limit=s['gate_voltage_limit_V'])
        self.smu.ramp_step_V, self.smu.ramp_interval_s = s['gate_ramp_step_V'], s['gate_ramp_interval_s']
        self.s = s

    def check_ready(self):
        if not self.smu.is_output_on():
            raise RuntimeError('Keysight output is off; switch it on (e.g. from the front panel) before running')
        self.smu.configure_voltage_source(current_compliance=self.s['gate_current_compliance_A'],
                                          nplc=self.s['gate_nplc'])

    def get_voltage(self):
        return self.smu.get_voltage()

    def set_voltage(self, volts):
        every_n = int(self.s['gate_measure_every_n_steps'] or 0)
        count = {'n': 0}

        def on_step(_level):  # measure every nth step so the front panel tracks the ramp
            count['n'] += 1
            if every_n and count['n'] % every_n == 0:
                self.smu.measure_voltage()
                self.smu.get_current()

        self.smu.set_voltage(volts, on_step=on_step if every_n else None)

    def measure_current(self):
        return self.smu.get_current()

    def measure_voltage(self):
        """Measured output voltage (falls short of the programmed level if the current limit is reached)."""
        return self.smu.measure_voltage()

    def close(self):
        self.smu.close()


class YokogawaGate:
    """Gate electrode on a Yokogawa GS200 (this repo's YOKOGS200 driver; no current measurement)."""

    def __init__(self, s):
        import pyvisa as visa
        from WorkingProjects.TLS_Spectroscopy.Client_modules.PythonDrivers.YOKOGS200 import YOKOGS200
        self.name = 'Yokogawa GS200'
        self.yoko = YOKOGS200(s['yokogawa_address'], rm=visa.ResourceManager())
        # this driver ramps with per-instance step/dwell attributes instead of SetVoltage arguments
        self.yoko._rampstep = float(s['gate_ramp_step_V'])
        self.yoko._rampinterval = float(s['gate_ramp_interval_s'])
        self.s = s

    def check_ready(self):
        if self.yoko.GetMode() != 'voltage':
            raise RuntimeError('Yokogawa is not in voltage mode')
        state = self.yoko.session.query(':OUTPut?').strip()
        if state not in ('1', 'ON'):
            raise RuntimeError('Yokogawa output is off; switch it on before running')

    def get_voltage(self):
        return self.yoko.GetVoltage()

    def set_voltage(self, volts):
        if abs(volts) > self.s['gate_voltage_limit_V']:
            raise ValueError(f"{volts} V exceeds gate_voltage_limit_V={self.s['gate_voltage_limit_V']}")
        self.yoko.SetVoltage(volts)

    def measure_current(self):
        return float('nan')

    def measure_voltage(self):
        return self.yoko.GetVoltage()   # programmed level (GS200 driver has no measurement)

    def close(self):
        self.yoko.session.close()


GATE_SOURCES = {'keysight': KeysightGate, 'yokogawa': YokogawaGate}


def make_gate_source(s):
    try:
        cls = GATE_SOURCES[s['gate_instrument'].lower()]
    except KeyError:
        raise ValueError(f"gate_instrument must be one of {sorted(GATE_SOURCES)}") from None
    return cls(s)


def gate_tag(volts):
    """File-name-safe gate voltage, e.g. +0.5 V -> 'p0p5000V'."""
    return f'{volts:+.4f}V'.replace('+', 'p').replace('-', 'm').replace('.', 'p')


# ----------------------------------------------------------------------------- map
class GateMap:
    """2D Gamma1(gate, flux) map, rewritten to disk (.npz, .csv, .png) after every completed 1D scan.

    flux: the flux axis of each 1D scan (here the fast-flux DC target in DAC units).
    f_ghz: qubit frequency at each flux point (from the flux fit), or None to omit the frequency axis.
    """

    def __init__(self, folder, prefix, gates, flux, f_ghz, s, flux_label='Flux DC target (DAC)'):
        self.folder, self.prefix, self.s = Path(folder), prefix, s
        self.gates, self.flux = np.asarray(gates, float), np.asarray(flux, float)
        self.f_ghz = None if f_ghz is None else np.asarray(f_ghz, float)
        self.flux_label = flux_label
        shape = (self.gates.size, self.flux.size)
        self.gamma, self.gamma_err = np.full(shape, np.nan), np.full(shape, np.nan)
        self.gate_current = np.full((self.gates.size, 2), np.nan)   # before / after each 1D scan
        self.gate_set = np.full(self.gates.size, np.nan)
        self.scan_files = [''] * self.gates.size
        self.finished = np.full(self.gates.size, '', dtype=object)
        self.folder.mkdir(parents=True, exist_ok=True)

    def add(self, k, gamma_per_ms, gamma_err_per_ms, gate_readback, current_before, current_after, scan_file=''):
        self.gamma[k], self.gamma_err[k] = gamma_per_ms, gamma_err_per_ms
        self.gate_set[k] = gate_readback
        self.gate_current[k] = (current_before, current_after)
        self.scan_files[k] = str(scan_file or '')
        self.finished[k] = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        self.save()

    def save(self):
        stem = self.folder / self.prefix
        f_ghz = np.full(self.flux.size, np.nan) if self.f_ghz is None else self.f_ghz
        np.savez(f'{stem}.npz', gate_V=self.gates, gate_readback_V=self.gate_set, flux=self.flux, f_GHz=f_ghz,
                 Gamma1_per_ms=self.gamma, Gamma1_err_per_ms=self.gamma_err, gate_current_A=self.gate_current,
                 scan_files=np.asarray(self.scan_files), finished=self.finished.astype(str))
        with open(f'{stem}.csv', 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['gate_V', 'flux', 'qubit_freq_GHz', 'Gamma1_per_ms', 'Gamma1_err_per_ms'])
            for k, g in enumerate(self.gates):
                if self.finished[k]:
                    w.writerows(zip([g] * self.flux.size, self.flux, f_ghz, self.gamma[k], self.gamma_err[k]))
        try:
            self.plot(f'{stem}.png')
        except PermissionError:  # PNG open in a viewer (Windows locks it): write alongside instead of failing
            alt = f'{stem}_latest.png'
            try:
                self.plot(alt)
                print(f'  map PNG is locked (open in a viewer?); wrote {alt} instead')
            except PermissionError:
                print('  map PNG and fallback are both locked; data (.npz/.csv) saved, image skipped')

    def plot(self, path):
        # Figure + Agg canvas directly: does not switch the global matplotlib backend (live plots keep working).
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        done = np.array([bool(x) for x in self.finished])
        fig = Figure(figsize=(11, 9), constrained_layout=True)
        FigureCanvasAgg(fig)
        ax = fig.subplots(2, 1, gridspec_kw=dict(height_ratios=[3, 2]))

        def edges(centres, default_width):
            c = np.asarray(centres, float)
            if c.size == 1:
                return np.array([c[0] - default_width / 2, c[0] + default_width / 2])
            mid = (c[1:] + c[:-1]) / 2
            return np.r_[c[0] - (mid[0] - c[0]), mid, c[-1] + (c[-1] - mid[-1])]

        repeated = np.unique(self.gates).size < self.gates.size
        if repeated:   # e.g. an up/down sweep: keep acquisition order, label rows with the gate voltage
            order = np.arange(self.gates.size)
            y, ylabel = np.arange(self.gates.size, dtype=float), 'Gate step (acquisition order)'
        else:
            order = np.argsort(self.gates)
            y, ylabel = self.gates[order], 'Gate voltage (V)'
        flux_order = np.argsort(self.flux)
        x = self.flux[flux_order]
        z = self.gamma[order][:, flux_order]
        finite = z[np.isfinite(z)]
        lo, hi = (np.percentile(finite, self.s.get('map_color_percentiles', (2, 98))) if finite.size else (0, 1))
        flux_width = float(np.median(np.diff(x))) if x.size > 1 else 1.0
        mesh = ax[0].pcolormesh(edges(x, flux_width), edges(y, 1.0 if repeated else 0.1),
                                np.ma.masked_invalid(z), shading='flat', vmin=lo, vmax=hi)
        fig.colorbar(mesh, ax=ax[0], label='Γ₁ (ms⁻¹)')
        if repeated:
            ax[0].set_yticks(y)
            ax[0].set_yticklabels([f'{g:+.3f} V' for g in self.gates[order]])
        ax[0].set(xlabel=self.flux_label, ylabel=ylabel,
                  title=f'{self.prefix}: {done.sum()}/{done.size} gate voltages done')
        if self.f_ghz is not None and np.all(np.isfinite(self.f_ghz)) and x.size > 1:
            sec = ax[0].twiny()  # frequency labels for the flux axis (linear interpolation over this range)
            sec.set_xlim(*np.interp(ax[0].get_xlim(), x, self.f_ghz[flux_order]))
            sec.set_xlabel('Qubit frequency (GHz, flux fit)')
        last = np.flatnonzero(done)[-1] if done.any() else -1
        for k in np.flatnonzero(done):
            ax[1].errorbar(x, self.gamma[k][flux_order], yerr=self.gamma_err[k][flux_order], fmt='.-', ms=3,
                           lw=.7, capsize=1.5, label=f'gate {self.gates[k]:+.3f} V', alpha=.9 if k == last else .45)
        ax[1].set(xlabel=self.flux_label, ylabel='Γ₁ (ms⁻¹)', title='1D scans (latest highlighted)')
        if done.any():
            ax[1].legend(fontsize=7, ncol=4)
        ax[1].grid(alpha=.25)
        fig.savefig(path, dpi=130)
