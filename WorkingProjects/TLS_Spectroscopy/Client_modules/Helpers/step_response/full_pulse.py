"""Offline planning and measurement-only analysis of P3 full excursions."""
import csv
import json
from pathlib import Path

import numpy as np

from .ripple_tracker import track_map


def _template_reference(track):
    return {'template_frequency_mhz': track['frequency_axis_mhz'],
            'template_profile': track['template'],
            'tracking_settings': track.get('settings', {})}


def track_full_pulse(maps, *, reference_tracks=None, polarity="bright"):
    """Preserve OFF spectral branches for ON; park template comes from pre-step data."""
    tracks = {}
    for region in ('park', 'target'):
        m = maps[region]
        t = np.asarray(m['time_us'], dtype=float)
        f = np.asarray(m['frequency_mhz'], dtype=float)
        image = np.asarray(m['magnitude_dbm'], dtype=float)
        reference = reference_tracks[region] if reference_tracks is not None else None
        if reference is None and region == 'park':
            before = t < 0
            reference = track_map(t[before], f, image[:, before], polarity=polarity)
        kwargs = {} if reference is None else {
            'template_reference': _template_reference(reference),
            'anchor_mhz': reference['anchor_mhz']}
        tracks[region] = track_map(t, f, image, polarity=polarity, **kwargs)
    return tracks


def normalize_tracks(tracks, *, hold_ns, reference=None):
    """No flux inversion, model baselines, interpolation or ON recentering."""
    if reference is None:
        park, target = tracks['park'], tracks['target']
        baseline = np.asarray(park['frequency_mhz'])[np.asarray(park['time_us']) < 0]
        late = np.asarray(target['frequency_mhz'])[np.asarray(target['time_us']) >= .7 * hold_ns / 1000]
        baseline, late = baseline[np.isfinite(baseline)], late[np.isfinite(late)]
        if len(baseline) < 3:
            raise ValueError('Need at least three supported measured baseline points')
        if len(late) < 3:
            raise ValueError('Need at least three supported measured late target points')
        reference = {'baseline_mhz': float(np.mean(baseline)), 'target_mhz': float(np.mean(late)),
                     'baseline_points': len(baseline), 'target_points': len(late),
                     'baseline_std_mhz': float(np.std(baseline)), 'target_std_mhz': float(np.std(late)),
                     'source': 'OFF', 'late_target_start_us': .7 * hold_ns / 1000}
    span = reference['target_mhz'] - reference['baseline_mhz']
    if not np.isfinite(span) or abs(span) < 1e-6:
        raise ValueError('Measured frequency references are indistinguishable')
    return {region: {**track, 'normalized':
                    (np.asarray(track['frequency_mhz']) - reference['baseline_mhz']) / span}
            for region, track in tracks.items()}, reference


def _json_value(value):
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, dict):
        return {str(k): _json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    return value


def save_full_pulse_spectra(base, condition_maps, *, hold_ns, probe_ns, metadata):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    def edges(values):
        values = np.asarray(values, dtype=float)
        return np.r_[values[0] - (values[1]-values[0])/2,
                     (values[1:]+values[:-1])/2,
                     values[-1] + (values[-1]-values[-2])/2]

    paths = {f'spectra_{kind}': Path(str(base) + '_full_pulse_spectra.' + kind)
             for kind in ('png', 'pdf')}
    finite = np.concatenate([np.asarray(m['magnitude_dbm']).ravel()
                             for maps in condition_maps.values() for m in maps.values()])
    finite = finite[np.isfinite(finite)]
    norm = Normalize(float(np.min(finite)), float(np.max(finite))) if finite.size else Normalize(0, 1)
    hold_us = hold_ns / 1000
    fig, axes = plt.subplots(len(condition_maps), 1, figsize=(10, 3.2*len(condition_maps)),
                             sharex=True, sharey=True, squeeze=False, layout='constrained')
    labels = {'OFF': 'Uncorrected', 'ON': 'Corrected outward and return'}
    for ax, (condition, maps) in zip(axes[:, 0], condition_maps.items()):
        for region in ('park', 'target'):
            m = maps[region]
            t = np.asarray(m['time_us'])
            f = np.asarray(m['frequency_mhz']) / 1000
            z = np.asarray(m['magnitude_dbm'])
            masks = [t < 0, t >= hold_us] if region == 'park' else [np.ones(len(t), dtype=bool)]
            for mask in masks:
                if not np.any(mask):
                    continue
                x = edges(t[mask])
                if region == 'target':
                    x = np.clip(x, 0, hold_us)
                elif np.all(t[mask] < 0):
                    x = np.minimum(x, 0)
                else:
                    x = np.maximum(x, hold_us)
                mesh = ax.pcolormesh(x, edges(f), np.ma.masked_invalid(z[:, mask]),
                                    cmap='viridis', norm=norm, shading='flat', rasterized=True)
        for edge in (0, hold_us):
            ax.axvline(edge, color='black', ls='--', lw=.7)
        ax.set(title=labels.get(condition, condition), ylabel='Qubit frequency (GHz)', facecolor='white')
        ax.tick_params(direction='out')
    all_times = np.concatenate([m['time_us'] for maps in condition_maps.values() for m in maps.values()])
    axes[-1, 0].set(xlabel='Probe start relative to outward step (µs)',
                    xlim=(float(np.min(all_times)), float(np.max(all_times))))
    fig.colorbar(mesh, ax=axes[:, 0].tolist(), label='Magnitude (dB, QICK units)', pad=.02)
    fig.suptitle(f"{metadata.get('label', 'P3')} — measured full-pulse spectroscopy\n"
                 f"{probe_ns/1000:g} µs probe, {hold_us:g} µs return-probe hold", fontsize=12)
    fig.supxlabel('Blank regions: unsampled or invalid. Outward probes return immediately afterward. '
                  'return probes follow the full hold.', fontsize=9)
    for kind in ('png', 'pdf'):
        fig.savefig(paths[f'spectra_{kind}'], dpi=300)
    plt.close(fig)
    return paths


def save_full_pulse_outputs(base, condition_tracks, *, hold_ns, probe_ns, metadata):
    """Persist tracks/provenance even if references fail; render only measured points."""
    import matplotlib.pyplot as plt

    base = Path(base)
    paths = {kind: Path(str(base) + '_full_pulse.' + kind) for kind in ('json', 'csv', 'png', 'pdf')}
    record = {**metadata, 'observable': 'normalized tracked spectral-feature frequency',
              'signed_flux_reconstructed': False, 'return_flux_sign': 'ambiguous at sweet spot',
              'probe_start_time_axis': True, 'probe_length_ns': probe_ns,
              'hold_ns': hold_ns, 'return_mode': metadata.get('return_mode', 'abrupt'),
              'conditions_acquired_sequentially': True,
              'tracks': condition_tracks, 'normalization_status': 'pending'}
    def persist():
        paths['json'].write_text(json.dumps(_json_value(record), indent=2, allow_nan=False))
    persist()
    normalized = {}
    try:
        normalized['OFF'], reference = normalize_tracks(condition_tracks['OFF'], hold_ns=hold_ns)
        for condition, tracks in condition_tracks.items():
            if condition != 'OFF':
                normalized[condition], _ = normalize_tracks(tracks, hold_ns=hold_ns, reference=reference)
    except ValueError as error:
        record.update(normalization_status='failed', normalization_error=str(error))
        persist()
        raise
    record.update(reference=reference, normalization_status='measured_references', normalized=normalized)
    persist()
    with paths['csv'].open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['condition', 'region', 'probe_start_us', 'probe_end_us',
                         'frequency_MHz', 'normalized_frequency_response', 'supported', 'exclusion_reason'])
        for condition, regions in normalized.items():
            for region, track in regions.items():
                for j, t in enumerate(track['time_us']):
                    supported = bool(np.isfinite(track['frequency_mhz'][j]))
                    writer.writerow([condition, region, t, t + probe_ns/1000,
                                     track['frequency_mhz'][j], track['normalized'][j], supported,
                                     track.get('reasons', ['']*len(track['time_us']))[j]])
    fig, ax = plt.subplots(figsize=(11, 4.8), constrained_layout=True)
    return_mode = record['return_mode']
    corrected_label = 'corrected outward + return' if return_mode.startswith('tls_') else 'corrected outward'
    styles = {'OFF': ('tab:red', 'P3a — uncorrected'), 'ON': ('tab:blue', 'P3b — ' + corrected_label)}
    for condition, regions in normalized.items():
        color, label = styles.get(condition, ('black', condition))
        first = True
        for region, track in regions.items():
            t = np.asarray(track['time_us'])
            # Separate pre/post segments: a line must never bridge the pulse or missing data.
            masks = [t < 0, t >= 0] if region == 'park' else [np.ones(len(t), dtype=bool)]
            for mask in masks:
                if np.any(mask):
                    ax.plot(t[mask], track['normalized'][mask], 'o-', color=color,
                            markersize=3, linewidth=.9, label=label if first else None)
                    first = False
    ax.axvline(0, color='gray', ls='--', lw=.8)
    ax.axvline(hold_ns/1000, color='gray', ls='--', lw=.8)
    ax.axhline(0, color='gray', ls=':', lw=.7)
    ax.axhline(1, color='gray', ls=':', lw=.7)
    ax.set(xlabel='Spectroscopy probe start relative to outward step (µs)',
           ylabel='Normalized spectral-frequency response',
           title=f"{metadata.get('label', 'P3')} — measured full excursion\n"
                 f"{probe_ns/1000:g} µs spectroscopy tone; {hold_ns/1000:g} µs hold; {return_mode} return")
    ax.grid(alpha=.25)
    ax.legend(loc='best', fontsize=9)
    fig.supxlabel(('Outward: return after each probe. Return: fixed hold. ' if metadata.get('outward_probe_ends_excursion') else '')
                  + 'Frequency response; return-flux sign is ambiguous at the sweet spot.', fontsize=9)
    for kind in ('png', 'pdf'):
        fig.savefig(paths[kind], dpi=300)
    plt.close(fig)
    return paths
