from types import SimpleNamespace
import numpy as np
import pytest
from test_step_response_consensus_production import _method
from test_step_response_ripple_tracker import synthetic


def analyze(t, f, image, **kwargs):
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response.native import analyze_ripple_map
    return analyze_ripple_map(f / 1000, t * 1000, image, 2.246, **kwargs)


def test_relative_response_invariant_to_unknown_ripple_offset():
    t, f, image, truth = synthetic()
    a = analyze(t, f, image)
    b = analyze(t, f + 1.7, image)
    assert a['trace_quality_accepted']
    np.testing.assert_allclose(a['correction_frequency_ghz'], b['correction_frequency_ghz'], atol=1e-10)
    np.testing.assert_allclose(b['measured_ripple_frequency_ghz'] - a['measured_ripple_frequency_ghz'], .0017, atol=1e-10)
    tail = t >= t[-1] - .3 * (t[-1] - t[0])
    assert np.nanmedian(a['correction_frequency_ghz'][tail]) == pytest.approx(2.246)
    assert a['ripple_frequency_reference']['absolute_qubit_frequency_calibrated'] is False


@pytest.mark.parametrize('shift', [.4, .8, 1.5])
def test_p3b_reuses_template_without_erasing_residual_offset(shift):
    t, f, image, _ = synthetic()
    a = analyze(t, f, image)
    shifted = np.column_stack([np.interp(f-shift, f, col) for col in image.T])
    b = analyze(t, f, shifted, reference=a['ripple_frequency_reference'])
    assert b['trace_quality_accepted']
    ok = a['trace_supported'] & b['trace_supported']
    residual = (b['correction_frequency_ghz'][ok] - a['correction_frequency_ghz'][ok])*1000
    np.testing.assert_allclose(residual, shift, atol=.12)
    assert b['ripple_frequency_reference'] == a['ripple_frequency_reference']


def test_p3b_rejects_mismatched_template_grid():
    t, f, image, _ = synthetic()
    a = analyze(t, f, image)
    with pytest.raises(ValueError, match='frequency grid'):
        analyze(t, f + .5, image, reference=a['ripple_frequency_reference'])


@pytest.mark.parametrize('missing', [slice(0,13), slice(30,43)])
def test_missing_transient_or_long_internal_hole_rejects_candidate(missing):
    t, f, image, _ = synthetic()
    image[:, missing] = np.nan
    result = analyze(t, f, image)
    assert not result['trace_quality_accepted']



def test_no_supported_late_reference_blocks_correction():
    t, f, image, _ = synthetic()
    image[:, t > 340] = np.nan
    result = analyze(t, f, image)
    assert not result['trace_quality_accepted']
    assert np.all(np.isnan(result['correction_frequency_ghz']))
    assert 'insufficient_late_reference' in result['trace_quality_reasons']


def experiment():
    t, f, image, _ = synthetic()
    obj = SimpleNamespace(trace_tracking_mode='ripple_template_v1',
        trace_frequency_min_ghz=None, trace_frequency_max_ghz=None,
        trace_polarity='bright', trace_min_supported_fraction=.8,
        meta_dict={'q_LO': {'LO_freq': 0.}, 'flux_channel': 3},
        f_vec=f*1e6-0., t_vec=t*1000, data={},
        dc_offset=-3984, baseline_dc_offset=8016, flux_tail_compensation=None,
        _compute_expected_frequencies=lambda: (2.301, 2.246, .015),
        _frequency_to_local_flux_branch=lambda x: 8016+(x-2.301)*(12000/.055))
    return obj, image


def test_production_extraction_preserves_raw_peaks_and_uses_referenced_voltage():
    obj, image = experiment()
    _method('_extract_trace_from_map')(obj, image)
    assert obj.data['trace_quality_accepted']
    np.testing.assert_allclose(obj.data['extracted_qubit_frequency_ghz'], obj.data['measured_ripple_frequency_ghz'])
    expected = obj._frequency_to_local_flux_branch(obj.data['correction_frequency_ghz'])
    np.testing.assert_allclose(obj.data['effective_dc_offset_V'], expected)
    np.testing.assert_allclose(obj.data['extracted_if_frequency_hz'], obj.data['measured_ripple_frequency_ghz']*1e9-0.)


def test_rejected_ripple_blocks_correction():
    obj, _ = experiment()
    obj.fit_rise_decay_bump_dc_correction = True
    obj.data.update(trace_quality_accepted=False, trace_quality_reasons=['ambiguous'])
    with pytest.raises(RuntimeError, match='ambiguous'):
        _method('_fit_rise_decay_bump_dc_correction_from_step_response')(obj)
