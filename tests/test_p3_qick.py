"""Offline tests for the matched QICK P3 sequence. No hardware access."""
import numpy as np
import pytest

from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response.pulse import (
    plan_point, matched_blocks,
)

COMP = dict(segment_edges_ns=[0, 2000, 4000, 10000], multipliers=[1.2, 1.1, 1.05, 1.0])


def test_short_hold_return_includes_probe_and_retains_first_edge_history():
    point = plan_point(1, 0.5, 20, 2500, 8000, -2000, COMP)
    assert point.probe_us == 1
    assert point.read_us == 6.5
    assert point.cycle_us == 2526.5
    # At 2 us, the first edge has crossed 1.2 -> 1.1, the second is still at 1.2.
    assert (2., 9000) in point.events
    assert point.events[-1] == (5.5, 8000)  # both edges now see the 1.05 multiplier
    assert plan_point(1, .5, 20, 2500, 8000, -2000, None).events == (
        (0., -2000), (1.5, 8000))
    with pytest.raises(ValueError, match="DAC"):
        plan_point(1, .5, 20, 2500, 8000, -30000, COMP)


def test_matched_park_history_and_baselines():
    blocks = matched_blocks([1, 10, 500], .5, 20, 2500, [-68,-62,-26], [5, 8, 50])
    assert list(blocks) == ['target_ON', 'target_OFF', 'park_ON', 'park_OFF']
    for condition in ('ON', 'OFF'):
        points = [plan_point(d, .5, 20, 2500, 8000, -2000,
                             COMP if condition == 'ON' else None, park_hold_us=500.5)
                  for d in blocks['park_'+condition]]
        assert all(p.cycle_us == 3025.5 and p.events == points[0].events for p in points)
        assert [p.probe_us for p in points] == [505.5,508.5,550.5,2957.5,2963.5,2999.5]
    with pytest.raises(ValueError):
        matched_blocks([1,10,500], .5, 20, 2500, [-50,-35,-8], [5,8,50])


def board():
    qick = pytest.importorskip('qick')
    return qick.QickConfig(dict(
        board="ZCU216", fs_proc=430.08, refclk_freq=245.76,
        gens=[dict(type="axis_signal_gen_v4", tproc_ch=i+1, samps_per_clk=16,
                   dac=str(20+i if i<4 else 26+i), f_fabric=430.08, fs=6881.28,
                   b_dds=32, maxv=32766, maxv_scale=1.) for i in range(7)],
        tprocs=[dict(dmem_size=4096, pmem_size=8192, trig_output=0, start_pin=None)],
        readouts=[dict(tproc_ctrl=None, b_dds=32, fs=2457.6, f_fabric=307.2,
                       trigger_bit=14+i, tproc_ch=i, adc=str(20+2*i),
                       avg_maxlen=16384, buf_maxlen=1024, type="axis_readout_v2")
                  for i in range(2)]))


def config():
    return dict(res_ch=0, qubit_ch=1, ff_ch=3, ro_chs=[0], nqz=2, qubit_nqz=2,
                ff_nqz=1, mixer_freq=0., cavity_LO=0, reps=2, relax_delay=100.,
                adc_trig_offset=.5, res_phase=165., read_pulse_style="const",
                read_length=20., read_pulse_gain=5000, read_pulse_freq=7062.,
                qubit_pulse_style="const", qubit_length=.5, qubit_gain=900,
                ff_park_gain=8016, opx_hard_flux_steps=True, opx_persistent_park=True,
                opx_park_preroll_us=400., p3_matched=True, qua_shot_order=True)


def test_compile_matched_schedule():
    hw = board()
    from WorkingProjects.TLS_Spectroscopy.Client_modules.active_reset_OPX.qua_order import QUAFluxSpectroscopyProgram as Program
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.flux_predistortion import default_dc_tail_segment_edges
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Runners import TLSSpectroscopy as tls
    p = tls.P3_STEP_RESPONSE
    assert p["readout_after_park"] and p["baseline_rearm_us"] == 2500
    delays = p['t_vec_us']
    assert len(delays) == 55 and delays[-1] == 500
    edges = default_dc_tail_segment_edges(500000)
    cfg = config()
    cfg.update(flux_tail_compensation=dict(segment_edges_ns=edges,
                                          multipliers=np.linspace(1.1, 1, len(edges))))
    for hold, d in [(None, delays), (500.5, [5, 8, 50, 2457, 2499])]:
        cfg['p3_park_hold_us'] = hold
        prog = Program(hw, cfg, frequencies_mhz=[4700,4700.25,4700.5], dc_gains=[-4000],
                       hold_times_us=d, read_frequencies_mhz=[7062],
                       order="shot_frequency_dc_time", shots=3,
                       baseline_rearm_us=2500, post_readout_reset_us=0., readout_after_park=True)
        assert 0 < len(prog.compile()) < 8192
        assert prog.reps == 9 * len(d)
        assert len(prog.flux_points[0]) == len(d)
        assert all(point.events[-1][1] == 8016 for point in prog.flux_points[0])
        assert prog.flux_points[0][0].read_us == (506 if hold else 6.5)


def test_full_pulse_four_blocks_preflight_and_warmup(tmp_path, monkeypatch):
    hw = board()
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments import mP3FullPulse as full
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Runners import TLSSpectroscopy as tls
    cfg = dict(config(), qubit_freq_start=4690., qubit_freq_stop=4710., qubit_freq_expts=41)
    p = dict(tls.P3_STEP_RESPONSE)
    p['full_pulse'] = dict(p['full_pulse'], shots_corrected=2, shots_uncorrected=3, shots_park=2)
    calls = []

    def acquire(soc, soccfg, cfg, **kwargs):
        f = kwargs["frequencies_mhz"]
        calls.append((cfg["flux_tail_compensation"] is not None, cfg["shots"], len(f)))
        z = 1 + np.exp(-.5*((f - np.mean(f))/.45)**2)
        data = np.tile(z[:, None, None, None], (1, 1, len(kwargs['hold_times_us']), cfg['shots']))
        if cfg.get("p3_park_hold_us"):
            data[..., 0] = 1e6
        return data, np.zeros_like(data), {}

    monkeypatch.setattr(full, 'acquire_passive_flux_spectroscopy_grid', acquire)
    args = (None, hw, cfg, p, 'TL', tmp_path, -4000, COMP)
    with pytest.raises(ValueError, match='park_mhz'):
        full.run_full_pulse(*args)
    assert not calls
    p['full_pulse'].update(park_mhz=(4783,4803,.5), uncorrected_mhz=(4680,4720,.5))
    maps = full.run_full_pulse(*args)
    assert calls == [(True,2,41), (False,3,81), (True,3,41), (False,3,41)]
    for m in maps.values():
        assert m['park']['magnitude_dbm'].max() < 7
        assert m['park']['time_us'][0] == -68
        assert m['park']['time_us'][-1] == 550.5
    assert len(list(tmp_path.rglob("*.pkl"))) == 4
    assert len(list(tmp_path.rglob("*.h5"))) == 4
    assert list(tmp_path.rglob("*spectra.png"))


def test_check_only_does_not_carry_stale_correction(monkeypatch):
    pytest.importorskip("qick")
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Runners import TLSSpectroscopy as tls
    from types import SimpleNamespace
    monkeypatch.setitem(tls.P3_STEP_RESPONSE, "fit_correction", False)
    def run(*args, **kw):
        assert not kw["fit_rise_decay_bump_dc_correction"]
        return SimpleNamespace(data={})
    monkeypatch.setattr(tls, "_run_step3_experiment", run)
    assert tls.run_step3a_step_response_fit(None, None, None) is None


def test_park_frequency_and_p4_timing(tmp_path):
    hw = board()
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mQubitFluxStepResponse import QubitFluxStepResponse
    from WorkingProjects.TLS_Spectroscopy.Client_modules.active_reset_OPX.qua_order import QUAFluxSpectroscopyProgram
    lookup = tmp_path/'lookup.csv'
    lookup.write_text("dac,Hz\n-4000,7060000000\n8016,7062000000\n")
    cfg = dict(config(), readout_after_park=True, qubit_freq_start=4700.,
               qubit_freq_stop=4701., qubit_freq_expts=5)
    exp = QubitFluxStepResponse(soccfg=hw, cfg=cfg, element="TL", path="TL", outerFolder=tmp_path,
        t_vec=[1000,2000,3000], dc_offset=-4000, baseline_dc_offset=8016,
        flux_fit_params=[4.79,.4,60000,8016,.3,0.], resonator_lookup_csv=lookup)
    assert exp.resonator_if == 7062e6
    cfg.update(flux_tail_compensation=COMP)
    prog = QUAFluxSpectroscopyProgram(hw, cfg, frequencies_mhz=[4700,4700.5], dc_gains=[-4000,-3500],
        hold_times_us=[5.], read_frequencies_mhz=[7062,7062],
        order="shot_dc_frequency_time", shots=2, baseline_rearm_us=2500.,
        post_readout_reset_us=2500., readout_after_park=True)
    assert len(prog.compile()) < 8192
    assert prog.flux_points[1][0].read_us == 10.5
    assert prog.flux_points[1][0].events[-1][1] == 8016


def test_runner_stays_offline_and_stops_unreviewed_handoff(monkeypatch):
    pytest.importorskip("qick")
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Runners import TLSSpectroscopy as tls
    monkeypatch.setattr(tls, 'makeProxy', lambda: pytest.fail("connected before preflight"))
    tls.main()
    monkeypatch.setitem(tls.P3_STEP_RESPONSE, "run_fit", True)
    monkeypatch.setitem(tls.P3_STEP_RESPONSE, "fit_correction", False)
    monkeypatch.setitem(tls.P3_STEP_RESPONSE, "run_correct", True)
    with pytest.raises(ValueError, match="check-only"):
        tls.main()


def test_five_point_handoff_uses_integer_gains_and_same_recovery(monkeypatch, tmp_path):
    hw = board()
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Runners import TLSSpectroscopy as tls
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Experiments.mT1VsFlux import T15PointVsFlux
    monkeypatch.setattr(tls, 'BASELINE_DC_OFFSET', 8016)
    monkeypatch.setattr(tls, 'BaseConfig', dict(config(), qubit_pi_gain=900, qubit_pi_freq=4793.2))
    monkeypatch.setattr(tls, 'FLUX_FIT_PARAMS', [15., .2, 100000., 8016., .3, 0.])
    monkeypatch.setattr(tls, '_load_correction', lambda source, folder: COMP)
    p = dict(tls.P6_5PT_T1, dc_min=-4000, dc_max=0, freq_step_mhz=1.)
    monkeypatch.setattr(tls, 'P6_5PT_T1', p)
    def inspect(factory, duration, **kw):
        exp = factory({})
        assert isinstance(exp, T15PointVsFlux)
        assert exp.cfg['flux_predistortion_return_prefix_us'] == 5.
        assert exp.cfg['flux_predistortion_recovery_us'] == 5.
        assert exp.cfg['ff_park_gain'] == 8016
        assert exp.cfg['opx_t1_3pt_gain_lookup']
        assert np.all(exp.dc_vec == np.rint(exp.dc_vec))
        assert np.all(np.diff(exp.dc_vec) > 0)
        assert duration is None and kw['reprobe_s'] == 1800
        return 'test.csv'
    monkeypatch.setattr(tls, '_run_one_stop_t1', inspect)
    assert tls.run_step6_5pt_t1(tmp_path, None, hw, {'test':1}, 'p3.json') == 'test.csv'


def test_clipped_gain_and_inconsistent_reference_are_rejected():
    with pytest.raises(ValueError, match='clipped'):
        plan_point(1, .5, 20, 2500, 8000, -2000, dict(COMP, gain_sweep_multiplier_clipped=True))
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response.pulse import validate_timing
    saved = dict(qubit_length=.5, read_length=20., baseline_rearm_us=2500., readout_after_park=True,
                 flux_predistortion_recovery_us=5., p3_matched=True)
    correction = dict(metadata=dict(p3_timing=saved, p3_read_mhz=7062.))
    cfg = dict(saved, read_pulse_freq=7062.)
    validate_timing(cfg, correction)
    with pytest.raises(ValueError, match='qubit_length'):
        validate_timing(dict(cfg, qubit_length=1.), correction)
    with pytest.raises(ValueError, match='park'):
        validate_timing(dict(cfg, read_pulse_freq=7061.), correction)
