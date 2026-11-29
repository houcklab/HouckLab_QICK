"""TWPA scripts with TRANSMISSION_SOURCE = "rfsoc" (hardware-free).

`RfsocS21` compiles the real CavitySpecFFProg once per signal frequency against the synthetic
QICK board of qicklab.core.fakes (FakeSocCfg / FakeSoc). flux_sweep, pump_sweep and gain_compare
run their main() with ``--rfsoc``: they must never open the PNA-X, must save the RFSoC grid and
settings under the same npz layout, and log an ``rfsoc`` entry (``pnax`` null) in the state log.
Fakes for the SynthHD, YOKO and PNA-X come from tests/test_twpa_state.py.
"""

import importlib
import json
import sys
import types

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from qicklab.core import fakes  # noqa: E402
from qicklab.hardware.yoko import TWPA_YOKO_ADDRESS  # noqa: E402
from qicklab.twpa import common, rfsoc_s21  # noqa: E402
from tests.test_twpa_state import FakePnax, FakeSynth, FakeYoko  # noqa: E402

SCRIPTS = (
    "qicklab.hardware.synthhd",
    "qicklab.twpa.flux_sweep",
    "qicklab.twpa.pump_sweep",
    "qicklab.twpa.gain_compare",
)


@pytest.fixture
def env(monkeypatch, tmp_path):
    """Fake instruments and the synthetic RFSoC; argv selects --rfsoc; logs and data in tmp_path."""
    fake = types.ModuleType("pywindfreak")
    fake.SynthHD = FakeSynth
    monkeypatch.setitem(sys.modules, "pywindfreak", fake)
    FakeSynth.instances.clear()
    state_dir = tmp_path / "state"
    monkeypatch.setattr(common, "TWPA_STATE_DIR", str(state_dir))
    yoko, pnax, opened = FakeYoko(), FakePnax(), []

    def open_resource(address):
        opened.append(address)
        return yoko if address == TWPA_YOKO_ADDRESS else pnax

    rm = types.SimpleNamespace(open_resource=open_resource)
    monkeypatch.setattr("pyvisa.ResourceManager", lambda: rm)
    monkeypatch.setattr("builtins.input", lambda *a: "yes")
    monkeypatch.setattr("time.sleep", lambda s: None)
    monkeypatch.setattr(sys, "argv", ["prog", "--rfsoc"])
    monkeypatch.setattr(rfsoc_s21, "make_proxy", fakes.fake_make_proxy)
    for name in SCRIPTS:
        monkeypatch.delitem(sys.modules, name, raising=False)
    yield types.SimpleNamespace(
        yoko=yoko, pnax=pnax, opened=opened, state_dir=state_dir, data_dir=tmp_path / "data"
    )
    plt.close("all")
    for name in SCRIPTS:
        sys.modules.pop(name, None)


def read_log(state_dir):
    with open(state_dir / common.TWPA_STATE_FILE, encoding="utf-8") as f:
        return [json.loads(line) for line in f]


def load_npz(data_dir, tag):
    (f,) = data_dir.glob(f"*_{tag}.npz")
    with np.load(f) as z:
        return {k: z[k] for k in z.files}


def assert_pnax_untouched(env, mod):
    assert mod.PNAX_ADDRESS not in env.opened
    assert env.pnax.writes == [] and not env.pnax.closed


# --- rfsoc_s21 --------------------------------------------------------------------------------


def test_transmission_source_constant_and_flags():
    pick = rfsoc_s21.transmission_source
    assert pick("pnax", []) == "pnax" and pick("rfsoc", []) == "rfsoc"
    assert pick("pnax", ["--rfsoc"]) == "rfsoc" and pick("rfsoc", ["--pnax"]) == "pnax"
    assert pick("pnax", ["--off", "--rfsoc"]) == "rfsoc"  # other flags pass through
    with pytest.raises(ValueError, match="not both"):
        pick("pnax", ["--pnax", "--rfsoc"])
    with pytest.raises(ValueError, match="TRANSMISSION_SOURCE"):
        pick("vna", [])


def test_signal_grid_and_settings_are_validated_before_any_hardware():
    np.testing.assert_allclose(rfsoc_s21.signal_freqs_hz("BAND", 7e9, 8e9, 3), [7e9, 7.5e9, 8e9])
    assert rfsoc_s21.signal_freqs_hz("CW", 7e9, 8e9, 3, 7.1e9).tolist() == [7.1e9]
    for args in [
        ("SWEEP", 7e9, 8e9, 3),
        ("BAND", 8e9, 7e9, 3),
        ("BAND", 7e9, 8e9, 1),
        ("CW", 7e9, 8e9, 3, 0.0),
    ]:
        with pytest.raises(ValueError, match="RFSOC_"):
            rfsoc_s21.signal_freqs_hz(*args)
    with pytest.raises(ValueError):
        rfsoc_s21.RfsocS21([7e9], gain=40000, reps=10)  # above the DAC full scale
    with pytest.raises(ValueError, match="RFSOC_REPS"):
        rfsoc_s21.RfsocS21([7e9], gain=1000, reps=0)
    with pytest.raises(ValueError, match="> 0 Hz"):
        rfsoc_s21.RfsocS21([0.0], gain=1000, reps=10)
    with pytest.raises(RuntimeError, match="connect"):
        rfsoc_s21.RfsocS21([7e9], gain=1000, reps=10).measure()


def test_measure_compiles_one_transmission_program_per_frequency(monkeypatch):
    monkeypatch.setattr(rfsoc_s21, "make_proxy", fakes.fake_make_proxy)
    seen = []

    class Spy(rfsoc_s21.CavitySpecFFProg):
        def __init__(self, soccfg, cfg):
            seen.append(dict(cfg))
            super().__init__(soccfg, cfg)

    monkeypatch.setattr(rfsoc_s21, "CavitySpecFFProg", Spy)
    freqs = [6.9e9, 7.2e9, 7.65e9]
    rfsoc = rfsoc_s21.RfsocS21(freqs, gain=1200, reps=20, rounds=2).connect()
    trace = rfsoc.measure()

    assert trace.shape == (3,) and np.iscomplexobj(trace) and np.isfinite(trace).all()
    assert [c["pulse_freq"] for c in seen] == pytest.approx([6900.0, 7200.0, 7650.0])  # MHz
    cfg = seen[0]
    assert (cfg["pulse_gain"], cfg["reps"], cfg["rounds"]) == (1200, 20, 2)
    assert cfg["length"] == pytest.approx(cfg["adc_trig_offset"] + cfg["readout_length"])
    assert (cfg["res_ch"], cfg["ro_chs"], cfg["nqz"]) == (0, [0], 2)  # BASE_CONFIG wiring
    s = rfsoc.settings()
    assert (s["n_points"], s["f_start_hz"], s["f_stop_hz"]) == (3, 6.9e9, 7.65e9)
    assert set(rfsoc.npz_fields()) == {f"rfsoc_{k}" for k in s}
    shot_us = rfsoc.adc_offset_us + rfsoc.readout_length_us + 10.0 + rfsoc.relax_delay_us
    assert rfsoc.trace_time_s() == pytest.approx(3 * 20 * 2 * shot_us * 1e-6)
    rfsoc.output_off()  # FakeSoc records reset_gens; never raises


# --- the three scripts with --rfsoc ----------------------------------------------------------------


@pytest.mark.parametrize("mode, n_sig", [("BAND", 4), ("CW", 1)])
def test_flux_sweep_rfsoc_runs_on_the_synthetic_board(env, monkeypatch, mode, n_sig):
    env.yoko.on, env.yoko.level = False, 0.0
    mod = importlib.import_module("qicklab.twpa.flux_sweep")
    monkeypatch.setattr(mod, "SAVE_DIR", str(env.data_dir))
    monkeypatch.setattr(mod, "I_START_uA", -1.0)
    monkeypatch.setattr(mod, "I_STOP_uA", 1.0)
    monkeypatch.setattr(mod, "N_BIAS_POINTS", 3)
    monkeypatch.setattr(mod, "RFSOC_MEAS_MODE", mode)
    monkeypatch.setattr(mod, "RFSOC_N_FREQ_POINTS", 4)
    monkeypatch.setattr(mod, "RFSOC_REPS", 10)
    mod.main()

    d = load_npz(env.data_dir, mod.RUN_TAG)
    assert str(d["transmission_source"]) == "rfsoc" and str(d["meas_mode"]) == mode
    assert d["s21_band"].shape == (3, n_sig) and np.isfinite(d["mean_band_dB"]).all()
    expect = (
        [mod.RFSOC_CW_FREQ_HZ]
        if mode == "CW"
        else np.linspace(mod.RFSOC_F_START_HZ, mod.RFSOC_F_STOP_HZ, 4)
    )
    np.testing.assert_allclose(d["pnax_freq_hz"], expect)
    assert int(d["rfsoc_gain"]) == mod.RFSOC_GAIN and int(d["rfsoc_reps"]) == 10
    assert not [k for k in d if k.startswith("pnax_") and k != "pnax_freq_hz"]

    (entry,) = read_log(env.state_dir)
    assert entry["outcome"] == "completed" and entry["completed_points"] == 3
    assert entry["pnax"] is None and entry["rfsoc"]["n_points"] == n_sig
    assert entry["rfsoc"]["meas_mode"] == mode and entry["rfsoc"]["gain"] == mod.RFSOC_GAIN
    assert entry["bias"]["bias_uA"] == pytest.approx(0.0)  # ramped back to 0 on exit
    assert_pnax_untouched(env, mod)


def test_flux_sweep_pnax_flag_overrides_an_rfsoc_constant(env, monkeypatch):
    env.yoko.on, env.yoko.level = False, 0.0
    mod = importlib.import_module("qicklab.twpa.flux_sweep")
    monkeypatch.setattr(sys, "argv", ["prog", "--pnax"])
    monkeypatch.setattr(mod, "TRANSMISSION_SOURCE", "rfsoc")
    monkeypatch.setattr(mod, "SAVE_DIR", str(env.data_dir))
    monkeypatch.setattr(mod, "N_BIAS_POINTS", 2)
    monkeypatch.setattr(mod, "I_STOP_uA", 0.5)
    monkeypatch.setattr(
        mod, "measure_s21_band", lambda pnax, n: np.ones(mod.PNAX_N_FREQ_POINTS, complex)
    )
    monkeypatch.setattr(rfsoc_s21, "make_proxy", None)  # calling it would fail the test
    mod.main()
    assert str(load_npz(env.data_dir, mod.RUN_TAG)["transmission_source"]) == "pnax"
    (entry,) = read_log(env.state_dir)
    assert entry["rfsoc"] is None and entry["pnax"]["address"] == mod.PNAX_ADDRESS
    assert env.pnax.closed and "SOUR:POW1:MODE OFF" in env.pnax.writes


def test_pump_sweep_rfsoc_ranks_on_gain_and_leaves_pump_off(env, monkeypatch, capsys):
    n_f, n_p, n_sig, best = 5, 4, 6, (2, 1)
    mod = importlib.import_module("qicklab.twpa.pump_sweep")
    monkeypatch.setattr(mod, "SAVE_DIR", str(env.data_dir))
    monkeypatch.setattr(mod, "N_FREQ_POINTS", n_f)
    monkeypatch.setattr(mod, "N_POWER_POINTS", n_p)
    monkeypatch.setattr(mod, "RFSOC_N_FREQ_POINTS", n_sig)
    pump_hz = np.linspace(mod.F_START_GHz, mod.F_STOP_GHz, n_f) * 1e9
    powers = np.linspace(mod.P_START_dBm, mod.P_STOP_dBm, n_p)
    calls = []

    def measure(self):
        """Synthetic RFSoC trace: a slow drift, +3 dB with the pump on, +12 dB at `best`."""
        ch = FakeSynth.instances[-1][mod.PUMP_CHANNELS[0]]
        i = int(np.argmin(np.abs(pump_hz - ch.frequency)))
        j = int(np.argmin(np.abs(powers - ch.power)))
        calls.append(ch.rf_enable)
        db = 0.1 * len(calls) + ((12.0 if (i, j) == best else 3.0) if ch.rf_enable else 0.0)
        return np.full(self.freqs_hz.size, 10 ** (db / 20.0), dtype=complex)

    monkeypatch.setattr(rfsoc_s21.RfsocS21, "measure", measure)
    mod.main()

    assert len(calls) == n_f * (n_p + 1)  # one pump-OFF reference per row, as with the PNA-X
    d = load_npz(env.data_dir, mod.RUN_TAG)
    assert str(d["transmission_source"]) == "rfsoc"
    assert d["s21_off"].shape == (n_f, n_sig) and d["s21_band"].shape == (n_f, n_p, n_sig)
    assert np.unravel_index(np.nanargmax(d["gain_band_dB"]), (n_f, n_p)) == best
    assert int(d["rfsoc_n_points"]) == n_sig and "pnax_if_bw_hz" not in d
    (entry,) = read_log(env.state_dir)
    assert entry["outcome"] == "completed" and entry["pnax"] is None
    assert entry["rfsoc"]["n_points"] == n_sig
    assert [p["rf_enable"] for p in entry["pump"]] == [False] * len(mod.PUMP_CHANNELS)
    assert_pnax_untouched(env, mod)
    out = capsys.readouterr().out
    assert "Best pump point" in out and "s/point RFSoC" in out


def test_gain_compare_rfsoc_gain_and_pump_left_on(env, monkeypatch, capsys):
    n_rep, n_sig = 3, 5
    mod = importlib.import_module("qicklab.twpa.gain_compare")
    monkeypatch.setattr(mod, "SAVE_DIR", str(env.data_dir))
    monkeypatch.setattr(mod, "N_REPEATS", n_rep)
    monkeypatch.setattr(mod, "RFSOC_N_FREQ_POINTS", n_sig)
    monkeypatch.setattr(mod, "LEAVE_PUMP_ON", True)  # the leave-on path; the default may be off

    def measure(self):
        on = FakeSynth.instances[-1][mod.PUMP_CHANNELS[0]].rf_enable
        return np.full(self.freqs_hz.size, 10 ** ((15.0 if on else 0.0) / 20.0), dtype=complex)

    monkeypatch.setattr(rfsoc_s21.RfsocS21, "measure", measure)
    mod.main()

    d = load_npz(env.data_dir, mod.RUN_TAG)
    assert str(d["transmission_source"]) == "rfsoc" and int(d["completed_repeats"]) == n_rep
    np.testing.assert_allclose(
        d["freqs_Hz"], np.linspace(mod.RFSOC_F_START_HZ, mod.RFSOC_F_STOP_HZ, n_sig)
    )
    gain = 20 * np.log10(np.abs(d["s21_on"])) - 20 * np.log10(np.abs(d["s21_off"]))
    np.testing.assert_allclose(gain, 15.0)
    assert int(d["rfsoc_gain"]) == mod.RFSOC_GAIN and "pnax_power_dbm" not in d
    (entry,) = read_log(env.state_dir)
    assert entry["outcome"] == "completed" and entry["pnax"] is None
    assert entry["rfsoc"]["n_points"] == n_sig and entry["pump"][0]["rf_enable"] is True
    assert_pnax_untouched(env, mod)
    assert "Pump left ON" in capsys.readouterr().out
