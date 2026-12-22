"""Per-qubit drive Nyquist zone (Qubit.drive_nqz): the zone travels with the qubit's gains.

A qubit above fs/2 has two drive paths with different pi gains (zone 2 direct, or the zone-1
image at fs - f); the device stores the gains of one path, so the cfg's qubit_nqz must follow
the pulse qubit in regime A (build_context) and regime B (rebuild_singleshot_config).
docs/adding_a_device.md#drive-nyquist-zone
"""

import dataclasses
import warnings

import pytest
import pyvisa

from devices.archive.CSTQ03_2026_10_01 import DEVICE
from qicklab.core import context as context_module
from qicklab.core import fakes
from qicklab.core.config import pulse_drive_nqz, rebuild_singleshot_config
from qicklab.core.device import Device, Qubit, Readout, Setup
from qicklab.core.session import Session, Step, connect, run_step

pytestmark = pytest.mark.filterwarnings("ignore:CSTQ03")  # Device.validate's soft warnings

ZONE2 = DEVICE.with_qubit(2, drive_nqz=2)  # archive Q2: a zone-2 qubit at the board's fs


@pytest.fixture
def fake_board(monkeypatch):
    monkeypatch.setattr(context_module, "makeProxy", fakes.fake_make_proxy)
    monkeypatch.setattr(pyvisa, "ResourceManager", fakes.FakeResourceManager)


def _one_qubit(**changes):
    q = Qubit(freq=4493.65, gain=2274, sigma=0.02, readout=Readout(freq=7524.5, gain=1000))
    q = dataclasses.replace(q, **changes)
    return Device(name="T", cooldown="2026-01-01", data_root="D:/x", qubits={1: q}, setup=Setup())


def test_legacy_entry_is_unchanged_without_a_drive_zone():
    assert all("nqz" not in e["Qubit"] for e in DEVICE.legacy_parameters().values())
    params = ZONE2.legacy_parameters()
    assert params["2"]["Qubit"]["nqz"] == 2
    assert list(params["2"]["Qubit"]) == [*DEVICE.legacy_parameters()["2"]["Qubit"], "nqz"]
    assert params["1"] == DEVICE.legacy_parameters()["1"]


def test_effective_drive_zone_falls_back_to_the_board():
    assert ZONE2.drive_nqz(2) == 2 and ZONE2.drive_nqz(1) == 1


@pytest.mark.parametrize("bad", [3, 0, True, 2.0, "2"])
def test_validate_rejects_a_bad_drive_zone(bad):
    with pytest.raises(ValueError, match="drive_nqz must be None, 1 or 2"):
        _one_qubit(drive_nqz=bad).validate()


def test_zone_check_uses_each_qubits_own_zone():
    soccfg = {"gens": [{"fs": 6881.28}, {"fs": 6881.28}]}
    for zone, warned in ((None, True), (2, False)):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            report = _one_qubit(drive_nqz=zone).validate(soccfg)
        msgs = [str(w.message) for w in caught]
        assert (
            any("Q1 qubit 4493.65 MHz is in Nyquist zone 2 with nqz 1" in m for m in msgs) is warned
        )
        line = next(r for r in report if r.startswith("Q1 qubit"))
        assert f"nqz {zone or 1}" in line


def test_regime_a_config_takes_the_pulse_qubits_zone(fake_board):
    ctx = connect(Session(ZONE2, qubit_readout=2, qubit_pulse=2))
    assert ctx.config["qubit_nqz"] == 2
    plain = connect(Session(DEVICE, qubit_readout=2, qubit_pulse=2))
    assert plain.config["qubit_nqz"] == 1
    assert list(ctx.config) == list(plain.config)  # same keys, same order
    assert {k: v for k, v in ctx.config.items() if k != "qubit_nqz"} == {
        k: v for k, v in plain.config.items() if k != "qubit_nqz"
    }
    other = connect(Session(ZONE2, qubit_readout=2, qubit_pulse=1))  # readout Q2, pulse Q1
    assert other.config["qubit_nqz"] == 1


def test_regime_b_config_takes_the_pulse_qubits_zone(fake_board):
    seen = []
    probe = Step("probe", lambda ctx: seen.append(ctx.config), "B")
    ctx = connect(Session(ZONE2, qubit_readout=2, qubit_pulse=2))
    run_step(ctx, probe)
    assert seen[-1]["qubit_nqz"] == 2
    ctx = connect(Session(DEVICE, qubit_readout=2, qubit_pulse=2))
    run_step(ctx, probe)
    assert seen[-1]["qubit_nqz"] == 1


def test_regime_b_refuses_pulse_qubits_in_different_zones(fake_board):
    ctx = connect(Session(ZONE2, qubit_readout=2, qubit_pulse=2))
    ss = Session(ZONE2, 2, 2).groups()["single_shot"] | {"Qubit_Pulse": [2, 1]}
    with pytest.raises(ValueError, match="different drive Nyquist zones"):
        rebuild_singleshot_config(ctx, ss)


@pytest.mark.parametrize("group", [[1], [1, 2]])
def test_regime_b_refuses_a_group_that_does_not_start_with_the_driven_qubit(fake_board, group):
    """The programs play the session's f_ge / qubit_gain. A single-shot group that named another
    qubit used to save that qubit's f_ges / qubit_gains beside data taken on the session's."""
    ctx = connect(Session(DEVICE, qubit_readout=2, qubit_pulse=2))
    ss = Session(DEVICE, 2, 2).groups()["single_shot"]
    before = ctx.config
    with pytest.raises(ValueError, match="the session drives qubit 2"):
        rebuild_singleshot_config(ctx, ss | {"Qubit_Pulse": group})
    assert ctx.config is before  # refused before anything changed
    rebuild_singleshot_config(ctx, ss | {"Qubit_Pulse": [2, 1]})
    assert ctx.config["f_ges"][0] == ctx.config["f_ge"]
    assert ctx.config["qubit_gains"][0] == ctx.config["qubit_gain"]


def test_pulse_drive_nqz_is_none_for_legacy_parameters():
    params = DEVICE.legacy_parameters()
    assert pulse_drive_nqz(params, [1, 2]) is None
    params = ZONE2.legacy_parameters()
    assert pulse_drive_nqz(params, [2]) == 2
    assert pulse_drive_nqz(params, [1]) is None  # Q1 sets none: the legacy config
