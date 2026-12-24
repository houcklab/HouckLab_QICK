"""yoko_fixed=True holds the charge bias in every step (qicklab.hardware.yoko.HeldYoko).

Hardware-free: every step that can move the bias runs on the fakes (Session + PLAN, as a dry run
does), with and without the flag, and the writes the fake GS200 received are compared.
docs/hardware.md#holding-the-bias-yoko_fixed
"""

import dataclasses
import re
from pathlib import Path

import numpy as np
import pytest

from devices.archive.CSTQ03_2026_10_01 import DEVICE
from qicklab.core import fakes
from qicklab.core.session import Session, run
from qicklab.hardware.yoko import BiasHeldError, HeldYoko, bias_held, ramp_to
from qicklab.runs import recipes as R

pytestmark = pytest.mark.filterwarnings("ignore:CSTQ03")  # Device.validate's soft warnings

BIAS_V = 0.002
ROOT = Path(__file__).resolve().parents[1]


class _Yoko:
    resource_name = "GPIB1::9::INSTR"

    def __init__(self, level):
        self.level, self.writes, self.closed = level, [], False

    def query(self, cmd):
        return repr(self.level)

    def write(self, cmd):
        self.writes.append(cmd)

    def close(self):
        self.closed = True


def test_a_held_yoko_reads_and_closes_but_never_writes():
    raw = _Yoko(BIAS_V)
    held = HeldYoko(raw, BIAS_V)
    assert float(held.query(":SOUR:LEV?")) == BIAS_V and held.held_v == BIAS_V
    assert held.resource_name == "GPIB1::9::INSTR"
    for move in (
        lambda: held.write(":OUTP OFF"),
        lambda: ramp_to(held, 0.0),
        lambda: ramp_to(held, BIAS_V),
    ):
        with pytest.raises(BiasHeldError, match="yoko_fixed=True holds the charge bias at 0.002 V"):
            move()
    with pytest.raises(AttributeError):  # no way around write()
        held.write_raw(b":SOUR:LEV 1")
    assert raw.writes == []
    held.close()
    assert raw.closed


def test_bias_held_says_what_the_step_does_instead(capsys):
    assert bias_held(_Yoko(BIAS_V), "Step", "x") is False and bias_held(None, "Step", "x") is False
    assert capsys.readouterr().out == ""
    assert bias_held(HeldYoko(_Yoko(BIAS_V), BIAS_V), "Step", "one spectrum") is True
    assert capsys.readouterr().out == ("[Step] yoko_fixed: bias held at 2.000 mV; one spectrum\n")


GRID = {"voltage_start": 0.0, "voltage_end": 0.0015, "voltage_step": 0.0005}  # 3 biases
# every step whose run can write to the charge yoko, with settings that make it do so
MOVING_STEPS = {
    "charge_sweep": lambda: R.charge_sweep(),  # the grid is the session's charge group
    "charge_transmission_sweep": lambda: R.charge_transmission_sweep(**GRID),
    "two_tone_charge_dispersion_quasicw": lambda: R.two_tone_charge_dispersion_quasicw(
        df=50.0, max_voltage_tries=3, center_peak_tol_mhz=0.0
    ),
    "modified_ramsey_control": lambda: R.modified_ramsey_control(
        cd_max_mhz=1.0, cd_period_mv=6.0, max_voltage_tries=3, ramsey=R.modified_ramsey(df=0.5)
    ),
    "auto_coherence": lambda: R.auto_coherence(skip_sweet_spot_search=False, ss_max_tries=3),
    "undriven_single_shot sweep": lambda: R.undriven_single_shot(
        shots=500, charge_sweep=True, charge_settle_s=0, **GRID
    ),
    "undriven_single_shot park": lambda: R.undriven_single_shot(
        shots=500, charge_park_every=1, charge_settle_s=0, repeat=2, **GRID
    ),
    "undriven_readout_optimize": lambda: R.undriven_readout_optimize(
        freq_pts=2, gain_pts=1, shots=500, confirm_shots=0, charge_settle_s=0, **GRID
    ),
}


def _yoko_writes(plan, held, data_root):
    """The writes the fake GS200 got from connect to disconnect of a dry run of `plan`."""
    start = len(fakes.STATE.yoko)
    device = dataclasses.replace(DEVICE, data_root=data_root.as_posix())  # not the lab share
    session = Session(device, 5, 5, bias_v=BIAS_V, yoko_fixed=held, charge=GRID)
    np.random.seed(0)
    (entry,) = run(session, plan, dry_run=True)
    assert entry["status"] == "ok", entry
    return [c for c in fakes.STATE.yoko[start:] if c.startswith("W ")]


@pytest.mark.parametrize("name", MOVING_STEPS)
def test_no_step_moves_a_held_bias(name, capsys, tmp_path):
    connect_only = _yoko_writes(
        [R.transmission_fit(reps=2, rounds=1)], held=True, data_root=tmp_path
    )
    assert connect_only[-1] == f"W :SOUR:LEV {BIAS_V}"  # the one ramp, at connect
    capsys.readouterr()

    assert _yoko_writes([MOVING_STEPS[name]()], held=True, data_root=tmp_path) == connect_only
    out = capsys.readouterr().out
    assert "bias 0.002 V (HELD: yoko_fixed, no step moves it)" in out  # the plan line
    assert "held at 0.002 V, no step moves it" in out  # connect
    assert "yoko_fixed: bias held at 2.000 mV; " in out  # what the step does instead

    # the same step does move a bias that is not held: the check above is not vacuous
    assert len(_yoko_writes([MOVING_STEPS[name]()], held=False, data_root=tmp_path)) > len(
        connect_only
    )
    assert "HELD" not in capsys.readouterr().out


def test_every_module_that_ramps_the_bias_is_covered_above():
    """A new ramp_to caller must ask bias_held() and join MOVING_STEPS."""
    callers = {
        path.relative_to(ROOT / "qicklab").as_posix()
        for path in (ROOT / "qicklab").rglob("*.py")
        if re.search(r"^\s*ramp_to\(", path.read_text(encoding="utf-8"), re.MULTILINE)
    }
    assert callers == {
        "core/context.py",  # connect: the one ramp before the bias is held
        "experiments/undriven_readout_optimize.py",
        "experiments/undriven_single_shot.py",
        "runs/auto_coherence.py",  # also modified_ramsey_control, through find_sweet_spot
        "runs/charge_dispersion.py",
        "runs/charge_sweep.py",
        "runs/single_shot.py",
    }
