"""Hardware-free tests of the undriven single-shot event trigger (a tProc marker-pin pulse on
chosen shots, to start an external instrument).

The programs compile against both synthetic boards; the experiment runs end to end on FakeSoc.
docs/experiments/undriven_single_shot.md#event-trigger

    python -m pytest tests/test_undriven_event_trigger.py
"""

import os
import types

import h5py
import numpy as np
import pytest

import qicklab.experiments.undriven_single_shot as us_mod
import qicklab.runs.single_shot as ss_mod
from qicklab.analysis.live_rate_monitor import MonitorCore
from qicklab.core.fakes import FakeSoc
from qicklab.hardware.board import BaseConfig
from tests.regression import capture


@pytest.fixture(params=capture.VARIANTS)
def soccfg(request):
    return capture.FakeSocCfg(request.param)


def _cfg(**overrides):
    cfg = dict(BaseConfig)
    cfg.update(
        {
            "length": 3.3,
            "readout_length": 3.0,
            "adc_trig_offset": 0.3,
            "pulse_freq": 7095.4,
            "pulse_gain": 1500,
            "f_ge": 2651.0,
            "sigma": 0.08,
            "qubit_gain": 4200,
            "flattop_length": None,
            "relax_delay": 20.0,
            "shots": 1000,
        }
    )
    cfg.update(overrides)
    return cfg


def _event_cfg(shot=7, every=None, pin=1, width_us=1.0, **overrides):
    return _cfg(
        event_trigger_shot=shot,
        event_trigger_every=every,
        event_trigger_pin=pin,
        event_trigger_width_us=width_us,
        **overrides,
    )


def _prog(soccfg, cfg, pi_reference=False):
    base = (
        us_mod.UndrivenSingleShotPiRefProgram if pi_reference else us_mod.UndrivenSingleShotProgram
    )
    return us_mod._with_event_trigger(base)(soccfg, cfg)


def _strip_event(plist):
    """The prog_list without the event instructions (the initial register load and the
    EVENT_TRIGGER .. EVENT_SKIP block) and without labels."""
    out, inside = [], False
    for inst in plist:
        if inst.get("label") == "EVENT_TRIGGER":
            inside = True
        if inst.get("label") == "EVENT_SKIP":
            inside = False
        if inside or (inst["name"] == "regwi" and inst["args"][:2] == (0, us_mod._EVENT_REG)):
            continue
        out.append((inst["name"], tuple(inst["args"])))
    return out


def _plain(plist):
    return [(inst["name"], tuple(inst["args"])) for inst in plist]


def _block(prog):
    plist = prog.prog_list
    start = next(i for i, x in enumerate(plist) if x.get("label") == "EVENT_TRIGGER")
    end = next(i for i, x in enumerate(plist) if x.get("label") == "EVENT_SKIP")
    return plist[start:end], plist[end]


@pytest.mark.parametrize("pi_reference", [False, True])
def test_event_program_is_the_plain_program_plus_the_trigger(soccfg, pi_reference):
    """Same instructions, same synci, same shot period: only the trigger block is added."""
    base = (
        us_mod.UndrivenSingleShotPiRefProgram if pi_reference else us_mod.UndrivenSingleShotProgram
    )
    plain = base(soccfg, _cfg())
    prog = _prog(soccfg, _event_cfg(), pi_reference)
    assert not plain.event_trigger and prog.event_trigger
    assert _strip_event(prog.prog_list) == _plain(plain.prog_list)
    assert prog.scheduled_rep_period_cycles() == plain.scheduled_rep_period_cycles()
    if pi_reference:
        assert prog.scheduled_pi_offset_cycles() == plain.scheduled_pi_offset_cycles()


def test_trigger_block_fires_the_pin_on_the_chosen_shot(soccfg):
    prog = _prog(soccfg, _event_cfg(shot=7, pin=2, width_us=1.5))
    init = [x for x in prog.prog_list if x["name"] == "regwi" and x["args"][:2] == (0, 1)]
    assert [x["args"][2] for x in init] == [7]
    block, skip = _block(prog)
    names = [x["name"] for x in block]
    assert names == ["condj", "regwi", "seti", "seti"]  # once: no mathi
    # jump over the pulse unless r15 (AveragerProgram's shot counter) == r1
    assert tuple(block[0]["args"]) == (0, 15, "!=", 1, "EVENT_SKIP")
    bit = soccfg["tprocs"][0]["output_pins"][2]
    assert block[1]["args"][2] == 1 << bit[2]
    (port_on, _, _, t_on), (port_off, _, reg_off, t_off) = (
        tuple(block[2]["args"]),
        tuple(block[3]["args"]),
    )
    assert port_on == port_off == bit[1] and reg_off == 0
    assert t_off - t_on == prog.us2cycles(1.5)
    # starts EVENT_TRIGGER_GAP_US after the readout window, ends before the relax sync
    assert skip["name"] == "synci"
    window_end = skip["args"][0] - prog.us2cycles(20.0)
    assert t_on == window_end + prog.us2cycles(us_mod.EVENT_TRIGGER_GAP_US)
    assert t_off < skip["args"][0]
    f_time = soccfg["tprocs"][0]["f_time"]
    assert prog.scheduled_event_offset_cycles() == t_on
    assert prog.scheduled_event_offset_us() == pytest.approx(t_on / f_time)
    assert prog.event_trigger_shots().tolist() == [7]


def test_every_advances_the_register_and_lists_the_shots(soccfg):
    prog = _prog(soccfg, _event_cfg(shot=100, every=300))
    block, _ = _block(prog)
    assert block[-1]["name"] == "mathi"
    assert tuple(block[-1]["args"]) == (0, 1, 1, "+", 300)
    assert prog.event_trigger_shots().tolist() == [100, 400, 700]


def test_pi_reference_fires_after_the_pi_read(soccfg):
    prog = _prog(soccfg, _event_cfg(pin=3), pi_reference=True)
    labels = [x.get("label") for x in prog.prog_list]
    assert labels.index("PI_READOUT") < labels.index("EVENT_TRIGGER")
    # no sync between the pi read and the trigger: offset = pi read's sync point + t
    t_on = prog.event_t_cycles
    assert prog.scheduled_event_offset_cycles() == prog.scheduled_pi_offset_cycles() + t_on


@pytest.mark.parametrize(
    ("overrides", "match"),
    [
        (dict(shot=1000), "is not a shot"),
        (dict(shot=-1), "is not a shot"),
        (dict(every=0), "every must be"),
        (dict(pin=8), "the board has pins"),
        (dict(width_us=0.0), "must be positive"),
        (dict(width_us=19.5), "must end inside relax_delay"),
    ],
)
def test_bad_settings_are_refused_at_compile(soccfg, overrides, match):
    with pytest.raises(ValueError, match=match):
        _prog(soccfg, _event_cfg(**overrides))


def test_pin_0_is_refused_with_pi_reference(soccfg):
    _prog(soccfg, _event_cfg(pin=0))  # free without the pi reference
    with pytest.raises(ValueError, match="pin 0"):
        _prog(soccfg, _event_cfg(pin=0), pi_reference=True)


def test_settings_fill_defaults_and_refuse_unknown_keys():
    assert us_mod.event_trigger_settings({"shot": 5}) == {
        "shot": 5,
        "every": None,
        "pin": 1,
        "width_us": 1.0,
    }
    assert us_mod.event_trigger_settings({"shot": 5, "pin": None, "every": 10})["pin"] == 1
    with pytest.raises(ValueError, match="needs 'shot'"):
        us_mod.event_trigger_settings({"every": 10})
    with pytest.raises(ValueError, match="unknown"):
        us_mod.event_trigger_settings({"shot": 1, "delay": 2})


# ------------------------------------------------------------------------------------------
# experiment and run, on FakeSoc
# ------------------------------------------------------------------------------------------


class _RecLink:
    def __init__(self):
        self.msgs = []

    def send(self, msg):
        self.msgs.append(msg)


def _experiment(tmp_path, event=None, live=None, shots=3000):
    return us_mod.UndrivenSingleShot(
        path="UndrivenSingleShot",
        outerFolder=str(tmp_path) + os.sep,
        cfg=_cfg(shots=shots, ts_bin_sizes=(1, 2), Read_Indeces=1),
        soc=FakeSoc(),
        soccfg=capture.FakeSocCfg("A"),
        **({"event_trigger": event} if event is not None else {}),
        **({"live": live} if live is not None else {}),
    )


def test_off_sets_and_saves_nothing(tmp_path):
    exp = _experiment(tmp_path)
    data = exp._acquire_at_bias()["data"]
    assert exp.event_trigger is None
    assert not any(k.startswith("event_trigger") for k in exp.cfg)
    assert not any(k.startswith("event_trigger") for k in data)


def test_experiment_saves_the_fired_shots_and_marks_them_live(tmp_path):
    link = _RecLink()
    exp = _experiment(tmp_path, event={"shot": 500, "every": 1000}, live=link)
    assert exp.cfg["event_trigger_shot"] == 500 and exp.cfg["event_trigger_pin"] == 1
    data = exp._acquire_at_bias()["data"]
    assert data["event_trigger_shots"].tolist() == [500, 1500, 2500]
    period = data["scheduled_rep_period_us"]
    np.testing.assert_allclose(
        data["event_trigger_time_us"],
        data["event_trigger_shots"] * period + data["event_trigger_offset_us"],
    )
    # the edge sits inside the shot, after the readout window
    assert 3.0 < data["event_trigger_offset_us"] < period
    with h5py.File(exp.fname, "r") as f:
        assert f["event_trigger_shots"][()].tolist() == [500, 1500, 2500]
    marks = [m for m in link.msgs if m["kind"] == "mark"]
    assert [m["rep"] for m in marks] == [500, 1500, 2500]
    # each mark arrives after the chunk that holds its rep
    for m in marks:
        i = link.msgs.index(m)
        received = sum(len(x["iu"]) for x in link.msgs[:i] if x["kind"] == "chunk")
        assert received > m["rep"]


def test_monitor_places_a_rep_marker_at_that_rep():
    core = MonitorCore({}, echo=False)
    core.snapshot_later = lambda reason: None
    core.handle(
        dict(
            kind="start",
            label="x",
            fname="",
            part="",
            rep_period_us=50.0,
            shots=10_000,
            wall=1000.0,
        )
    )
    core.acq.t0 = 1000.0
    core.handle(dict(kind="mark", label="trigger 400", rep=400, wall=2000.0))
    (marker,) = core.acq.markers
    assert marker["rep"] == 400 and marker["wall"] == pytest.approx(1000.0 + 400 * 50e-6)
    core.handle(dict(kind="mark", label="by hand", wall=1000.0 + 600 * 50e-6))
    assert core.acq.markers[-1]["rep"] == 600


def test_run_passes_the_trigger_to_the_main_acquisitions_only(monkeypatch):
    made = []

    class _Exp:
        def __init__(self, **kwargs):
            made.append(kwargs)

        @staticmethod
        def acquire(inst):
            return {"config": {}, "data": {}}

    monkeypatch.setattr(ss_mod, "UndrivenSingleShot", _Exp)
    monkeypatch.setattr(ss_mod, "finish", lambda *a, **k: None)
    ctx = types.SimpleNamespace(
        outerFolder="",
        soc=None,
        soccfg=None,
        yoko=None,
        working_config=lambda o=None: dict(o or {}),
    )
    ss_mod.run_undriven_single_shot(ctx, {"Repeat": 2})
    assert all("event_trigger" not in kw for kw in made)
    made.clear()
    ss_mod.run_undriven_single_shot(
        ctx, {"Repeat": 2, "event_trigger_shot": 10, "event_trigger_every": 5000}
    )
    assert [kw["event_trigger"] for kw in made] == [
        {"shot": 10, "every": 5000, "pin": None, "width_us": None}
    ] * 2
