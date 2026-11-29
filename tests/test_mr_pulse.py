"""Modified Ramsey's own pulse (mr_sigma / mr_gain / mr_pi2_gain) reaches only its cfg.

Without the keys MR plays the qubit's pulse, as before (the golden replays that path).
"""

from types import SimpleNamespace

import pytest

from qicklab.runs.modified_ramsey import build_modified_ramsey_cfg, modified_ramsey_pulse

CTX = SimpleNamespace(
    qubit_sigma=0.2,
    qubit_gain=5000,
    pi2_gain=2500,
    qubit_flattop=None,
    Qubit_Readout=1,
)


def _cfg(**params):
    params = {"mr_reps": 10, **params}
    return build_modified_ramsey_cfg(
        CTX,
        params,
        f_ge=4000.0,
        df=0.5,
        current_voltage=0.0,
        pulse=modified_ramsey_pulse(CTX, params),
    )


def test_builder_never_reads_the_pulse_from_params():
    # modified_ramsey_control without ramsey= hands its own dict: no MR pulse from it
    cfg = build_modified_ramsey_cfg(
        CTX,
        {"mr_reps": 10, "mr_sigma": 0.03, "mr_gain": 1},
        f_ge=4000.0,
        df=0.5,
        current_voltage=0.0,
    )
    assert (cfg["sigma"], cfg["pi_gain"]) == (0.2, 5000)


def test_without_mr_keys_mr_plays_the_qubit_pulse():
    cfg = _cfg()
    assert (cfg["sigma"], cfg["pi_gain"], cfg["pi2_gain"]) == (0.2, 5000, 2500)
    assert cfg["flattop_length"] is None
    flat = SimpleNamespace(**{**vars(CTX), "qubit_flattop": 1.0})
    assert modified_ramsey_pulse(flat, {})[3] == 1.0  # the program refuses it, as before


def test_mr_sigma_with_its_gains():
    cfg = _cfg(mr_sigma=0.03, mr_gain=14000, mr_pi2_gain=7100)
    assert (cfg["sigma"], cfg["pi_gain"], cfg["pi2_gain"]) == (0.03, 14000, 7100)
    cfg = _cfg(mr_sigma=0.03, mr_gain=14001)
    assert cfg["pi2_gain"] == 7000


def test_mr_sigma_replaces_a_flattop_qubit_pulse():
    flat = SimpleNamespace(**{**vars(CTX), "qubit_flattop": 1.0})
    assert modified_ramsey_pulse(flat, {"mr_sigma": 0.03, "mr_gain": 14000}) == (
        0.03,
        14000,
        7000,
        None,
    )


@pytest.mark.parametrize(
    "params, message",
    [
        ({"mr_sigma": 0.03}, "needs 'mr_gain'"),
        ({"mr_sigma": 0.0, "mr_gain": 1}, "must be positive"),
        ({"mr_gain": 9000}, "need mr_sigma"),
        ({"mr_pi2_gain": 9000}, "need mr_sigma"),
    ],
)
def test_refused(params, message):
    with pytest.raises(ValueError, match=message):
        modified_ramsey_pulse(CTX, params)
