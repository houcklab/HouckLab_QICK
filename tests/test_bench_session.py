"""A session without a charge source, and the bench runner built on it."""

import dataclasses

import pytest
import pyvisa

from qicklab.core import context as context_module
from qicklab.core import fakes
from qicklab.core.session import connect, run
from qicklab.hardware.yoko import ChargeLineError, NoYoko, ramp_to
from qicklab.runs import recipes as R
from runners import bench

pytestmark = pytest.mark.filterwarnings("ignore:bench")


def _refuse(*args, **kwargs):
    raise AssertionError("a bench session opened VISA")


def test_no_charge_source_is_opened_and_a_bias_move_raises(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(context_module, "makeProxy", fakes.fake_make_proxy)
    monkeypatch.setattr(pyvisa, "ResourceManager", _refuse)
    ctx = connect(bench.bench_session(tmp_path))
    assert isinstance(ctx.yoko, NoYoko) and "no charge source is opened" in capsys.readouterr().out
    with pytest.raises(ChargeLineError, match="no charge source"):
        ramp_to(ctx.yoko, 0.001)
    ctx.yoko.close()


def test_a_bias_without_a_source_is_refused_before_the_board(monkeypatch, tmp_path):
    monkeypatch.setattr(context_module, "makeProxy", _refuse)
    session = dataclasses.replace(bench.bench_session(tmp_path), bias_v=0.001)
    with pytest.raises(ValueError, match="without a charge source"):
        connect(session)


def test_yoko_fixed_without_a_source(monkeypatch, tmp_path):
    monkeypatch.setattr(context_module, "makeProxy", fakes.fake_make_proxy)
    ctx = connect(dataclasses.replace(bench.bench_session(tmp_path), yoko_fixed=True))
    assert isinstance(ctx.yoko, NoYoko)


def test_every_bench_step_dry_runs(tmp_path):
    session = bench.bench_session(tmp_path / "data")
    short = R.output_drift(out_ch=bench.OUT_CH, ref_chs=bench.REF_CHS, interval_s=1, duration_s=15)
    report = run(session, [bench.STEP["line"], bench.STEP["noise"], short], dry_run=True)
    assert [e["status"] for e in report] == ["ok"] * 3 and all(e["programs"] for e in report)
    assert not (tmp_path / "data").exists()


def test_the_command_line_needs_a_data_folder(capsys):
    with pytest.raises(SystemExit):
        bench.main(["--dry-run"])
    assert "--data" in capsys.readouterr().err


def test_the_reference_file_reaches_the_line_step_only(monkeypatch, capsys):
    monkeypatch.setattr(bench, "run", lambda session, plan, dry_run: plan)
    (step,) = bench.main(["--data", "D:/bench", "--step", "line", "--reference", "cable.h5"])
    assert (step.name, step.arguments({})[0]["reference"]) == ("line_response", "cable.h5")
    with pytest.raises(SystemExit):
        bench.main(["--data", "D:/bench", "--step", "noise", "--reference", "cable.h5"])
    assert "--step line" in capsys.readouterr().err
