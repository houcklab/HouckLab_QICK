"""output_drift: compiled program on the emulated tProc -> drifting outputs and ADC -> fitted drift."""

import h5py
import numpy as np
import pytest

from qicklab.analysis import drift
from qicklab.core import fakes
from qicklab.experiments import output_drift
from qicklab.experiments.output_drift import OutputDrift
from tests.sim.device import SimSoc
from tests.test_output_noise import FULL_SCALE

DAY = 86400.0


class Clock:
    """Stands in for the time module: sleeping only moves the hand."""

    def __init__(self, stop_after=None):
        self.now, self.sleeps, self.stop_after = 1.8e9, 0, stop_after

    def time(self):
        return self.now

    def sleep(self, seconds):
        self.now += seconds
        self.sleeps += 1
        if self.stop_after is not None and self.sleeps > self.stop_after:
            raise KeyboardInterrupt


class DriftingOutputs:
    """Outputs with a relative slope (1/s) and random walk (1/sqrt s) each, ADCs with a common one.

    swing: amplitude of a daily oscillation; jumps: rms of a new value at every point; both by
    generator. The readout adds its frequency (tProc v1) and shows the complex conjugate.
    """

    def __init__(self, clock, slope=None, walk=None, swing=None, jumps=None, loss=0.5,
                 adc_noise=10**-14.9, seed=0):  # fmt: skip
        self.clock, self.slope, self.walk = clock, slope or {}, walk or {}
        self.swing, self.jumps, self.loss = swing or {}, jumps or {}, loss
        self.adc_noise, self.rng = adc_noise, np.random.default_rng(seed)
        self.t0, self.last, self.walked, self.adc_gain = clock.now, clock.now, {}, 0.0
        self.jumped = {}

    def _advance(self):
        dt = self.clock.now - self.last
        if dt > 0:
            self.last = self.clock.now
            for g, w in self.walk.items():
                self.walked[g] = self.walked.get(g, 0.0) + w * np.sqrt(dt) * self.rng.normal()
            self.jumped = {g: j * self.rng.normal() for g, j in self.jumps.items()}
            self.adc_gain += 1e-4 * np.sqrt(dt / 60) * self.rng.normal()

    def shots(self, block, rng):
        self._advance()
        t = self.clock.now - self.t0
        slow = 3e-3 * np.sin(2 * np.pi * t / DAY) + self.adc_gain  # 0.3 % over the day
        z = np.empty((block.n, len(block.readouts)), dtype=complex)
        for i, r in enumerate(block.readouts):
            on = [p for p in block.pulses if p.t_us <= r.t_us and p.end_us >= r.t_us + r.length_us]
            assert len(on) == 1, "one tone has to cover the window and no other one"
            assert not [p for p in block.pulses if p is not on[0] and _overlap(p, r)]
            g = on[0].gen
            amp = 1 + self.slope.get(g, 0.0) * t + self.walked.get(g, 0.0) + self.jumped.get(g, 0.0)
            amp += self.swing.get(g, 0.0) * np.sin(2 * np.pi * t / DAY + 0.7)
            noise = np.sqrt(self.adc_noise * FULL_SCALE**2 / (r.length_us * 1e-6) / 2)
            size = self.loss * on[0].gain / 32767 * FULL_SCALE * amp * (1 + slow)
            z[:, i] = size * np.exp(1j * (0.3 * g + 0.1 * r.ro))
            z[:, i] += noise * (rng.normal(size=block.n) + 1j * rng.normal(size=block.n))
        return z.conj()


def _overlap(p, r):
    return p.t_us < r.t_us + r.length_us and p.end_us > r.t_us


CFG = {
    "out_ch": 2,
    "ref_chs": [5],
    "out_nqz": 1,
    "ro_chs": [0, 1],
    "out_freqs": [2000.0],
    "out_gain": 30000,
    "window_us": 10.0,
    "reps": 20,
    "interval_s": 300.0,
    "duration_s": DAY,
}


def run(tmp_path, monkeypatch, device_args=None, seed=0, stop_after=None, **changes):
    clock = Clock(stop_after)
    monkeypatch.setattr(output_drift, "time", clock)
    device = DriftingOutputs(clock, seed=1000 + seed, **(device_args or {}))
    soccfg = fakes.FakeSocCfg()
    soc = SimSoc(device, soccfg=soccfg, seed=seed)
    exp = OutputDrift(
        path="OutputDrift",
        outerFolder=str(tmp_path) + "/",
        cfg=CFG | changes,
        soc=soc,
        soccfg=soccfg,
    )
    exp.acquire()
    return exp, soc


def amplitude(exp):
    return drift.analyze(exp.data["data"])[0]


# statistics ----------------------------------------------------------------------------------------


@pytest.mark.parametrize("walk", [0.0, 2e-6, 2e-5])
def test_fit_pulls_and_limits(walk):
    """300 synthetic series: slope unbiased, its error right, walk found or bounded."""
    rng = np.random.default_rng(5)
    t = np.arange(289) * 300.0
    slope, white = 2e-4 / DAY, 3e-5
    pulls, covered, found, sigma = [], 0, 0, []
    for _ in range(300):
        y = slope * t + white * rng.normal(size=len(t))
        y += np.cumsum(walk * np.sqrt(300.0) * rng.normal(size=len(t)))
        fit = drift.fit_drift(t, y)
        pulls.append((fit["slope"] - slope) / fit["slope_err"])
        covered += fit["walk_upper"] >= walk
        found += fit["walk_seen"]
        sigma.append(fit["white"])
    print(
        f"walk {walk:g}: slope pull mean {np.mean(pulls):.2f} std {np.std(pulls):.2f}, "
        f"walk seen {found / 3:.0f} %, limit above truth {covered / 3:.0f} %"
    )
    assert abs(np.mean(pulls)) < 0.2 and 0.75 < np.std(pulls) < 1.25
    assert covered >= 0.9 * 300
    assert np.median(sigma) == pytest.approx(white, rel=0.1) or walk > 1e-5
    if walk == 0:
        assert found <= 0.1 * 300
    if walk == 2e-5:
        assert found == 300


def test_temperature_coefficient():
    rng = np.random.default_rng(2)
    t = np.arange(289) * 300.0
    temp = 23 + 0.8 * np.sin(2 * np.pi * t / DAY + 1)
    pulls = []
    for _ in range(100):
        y = 1.5e-4 * temp + 2e-5 * rng.normal(size=len(t))
        fit = drift.fit_drift(t, y, temp)
        pulls.append((fit["temp_coef"] - 1.5e-4) / fit["temp_coef_err"])
    assert abs(np.mean(pulls)) < 0.4 and 0.75 < np.std(pulls) < 1.3
    assert not drift.fit_drift(t, y, np.full(len(t), 23.0))["ok"]


def test_allan_deviation_of_known_noise():
    rng = np.random.default_rng(3)
    inside, ratio = [], []
    for _ in range(40):
        tau, dev, low, high = drift.allan(1e-4 * rng.normal(size=2000), 10.0)
        truth = 1e-4 * np.sqrt(10.0 / tau)
        inside.append((low < truth) & (truth < high))
        ratio.append((dev / truth) ** 2)
    assert np.allclose(np.mean(ratio, 0)[:6], 1, atol=0.08)
    print(f"68 % interval holds the truth in {100 * np.mean(inside):.0f} %")
    assert 0.6 < np.mean(inside) < 0.9
    steps = np.cumsum(rng.normal(size=20000)) * 1e-5
    tau, dev, _, _ = drift.allan(steps, 1.0)
    assert dev[6] / dev[4] == pytest.approx(2.0, rel=0.15)  # random walk: grows as sqrt(tau)


def test_change_rms_of_known_shapes():
    """Rms since a calibration at any time: T/sqrt(3) for a slope, sqrt(T/2) for a walk, sqrt(2)
    times the rms for new values at every point and for a full swing."""
    rng = np.random.default_rng(4)
    t, shot = np.arange(5001) * 10.0, 1e-4
    noise = shot * rng.normal(size=len(t))
    hour = 3600.0
    assert drift.change_rms(t, 1e-7 * t + noise, hour, shot) == pytest.approx(
        3.6e-4 / np.sqrt(3), rel=0.05
    )
    swing = 2e-4 * np.sin(2 * np.pi * t / 1000.0)  # rms 1.41e-4
    assert drift.change_rms(t, swing + noise, hour, shot) == pytest.approx(2e-4, rel=0.05)
    jumps = 3e-4 * rng.normal(size=len(t))
    assert drift.change_rms(t, jumps + noise, hour, shot) == pytest.approx(4.24e-4, rel=0.05)
    walks = [
        drift.change_rms(t, np.cumsum(1e-5 * np.sqrt(10) * rng.normal(size=len(t))), hour) ** 2
        for _ in range(40)
    ]
    assert np.sqrt(np.mean(walks)) == pytest.approx(1e-5 * np.sqrt(hour / 2), rel=0.1)
    assert drift.change_rms(t, noise, hour, shot) < 0.4 * shot
    fit = {"slope_upper": 1e-7, "walk_upper": 1e-5, "flicker_upper": 0.0, "step_s": 10.0}
    both = np.hypot(3.6e-4 / np.sqrt(3), 1e-5 * np.sqrt(hour / 2))
    assert drift.largest_rms(fit, hour) == pytest.approx(both, rel=0.01)


def flicker_noise(n, size, rng):
    """1/f noise with the spectrum size^2 / (2 sin(pi f)) per sample, from a sequence four times longer."""
    f = np.fft.rfftfreq(4 * n)
    amp = np.sqrt(4 * n / 2) * np.append(0.0, (2 * np.sin(np.pi * f[1:])) ** -0.5)
    return size * np.fft.irfft(amp * (rng.normal(size=f.size) + 1j * rng.normal(size=f.size)))[:n]


def test_flicker_noise_is_not_taken_for_a_walk():
    """A day with a point every minute: 1/f noise of size 1e-5 changes by 0.0011 % rms in a minute and by
    0.0023 % within 24 h. A random walk with the same change in a minute reaches 0.03 %."""
    rng, t, size = np.random.default_rng(8), np.arange(1500) * 60.0, 1e-5
    truth = np.sqrt(drift._flicker_square(size, 60.0, DAY, average=True))
    assert truth == pytest.approx(2.29e-5, rel=0.01)
    limit, seen, square = [], [], []
    for _ in range(60):
        y = flicker_noise(len(t), size, rng)
        square.append(np.mean((y[60:] - y[:-60]) ** 2))
        fit = drift.fit_drift(t, y + 3e-6 * rng.normal(size=len(t)))
        seen.append(fit["flicker_seen"])
        limit.append(drift.largest_rms(fit, DAY) / truth)
        assert fit["flicker"] == pytest.approx(size, rel=0.2)
    assert np.mean(square) == pytest.approx(drift._flicker_square(size, 60.0, 3600.0), rel=0.05)
    print(f"limit over truth: {np.min(limit):.2f} to {np.max(limit):.2f}")
    assert all(seen) and np.mean(np.array(limit) > 1) >= 0.9 and np.max(limit) < 3


def test_seen_change_needs_no_model():
    rng = np.random.default_rng(6)
    t, shot = np.arange(1441) * 60.0, 1e-5
    noise = shot * rng.normal(size=len(t))
    shapes = {
        "swing": (3e-4 * np.sin(2 * np.pi * t / DAY + 1), 6e-4),
        "step": (np.where(t > 0.97 * DAY, 4e-4, 0.0), 4e-4),
        "nothing": (0 * t, 0.0),
    }
    for y, truth in shapes.values():
        seen = drift.seen_change(t, y + noise, DAY, shot)
        assert truth - shot < seen < truth + 7 * shot  # errs to the high side
    swing = shapes["swing"][0] + noise  # within an hour only the steepest part of it
    assert drift.seen_change(t, swing, 3600.0, shot) == pytest.approx(1.2e-4, abs=4 * shot)
    jumps = 3e-4 * rng.normal(size=len(t))  # scatter that the shot noise does not explain
    assert drift.seen_change(t, jumps + noise, DAY, shot) > 5 * 3e-4


# compiled program --------------------------------------------------------------------------------------


def test_known_slope_and_walk_come_back(tmp_path, monkeypatch):
    """0.05 % per day plus a walk on the output, a common ADC drift ten times larger: 20 runs."""
    slope, walk = 5e-4 / DAY, 3e-4 / np.sqrt(DAY)
    pulls, walks = [], []
    for seed in range(20):
        args = {"slope": {2: slope}, "walk": {2: walk}}
        exp, soc = run(tmp_path, monkeypatch, args, seed, interval_s=900.0)
        r = amplitude(exp)
        pulls.append((r["fit"]["slope"] - slope) / r["fit"]["slope_err"])
        walks.append(r["fit"]["walk"])
        size = np.abs(exp.data["data"]["z"][:, 0, 1, 0])
        assert np.ptp(size) > 0.004 * np.mean(size)
    print(
        f"slope pull mean {np.mean(pulls):.2f} std {np.std(pulls):.2f}; walk {np.mean(walks):.2e}"
    )
    assert abs(np.mean(pulls)) < 0.7 and 0.6 < np.std(pulls) < 1.5
    assert np.mean(walks) == pytest.approx(walk, rel=0.15)
    assert soc.timelines[-1].max_late_cycles == 0
    block = soc.timelines[-1].blocks[-1]
    assert [p.gen for p in block.pulses] == [2, 5] and block.period_us < 1000


def test_no_drift_gives_a_limit(tmp_path, monkeypatch, capsys):
    exp, _ = run(tmp_path, monkeypatch)
    exp.display(exp.data)
    fit = exp.results[0]["fit"]
    assert fit["ok"] and not fit["walk_seen"]
    assert drift.largest_change(fit, DAY) < 1e-4  # 0.01 % over the day is excluded
    out = capsys.readouterr().out
    text = "stays below: 0.005 %, 0.01 %, 0.018 %, 0.028 %, 0.1 %"
    assert out.count(text) == 2  # 1 h and 24 h
    assert "one-qubit pulse" in out and "WARNING" not in out
    r = exp.results[0]
    assert r["fit"]["white"] == pytest.approx(r["shot"], rel=0.25)  # ADC drift does not leak in
    assert exp.data["data"]["change_rms_most"][0, 1] < 1e-5


def test_a_drift_common_to_all_outputs_is_said_to_be_hidden(tmp_path, monkeypatch, capsys):
    """Supply, reference current: +-0.15 % on every output. The ratio is flat, the output is not."""
    swing = {"swing": {2: 1.5e-3, 5: 1.5e-3}}
    exp, _ = run(tmp_path, monkeypatch, swing)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert out.count("rms RELATIVE TO THE REFERENCE stays below: 0.005 %") == 2
    alone = exp.results[-1]
    assert (alone["quantity"], alone["ref"]) == ("amplitude alone", None)
    assert alone["changes"][1]["seen"] > 2.5e-3
    by_itself = out.split("amplitude of output 2 by itself")[1]
    assert "NOT in the ratios above" in by_itself and "stays below" not in by_itself
    assert exp.data["data"]["fit_pair"][-1].startswith("amplitude alone 2 at")


@pytest.mark.parametrize("change", [{"swing": {2: 5e-4}}, {"jumps": {2: 3.2e-4}}])
def test_a_change_the_model_does_not_know_fails(tmp_path, monkeypatch, capsys, change):
    """A daily swing of +-0.05 % and new values of 0.032 % rms: both beyond 0.028 % rms."""
    exp, _ = run(tmp_path, monkeypatch, change, interval_s=60.0, out_freqs=[50.0])
    exp.display(exp.data)
    out = capsys.readouterr().out
    r = exp.results[0]
    day = r["changes"][1]
    model = drift.largest_rms(r["fit"], DAY)
    assert model < 3e-4 < 4.2e-4 < day["rms"] == day["rms_most"]  # slope and walk alone pass it
    assert day["seen"] == day["most"] > 9e-4
    verdict = out.split("within 24 h")[1].split("stays below: ")[1].split("\n")[0]
    assert "0.028 %" not in verdict.replace("none of 0.005, 0.01, 0.018, 0.028, 0.1 %", "none")
    assert "symmetric coupler" in out and "50.000 MHz" in out


def test_levels_use_the_adc_scale(tmp_path, monkeypatch, capsys):
    """A tone near full scale is not judged: a compressing ADC hides drift."""
    exp, _ = run(tmp_path, monkeypatch, {"loss": 0.8}, duration_s=3600.0, interval_s=60.0)
    exp.display(exp.data)
    out = capsys.readouterr().out
    assert "output 2: ADC level -2.7, -2.7 dBFS" in out and "above -3 dBFS" in out
    assert "not judged: at -2.7 dBFS" in out and "stays below" not in out
    assert "noise of a read -149" in out


def test_a_reference_that_drifts_shows_in_the_control(tmp_path, monkeypatch):
    args = {"slope": {5: 1e-3 / DAY}}
    exp, _ = run(tmp_path, monkeypatch, args, ref_chs=[5, 6])
    rows = [r for r in drift.analyze(exp.data["data"]) if r["quantity"] == "amplitude"]
    seen = {(r["gen"], r["ref"]): r["fit"]["slope_seen"] for r in rows}
    assert seen == {(2, 5): True, (2, 6): False, (6, 5): True}
    assert [r["control"] for r in rows] == [False, False, True]


def test_stopped_run_keeps_every_point(tmp_path, monkeypatch):
    exp, _ = run(tmp_path, monkeypatch, stop_after=25)
    with h5py.File(exp.fname) as f:  # before display or save_data
        assert f["z"].shape == (25, 1, 2, 2) and f["t_s"].shape == (25, 1)
        assert "config" in f.attrs and list(f["gens"]) == [2, 5]
        np.testing.assert_allclose(f["z"][()], exp.data["data"]["z"])
    exp.display(exp.data)
    exp.save_data(exp.data)
    exp.save_config()
    with h5py.File(exp.fname) as f:
        assert f["z"].shape == (25, 1, 2, 2) and "fit_slope" in f
        again = drift.analyze({k: f[k][()] for k in f})
    assert again[0]["fit"]["slope"] == pytest.approx(exp.results[0]["fit"]["slope"])


def test_lost_points_do_not_end_the_run(tmp_path, monkeypatch):
    real, calls = OutputDrift._point, []

    def flaky(self, progs):
        calls.append(1)
        if len(calls) in (4, 5):
            raise ConnectionError("board away")
        return real(self, progs)

    monkeypatch.setattr(OutputDrift, "_point", flaky)
    exp, _ = run(tmp_path, monkeypatch, duration_s=6000.0)
    assert len(exp.data["data"]["t_s"]) == 19 and amplitude(exp)["fit"]["ok"]


def test_open_loop_gives_no_result(tmp_path, monkeypatch, capsys):
    exp, _ = run(tmp_path, monkeypatch, {"adc_noise": 1.0}, duration_s=6000.0)
    exp.display(exp.data)
    assert "no usable signal" in capsys.readouterr().out
    assert not np.any(exp.data["data"]["fit_ok"])


def test_bad_requests_are_refused(tmp_path, monkeypatch):
    for change, text in (
        ({"ref_chs": []}, "ref_chs"),
        ({"ref_chs": [2]}, "ref_chs"),
        ({"out_gain": 40000}, "out_gain"),
        ({"duration_s": 600.0}, "at least 10"),
        ({"window_us": 200.0}, "65535"),
    ):
        with pytest.raises(ValueError, match=text):
            run(tmp_path, monkeypatch, **change)


# log of a meter ------------------------------------------------------------------------------------------


def meter_log(path, rng, slope=0.0, swing=0.0, noise=2e-5, temp_coef=0.0, hours=26):
    """A voltmeter on a held level: a reading every 10 s, `noise` relative, its own time stamps."""
    t = 1.8e9 + np.arange(0, 3600 * hours, 10.0) + rng.uniform(0, 0.3, 360 * hours)
    s = t - t[0]
    room = 23 + 0.5 * np.sin(2 * np.pi * s / 5400.0)
    y = slope * s + swing * np.sin(2 * np.pi * s / DAY + 0.4) + temp_coef * (room - 23)
    volts = 0.35 * (1 + y + noise * rng.normal(size=len(t)))
    lines = [f"{a:.1f},{v:.9f},{c:.3f}" for a, v, c in zip(t, volts, room, strict=True)]
    path.write_text("Time,Voltage (V),Temp (C)\n" + "\n".join(lines))
    return path


def test_meter_log_gives_the_drift_back(tmp_path):
    """0.04 % per day and 2e-5 per degree, 12 logs: both within the quoted errors."""
    slope, coef, pulls = 4e-4 / DAY, 2e-5, []
    for seed in range(12):
        path = meter_log(tmp_path / "meter.csv", np.random.default_rng(seed), slope, temp_coef=coef)
        r = drift.analyze_log(path, unit="V", meter_noise=2e-5)
        fit = r["fit"]
        pulls.append(
            [
                (fit["slope"] - slope) / fit["slope_err"],
                (fit["temp_coef"] - coef) / fit["temp_coef_err"],
            ]
        )
        assert len(r["t_s"]) == 26 * 60 and r["shot"] == pytest.approx(2e-5 / np.sqrt(6), rel=0.1)
        hour, day = r["changes"]
        assert (hour["after_s"], day["after_s"]) == drift.WINDOWS_S
        # the largest change is between two single readings, so it counts their scatter
        assert 4e-4 < day["most"] < 4e-4 + 7 * 2e-5 and hour["most"] < 1.7e-5 + 7 * 2e-5
        assert day["rms_most"] == pytest.approx(4e-4 / np.sqrt(3), rel=0.12)
    print("pulls of slope and temperature: ", np.mean(pulls, 0), np.std(pulls, 0))
    assert np.all(np.abs(np.mean(pulls, 0)) < 0.9) and np.all(np.std(pulls, 0) < 1.6)
    assert np.all(np.abs(pulls) < 4)


def test_meter_log_without_drift_and_with_a_daily_swing(tmp_path):
    rng = np.random.default_rng(3)
    flat = drift.analyze_log(meter_log(tmp_path / "flat.csv", rng), meter_noise=2e-5)
    assert not flat["fit"]["slope_seen"] and max(c["most"] for c in flat["changes"]) < 1e-4
    swing = drift.analyze_log(meter_log(tmp_path / "swing.csv", rng, swing=3e-4))
    assert swing["changes"][1]["most"] > 5.8e-4  # 0.06 % from end to end
    short = drift.analyze_log(meter_log(tmp_path / "short.csv", rng, hours=2))
    assert [c["after_s"] for c in short["changes"]] == [3600.0]
    assert drift.analyze_log(tmp_path / "short.csv", bin_s=1.0)["shot"] == 0  # one reading per bin


def test_an_output_that_jitters_between_readings_does_not_pass(tmp_path):
    """0.05 % of jitter per reading averages out within a minute, but a pulse sees it: 0.071 % rms between
    two readings. The log cannot tell it from the meter, so it counts unless the meter's noise is given."""
    rng = np.random.default_rng(7)
    log = meter_log(tmp_path / "jitter.csv", rng, noise=5e-4)
    r = drift.analyze_log(log)
    assert r["scatter"] == pytest.approx(5e-4, rel=0.05)
    for c in r["changes"]:
        assert c["rms"] == pytest.approx(5e-4 * np.sqrt(2), rel=0.03) and c["rms_most"] >= c["rms"]
    assert drift.analyze_log(log, meter_noise=5e-4)["changes"][1]["rms"] < 1.5e-4


def test_a_level_on_a_pedestal_needs_its_zero(tmp_path):
    """One leg of a differential output: 0.35 V on 0.9 V. A drift of 0.1 % of the level reads 3.6 times
    too small, until the reading at gain 0 is taken off."""
    path = meter_log(tmp_path / "leg.csv", np.random.default_rng(9), slope=1e-3 / DAY, noise=3e-6)
    rows = [x.split(",") for x in path.read_text().split("\n")]
    rows[1:] = [[a, f"{float(v) + 0.9:.9f}", c] for a, v, c in rows[1:]]
    path.write_text("\n".join(",".join(x) for x in rows))
    truth = 1e-3 / np.sqrt(3)
    assert drift.analyze_log(path)["changes"][1]["rms"] < 0.35 * truth
    assert drift.analyze_log(path, zero=0.9)["changes"][1]["rms"] == pytest.approx(truth, rel=0.1)


def test_a_gap_and_an_overload_in_the_log(tmp_path):
    path = meter_log(tmp_path / "gap.csv", np.random.default_rng(10))
    lines = path.read_text().split("\n")
    path.write_text("\n".join(lines[:721] + lines[8281:]))  # 21 of 26 h are missing
    assert [c["after_s"] for c in drift.analyze_log(path)["changes"]] == [3600.0]
    path.write_text("\n".join([*lines, "1.9e9,9.9E37,23"]))
    with pytest.raises(ValueError, match="overload"):
        drift.analyze_log(path)


def test_log_formats(tmp_path):
    path = tmp_path / "power.csv"
    path.write_text("date;dBm\n2026-12-24T10:00:00;-10.00\n2026-12-24T10:01:00;-10.10\n")
    t, y, temp = drift.read_log(path, unit="dBm")
    assert t[1] - t[0] == 60 and temp is None
    assert y[1] - y[0] == pytest.approx(np.log(10 ** (-0.1 / 20)))
    with pytest.raises(ValueError, match="cannot be a V"):
        drift.read_log(path, unit="V")
