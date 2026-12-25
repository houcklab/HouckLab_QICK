"""hidden_share: undriven reads of a simulated detector through the compiled program, and the fit.

The device is a chain in continuous time, sampled dwell by dwell, with the I/Q integrated exactly
over the ADC windows that are played: it shares nothing with the likelihood under test. Published
or made-up numbers only.
"""

import copy
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.signal import lfilter

from qicklab.analysis import hidden_parity as hp
from qicklab.experiments.hidden_share import HiddenShare
from qicklab.hardware.board import BaseConfig
from qicklab.runs.parity_studies import run_hidden_share
from tests.sim.device import SimSoc

# fH, exchange rate and read of the published 15 us record; the other numbers are made up
CHAIN = dict(g_ab=230.0, fh=0.757, g_ba=230.0, k_bh=345.0, k_hb=400.0)


def generator(g_ab, fh, g_ba, k_bh, k_hb, g_ha=None):
    q = np.array([[0, g_ab * (1 - fh), g_ab * fh], [g_ba, 0, k_bh], [g_ha or g_ba, k_hb, 0]], float)
    return q - np.diag(q.sum(1))


class Chain:
    """States with their own I/Q position; the noise falls as 1 / sqrt(read length). `spoil`
    changes the reads: (z, state at the start of each read, rng) -> z."""

    def __init__(self, q, blobs, noise_1us, spoil=None):
        self.q, self.blobs, self.noise_1us, self.spoil = q, np.asarray(blobs), noise_1us, spoil
        self.state = 0

    def _path(self, t_end, rng):
        """(jump times, states) from 0 to t_end seconds, dwell by dwell."""
        out = -np.diag(self.q)
        cum = (np.where(np.eye(len(out), dtype=bool), 0, self.q) / out[:, None]).cumsum(1)
        times, states, t, s = [0.0], [self.state], 0.0, self.state
        while (t := t + rng.exponential() / out[s]) < t_end:
            s = int(np.searchsorted(cum[s], rng.random()).clip(max=len(out) - 1))
            times.append(t)
            states.append(s)
        self.state = s
        return np.array(times), np.array(states)

    def shots(self, block, rng):
        (read,), (tone,) = block.readouts, block.pulses
        assert tone.t_us <= read.t_us and read.t_us + read.length_us <= tone.end_us + 1e-9
        times, states = self._path(block.n * block.period_us * 1e-6, rng)
        times = np.append(times * 1e6, block.n * block.period_us + 1)
        position = self.blobs[states] * tone.gain / 1500
        area = np.append(0, np.cumsum(position * np.diff(times)))
        begin = np.arange(block.n) * block.period_us + read.t_us

        def integral(t):
            k = np.searchsorted(times, t, side="right") - 1
            return area[k] + position[k] * (t - times[k])

        z = (integral(begin + read.length_us) - integral(begin)) / read.length_us
        sigma = self.noise_1us / np.sqrt(read.length_us)
        z = z + sigma * (rng.normal(size=block.n) + 1j * rng.normal(size=block.n))
        if self.spoil:
            z = self.spoil(z, states[np.searchsorted(times, begin, side="right") - 1], rng)
        return z[:, None]


def measure(tmp_path, device, seed=1, **params):
    soc = SimSoc(device, seed=seed)

    def working_config(overrides):
        cfg = copy.deepcopy(BaseConfig)
        cfg.update(length=5.3, readout_length=5.0, adc_trig_offset=0.3, pulse_freq=7095.4)
        return cfg | {"pulse_gain": 1500, "res_phase": 0} | overrides

    ctx = SimpleNamespace(
        soc=soc, soccfg=soc.soccfg, outerFolder=f"{tmp_path}/", working_config=working_config
    )
    plan = dict(read_lengths=[15.0], gains=[1500], rounds=4, shots=30_000, relax_delay=55.0)
    data = run_hidden_share(ctx, plan | dict(plot_disp=False) | params)["data"]
    return data, soc


# blob A at 0, B at 4.5 sigma, H at 0.6 sigma from A (15 us read), all turned in the I/Q plane
TURN = 0.02 * np.exp(0.6j) / np.sqrt(15.0)
BLOBS = np.array([0, 4.5, 0.4 + 0.45j]) * TURN + 0.01


def reads(q, blobs=BLOBS, spoil=None, seed=1, blocks=8, n=15_000):
    """(I, Q) of `blocks` blocks of the chain, read for 15 us every 71 us."""
    chain, rng = Chain(q, blobs, 0.02, spoil), np.random.default_rng(seed)
    read = SimpleNamespace(t_us=0.3, length_us=15.0)
    tone = SimpleNamespace(t_us=0.0, end_us=15.3, gain=1500)
    block = SimpleNamespace(n=n, period_us=71.0, readouts=[read], pulses=[tone])
    z = np.array([chain.shots(block, rng)[:, 0] for _ in range(blocks)])
    return z.real, z.imag


def fitted(*args, **kwargs):
    return hp.analyze_hidden_share(*reads(*args, **kwargs), 15.0, 71.0)


NO_HIDDEN = generator(**CHAIN | dict(fh=1e-9, k_bh=1e-6))


@pytest.fixture(scope="module")
def hidden(tmp_path_factory):
    folder = tmp_path_factory.mktemp("h")
    return measure(folder, Chain(generator(**CHAIN), BLOBS, 0.02), seed=3)


def test_the_hidden_state_comes_back(hidden):
    d, _ = hidden
    r = {key: value[0, 0] for key, value in d.items() if np.ndim(value) >= 2}
    assert r["verdict"] == "hidden" and r["lr"] > 10 * hp.LR_HIDDEN and r["reason"] == ""
    assert abs(r["rate_ab_hz"] - 230) < 3.5 * r["rate_ab_err_hz"]
    assert abs(r["rate_ba_hz"] - 230) < 3.5 * r["rate_ba_err_hz"]
    half = 0.5 * (r["fh_hi"] - r["fh_lo"]) / 1.96
    assert abs(r["fh"] - 0.757) < 3.5 * half and half < 0.05
    assert abs(r["exchange_hz"] - 345) < 3.5 * r["exchange_err_hz"]
    assert abs(r["dwell_us"] - 1e6 / 630) < 3.5 * r["dwell_err_us"]
    assert r["separation_sigma"] == pytest.approx(4.5, rel=0.03)
    assert r["hidden_shift_sigma"] == pytest.approx(0.6, abs=0.1)
    assert np.allclose(r["blobs_i"] + 1j * r["blobs_q"], BLOBS, atol=0.15 * abs(TURN))
    assert r["burst_cost"][0] > r["burst_cost"][-1] > 1


def test_the_reads_and_the_axes_are_the_played_ones(hidden):
    d, soc = hidden
    block = soc.timelines[-1].blocks[-1]
    assert d["period_us"][0, 0] == pytest.approx(block.period_us, abs=1e-9)
    assert d["window_us"][0, 0] == pytest.approx(block.readouts[0].length_us, abs=1e-9)
    assert d["shots_i"].shape == (1, 1, 4, 30_000) and d["shots_i"].dtype == np.float32


def test_settings_are_interleaved(tmp_path, monkeypatch):
    fake = {"verdict": "failed", "reason": "not fitted here"}
    fake |= {k: np.nan for k in ("fh", "fh_lo", "fh_hi", "exchange_hz", "exchange_err_hz")}
    fake |= {"separation_sigma": 1.0, "fh_limit": np.ones(3), "burst_cost": np.ones(4)}
    monkeypatch.setattr(
        "qicklab.experiments.hidden_share.analyze_hidden_share", lambda *args: dict(fake)
    )
    d, soc = measure(tmp_path, Chain(generator(**CHAIN), BLOBS, 0.02), shots=2000, rounds=5,
                     read_lengths=[5.0, 15.0], gains=[1000, 1500])  # fmt: skip
    assert d["shots_i"].shape == (2, 2, 5, 2000) and np.isfinite(d["shots_i"]).all()
    order = np.argsort(d["t_s"].ravel()).reshape(-1) % 5  # rounds in the order they were taken
    assert np.array_equal(order, np.repeat(np.arange(5), 4))
    played = [(b.readouts[0].length_us, b.pulses[0].gain) for t in soc.timelines for b in t.blocks]
    assert len({(round(a), g) for a, g in played}) == 4


def test_no_hidden_state_gives_a_limit(tmp_path):
    d, _ = measure(tmp_path, Chain(NO_HIDDEN, BLOBS, 0.02), seed=5, shots=20_000)
    assert d["verdict"][0, 0] == "none" and d["lr"][0, 0] < hp.LR_HIDDEN
    assert np.isnan(d["fh"][0, 0]) and d["reason"][0, 0] == ""
    limits = d["fh_limit"][0, 0]
    assert limits[0] > limits[1] > limits[2] > 0 and limits[2] < 0.1


def test_an_excited_level_is_not_a_hidden_parity(tmp_path):
    """A thermal level next to blob A that decays back to A in 150 us."""
    q = np.array([[0, 230.0, 300.0], [230.0, 0, 0], [1 / 150e-6, 0, 0]])
    device = Chain(q - np.diag(q.sum(1)), [BLOBS[0], BLOBS[1], (1.0 + 1.5j) * TURN + 0.01], 0.02)
    d, _ = measure(tmp_path, device, seed=6, shots=20_000)
    assert d["verdict"][0, 0] == "level" and np.isnan(d["fh"][0, 0])
    assert d["dwell_us"][0, 0] == pytest.approx(150, rel=0.25)


def test_a_level_near_the_parity_rate_is_not_a_hidden_parity():
    """T1 150 us next to 3000 parity switches per second: H would leave only 2.2 times faster."""
    q = np.array([[0, 3000.0, 700.0], [3000.0, 0, 0], [1 / 150e-6, 3000.0, 0]])
    r = fitted(q - np.diag(q.sum(1)), [BLOBS[0], BLOBS[1], (1.0 + 1.0j) * TURN + 0.01])
    assert r["verdict"] == "level" and 1.5 < r["exit_ratio"] < 3.0 and np.isnan(r["fh"])
    assert abs(r["rate_ab_hz"] - 3000) < 3.5 * r["rate_ab_err_hz"]


def test_blobs_of_unequal_width_are_no_hidden_state():
    def wider(z, state, rng):
        extra = np.sqrt(1.35**2 - 1) * abs(TURN) * (state == 1)
        return z + extra * (rng.normal(size=z.size) + 1j * rng.normal(size=z.size))

    r = fitted(NO_HIDDEN, spoil=wider)
    assert r["verdict"] == "none" and r["reason"] == ""
    ratio = r["width_ratio"]
    assert max(ratio, 1 / ratio) == pytest.approx(1.35, rel=0.03)


def slow_noise(z, state, rng):
    """0.2 sigma that lasts for 20 reads."""
    a = np.exp(-1 / 20)
    slow = lfilter([1], [1, -a], rng.normal(size=(2, z.size)) * np.sqrt(1 - a * a))
    return z + 0.2 * abs(TURN) * (slow[0] + 1j * slow[1])


def moving_apart(z, state, rng):
    """The distance changes by up to 10 % from block to block."""
    return z + 0.225 * TURN * rng.uniform(-1, 1) * np.where(state == 1, 1, -1)


@pytest.mark.parametrize("spoil, why", [(slow_noise, "remember"), (moving_apart, "move")])
def test_a_failed_check_leaves_no_share(spoil, why, capsys):
    """Neither record has a hidden state; both passed for one before the checks had a say."""
    r = fitted(NO_HIDDEN, spoil=spoil)
    assert r["verdict"] == "unclear" and why in r["reason"] and np.isfinite(r["lr"])
    assert np.isnan([r["fh"], r["fh_lo"], *r["fh_limit"], *r["burst_cost"]]).all()
    assert abs(r["rate_ab_hz"] - 230) < 4 * r["rate_ab_err_hz"]
    HiddenShare._report(15.0, 1500, r)
    text = capsys.readouterr().out
    assert "UNCLEAR" in text and why in text and "/s out of A" in text and "/s out of B" in text


def test_the_size_of_a_drift():
    def jump(z, state, rng):
        return z + 0.14 * abs(TURN) * rng.choice([-1, 1])

    rec = hp.Record(*reads(NO_HIDDEN, blocks=20, n=5000, spoil=jump), 15.0, 71.0)
    two, _ = hp.maximize(hp._start(rec), rec, hp.TWO_STATE)
    p, size = hp.check_model(two, rec, len(hp.TWO_STATE))["drift"]
    assert p < 1e-3 and size == pytest.approx(0.14, abs=0.05)


def test_the_gradient_is_the_derivative_of_the_likelihood():
    rng = np.random.default_rng(2)
    i, q = rng.normal(size=(2, 5000))
    rec = hp.Record(i + 4.0 * np.repeat(rng.integers(0, 2, 50), 100), q, 15.0, 71.0)
    theta = hp._start(rec)
    theta[[1, 3, 10, 11]] = 0.3, 5.0, 0.5, -0.4
    _, grad = hp.log_likelihood(theta, rec, hp.FREE_EXIT)
    for k, p in enumerate(hp.FREE_EXIT):
        step = np.zeros(hp.N_PAR)
        step[p] = 1e-3
        up, down = (hp.log_likelihood(theta + s * step, rec, ())[0] for s in (1, -1))
        assert grad[k] == pytest.approx((up - down) / 2e-3, abs=1e-3 * (1 + abs(grad[k])))


def test_one_blob_is_no_result():
    z = np.random.default_rng(0).normal(size=(2, 2, 5000))
    out = hp.analyze_hidden_share(*z, 15.0, 71.0)
    assert out["verdict"] == "failed" and out["reason"]
