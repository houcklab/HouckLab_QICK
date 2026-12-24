"""two_qubit_parity: two simulated detectors through the compiled program, and the analysis.

The device draws events one after another in continuous time; each flips the parity of A, of B or,
with a chance of its own for each, of both. It tells the qubits apart by the frequency of the tone
that is played, and integrates over the windows that are open. All rates are round example numbers.
"""

import copy
from types import SimpleNamespace

import numpy as np
import pytest

from qicklab.core.fakes import FakeSocCfg
from qicklab.experiments.two_qubit_parity import TwoQubitParity, TwoQubitParityProgram
from qicklab.hardware.board import BaseConfig
from qicklab.runs.two_qubit_parity import run_two_qubit_parity
from tests.sim.device import SimSoc

FREQS = (7095.4, 7148.2)
FS_DAC = 6881.28
GAINS = (1500, 2100)
BLOBS = ((0.03 + 0.01j, 0.004 + 0.003j), (-0.02 + 0.03j, -0.002 + 0.005j))  # center, half distance


class Pair:
    """Two parities. rates: switches per second of A alone and of B alone; events: (rate, chance to
    flip A, chance to flip B); drift: relative swing of all rates, over drift_s; noise_1us per
    quadrature of a 1 us read; glitches: (rate, length [s], factor on the signal of both), any number;
    bursts: start times [s] of bursts of about 30 switches in 5 ms, for A and for B."""

    def __init__(self, rates, events=(0, 0, 0), drift=0.0, drift_s=20.0, noise_1us=0.0035,
                 glitches=(), bursts=None):  # fmt: skip
        self.rates, self.events, self.noise_1us, self.glitches = rates, events, noise_1us, glitches
        self.drift, self.drift_s, self.bursts = drift, drift_s, bursts
        self.parity, self.clock = [1.0, 1.0], 0.0

    def _flip_times(self, span, rng):
        """Moments [s] at which the parity of A and of B changes."""
        rate = np.array([*self.rates, self.events[0]], float)
        top = rate.sum() * (1 + self.drift)
        n = int(top * span + 10 * np.sqrt(top * span) + 100)
        t = np.cumsum(rng.exponential(1 / top, n))
        t = t[t < span]
        swing = 1 + self.drift * np.sin(2 * np.pi * (self.clock + t) / self.drift_s)
        t = t[rng.random(len(t)) < swing / (1 + self.drift)]
        kind = rng.choice(3, len(t), p=rate / rate.sum())
        out = []
        for q in (0, 1):
            chance = np.where(kind == 2, self.events[1 + q], kind == q)
            flips = t[rng.random(len(t)) < chance]
            if self.bursts:
                more = [s - self.clock + 5e-3 * rng.random(rng.poisson(30)) for s in self.bursts[q]]
                flips = np.sort(np.concatenate([flips, *more]))
            out.append(flips[(flips > 0) & (flips < span)])
        return out

    def shots(self, block, rng):
        span = block.n * block.period_us * 1e-6
        t0 = np.arange(block.n) * block.period_us * 1e-6
        factor = np.ones(block.n)
        for rate, length, value in self.glitches:
            for start in rng.uniform(0, span, rng.poisson(rate * span)):
                factor[(t0 > start) & (t0 < start + length)] = value
        flips = self._flip_times(span, rng)
        out = np.empty((block.n, len(block.readouts)), complex)
        for column, read in enumerate(block.readouts):
            (tone,) = [p for p in block.pulses if p.t_us <= read.t_us < p.end_us]
            assert read.t_us + read.length_us <= tone.end_us + 1e-9
            q = next(k for k in (0, 1) if tone.is_near(FREQS[k], FS_DAC, 0.01))
            assert tone.gain == GAINS[q]
            edges = np.concatenate([[0], flips[q], [span + 1]])
            sign = self.parity[q] * (-1.0) ** np.arange(len(edges) - 1)
            area = np.concatenate([[0], np.cumsum(sign * np.diff(edges))])
            begin = t0 + read.t_us * 1e-6
            end = begin + read.length_us * 1e-6
            mean = (np.interp(end, edges, area) - np.interp(begin, edges, area)) / (end - begin)
            sigma = self.noise_1us / np.sqrt(read.length_us)
            noise = sigma * (rng.normal(size=block.n) + 1j * rng.normal(size=block.n))
            center, half = BLOBS[q]
            out[:, column] = factor * (center + half * mean) + noise
            self.parity[q] = sign[-1]
        self.clock += span
        return out


def measure(tmp_path, device, seed=1, **params):
    soc = SimSoc(device, seed=seed)

    def working_config(overrides):
        cfg = copy.deepcopy(BaseConfig)
        cfg.update(length=5.3, readout_length=5.0, adc_trig_offset=0.3, res_phase=0)
        return cfg | {"pulse_freq": FREQS[0], "pulse_gain": GAINS[0]} | overrides

    readouts = [{"Readout": {"Frequency": f, "Gain": g}} for f, g in zip(FREQS, GAINS)]
    qubits = dict(zip("14", readouts))
    ctx = SimpleNamespace(
        soc=soc, soccfg=soc.soccfg, outerFolder=f"{tmp_path}/", working_config=working_config,
        Qubit_Parameters=qubits, Qubit_Readout=1,
    )  # fmt: skip
    plan = dict(partner=4, ro_chs=(0, 1), shots=500_000, duration_s=60, relax_delay=30.0)
    data = run_two_qubit_parity(ctx, plan | dict(read_length=None, plot_disp=False) | params)
    return data["data"], soc


@pytest.fixture(scope="module")
def shared(tmp_path_factory):
    """Events at 60 per second that flip A in 1 of 2 and B in 1 of 5: 6 shared switches per second."""
    device = Pair((170, 288), events=(60, 0.5, 0.2))
    return measure(tmp_path_factory.mktemp("s"), device, seed=2)


def test_the_shared_rate_comes_back(shared):
    d, _ = shared
    assert d["ok"] and d["seen"] and d["warnings"] == ""
    assert abs(d["shared_h_hz"] - 6.0) < 3.5 * d["shared_noise_hz"] and d["shared_noise_hz"] < 0.6
    assert d["shared_lo_hz"] < 6.0 < d["shared_hi_hz"]
    assert d["mean_rate_hz"] == pytest.approx([200, 300], rel=0.02)
    assert d["best_share_h"] == pytest.approx([6 / 200, 6 / 300], rel=0.25)
    assert abs(d["corr_shared_hz"] - 6.0) < 3.5 * d["corr_shared_err_hz"]
    assert abs(d["order_us"]) < 3.5 * d["order_err_us"] and d["order_err_us"] < 5


def test_the_axes_are_the_played_ones(shared):
    d, soc = shared
    block = soc.timelines[-1].blocks[-1]
    first, second = block.readouts
    assert (first.ro, second.ro) == (0, 1)
    assert d["period_us"] == pytest.approx(block.period_us, abs=1e-9)
    assert d["read_lag_us"] == pytest.approx(second.t_us - first.t_us, abs=1e-9)
    assert d["window_us"] == pytest.approx(first.length_us, abs=1e-9) == second.length_us
    assert soc.timelines[-1].max_late_cycles <= 0


def test_the_tones_keep_their_phase():
    """The downconversion is at the frequency of the tone to all 32 bits, for both qubits."""
    soccfg = FakeSocCfg()
    cfg = copy.deepcopy(BaseConfig) | dict(
        ro_chs=[0, 1], pulse_freq=FREQS[0], partner_freq=FREQS[1], pulse_gain=1, partner_gain=1,
        readout_length=5.0, adc_trig_offset=0.3, length=5.3, shots=10, relax_delay=10.0, res_phase=0,
    )  # fmt: skip
    prog = TwoQubitParityProgram(soccfg, cfg)
    gen, bits = soccfg["gens"][cfg["res_ch"]], 2**32
    for (ro, reg, _), freq in zip(prog.reads, FREQS):
        readout = soccfg["readouts"][ro]
        tone = reg * gen["fs"] / bits + round(freq / gen["fs"]) * gen["fs"]  # the image at freq
        assert tone == pytest.approx(freq, abs=1e-4)
        down = soccfg.freq2reg_adc(prog.ro_chs[ro]["freq"], ro_ch=ro, gen_ch=cfg["res_ch"])
        beat = tone / readout["f_dds"] - down / bits
        assert abs(beat - round(beat)) < 1e-12


def test_independent_qubits_give_a_limit(tmp_path):
    d, _ = measure(tmp_path, Pair((200, 300)), seed=3, duration_s=40)
    assert d["ok"] and not d["seen"] and np.isnan(d["order_us"])
    assert 0.3 < d["shared_hi_hz"] < 2.5


def test_common_glitches_and_drifting_rates_are_not_shared(tmp_path):
    """Drops of the signal to 0.4 for 0.3 ms, 5 per second, and to 0.8 for one read, 20 per second:
    the small ones push both points most of the way to the other blob. All rates swing by 60 %."""
    device = Pair((200, 300), drift=0.6, glitches=((5.0, 3e-4, 0.4), (20.0, 4e-5, 0.8)))
    d, _ = measure(tmp_path, device, seed=4, duration_s=40)
    assert d["ok"] and not d["seen"] and d["shared_hi_hz"] < 2.5
    assert 0.002 < np.mean(d["cut_share"]) < 0.02 and not np.any(d["episodes"])
    assert d["rate_hz"].max() > 1.1 * d["rate_hz"].min()


def test_a_qubit_near_its_node_is_no_result(tmp_path, capsys):
    d, _ = measure(tmp_path, Pair((200, 300), noise_1us=0.012), duration_s=20)
    assert not d["ok"] and "2.5 sigma" in d["reason"]
    assert "near its node" in capsys.readouterr().out
    assert d["separation"].shape == (1, 2)


def test_episodes_that_both_qubits_have(tmp_path):
    """Steady switching plus bursts of 30 switches in 5 ms, 30 in each qubit, 10 of them in both."""
    rng = np.random.default_rng(0)
    start = 0.5 + 0.76 * rng.permutation(50) + rng.uniform(0, 0.5, 50)
    device = Pair((200, 300), bursts=(start[:30], np.append(start[:10], start[30:])))
    d, _ = measure(tmp_path, device, seed=5, duration_s=40)
    assert d["n_records_used"] == 2 and np.all(np.abs(d["episodes"] - 30) <= 2)
    assert 9 <= d["episode_pairs"].min() and d["episode_pairs"].max() <= 12
    assert np.all(d["episode_share_lo"] > 0.1) and np.all(d["episode_share_hi"] < 0.6)
    # 30 more in one of three; at 6000 per second a third of them cancel or are too short to see
    assert np.all(d["extra_switches"] > 4) and np.all(d["extra_switches"] < 10)


def test_short_records_and_wrong_partners_are_refused(tmp_path):
    with pytest.raises(ValueError, match="shots"):
        measure(tmp_path, Pair((200, 300)), shots=10_000)
    with pytest.raises(ValueError, match="partner"):
        measure(tmp_path, Pair((200, 300)), partner=1)
    with pytest.raises(ValueError, match="two readout channels"):
        measure(tmp_path, Pair((200, 300)), ro_chs=(0,))


def test_ctrl_c_keeps_the_records(tmp_path, monkeypatch):
    calls = []
    append = TwoQubitParity._append

    def stop_after_one(self, z):
        append(self, z)
        calls.append(1)
        if len(calls) == 2:
            raise KeyboardInterrupt

    monkeypatch.setattr(TwoQubitParity, "_append", stop_after_one)
    d, _ = measure(tmp_path, Pair((200, 300)), shots=310_000, duration_s=1000)
    assert d["separation"].shape == (2, 2) and d["ok"]
