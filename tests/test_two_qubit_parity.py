"""two_qubit_parity: two simulated detectors through the compiled program, and the analysis.

The device draws events one after another in continuous time; each flips the parity of A, of B or,
with a chance of its own for each, of both. It tells the qubits apart by the frequency of the tone
that is played, and integrates over the windows that are open. The cases that the program does not
change go to the analysis directly (reads). All rates are round example numbers.
"""

import copy
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

import qicklab.experiments.two_qubit_parity as experiment
from qicklab.analysis import two_qubit_parity as tp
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


TIMING = (15.0, 41.0, 15.6)  # window, period, lag from A to B (us)
FAR = ((30 + 10j, np.exp(0.3j)), (-20 + 25j, np.exp(1.9j)))  # blob midpoint (sigma), direction


def switch_times(rng, span, up, down, kicks=()):
    """State at 0 and the times (us) at which a parity changes: 0 -> 1 at `up` per second, 1 -> 0 at
    `down`, and at every one of `kicks`."""
    t, first = 0.0, int(rng.random() < up / (up + down))
    state, out, kicks = first, [], [*np.sort(kicks), np.inf]
    k = 0
    while True:
        after = t + rng.exponential(1e6 / (down if state else up))
        t = min(after, kicks[k])
        k += kicks[k] < after
        if t >= span:
            return first, np.array(out)
        out.append(t)
        state = 1 - state


def reads(seed, rates, kicks=((), ()), lost=(), n=1_000_000, level=0.0, drift=0.0):
    """One record of complex reads of two qubits, 5 sigma. rates: (0 -> 1, 1 -> 0) of A and of B; kicks:
    times (us) of more switches of A and of B; lost: (begin, end) (us) with the signal at `level`;
    drift: sigma by which both blobs move along their line, evenly over the record."""
    rng, out, (window, period, lag) = np.random.default_rng(seed), [], TIMING
    for q, (center, along) in enumerate(FAR):
        t = q * lag + period * np.arange(n)
        first, flips = switch_times(rng, n * period, *rates[q], kicks[q])
        edges = np.concatenate([[0], flips, [(n + 2) * period]])
        sign = (2 * first - 1) * (-1.0) ** np.arange(len(edges) - 1)
        area = np.concatenate([[0], np.cumsum(sign * np.diff(edges))])
        mean = (np.interp(t + window, edges, area) - np.interp(t, edges, area)) / window
        z = center + (2.5 * mean + drift * np.linspace(0, 1, n)) * along
        for begin, end in lost:
            z[slice(*np.searchsorted(t, (begin, end), side="right"))] *= level
        out.append(z + rng.normal(size=n) + 1j * rng.normal(size=n))
    return out


def printed(d, capsys):
    """What the step prints about a result."""
    bursts = getattr(TwoQubitParity, "_report_bursts", None)
    step = SimpleNamespace(cfg={"partner": 4}, _report_bursts=bursts)
    capsys.readouterr()
    TwoQubitParity._report(step, d)
    return capsys.readouterr().out


@pytest.fixture
def short_twin(monkeypatch):
    """Half the simulated twin, for tests that do not need the efficiency to a few percent."""
    monkeypatch.setattr(tp, "_TWIN_READS", 125_000)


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


@pytest.mark.usefixtures("short_twin")
def test_independent_qubits_give_a_limit(tmp_path):
    d, _ = measure(tmp_path, Pair((200, 300)), seed=3, shots=1_000_000, duration_s=40)
    assert d["ok"] and not d["seen"] and np.isnan(d["order_us"])
    assert 0.3 < d["shared_hi_hz"] < 2.5


@pytest.mark.usefixtures("short_twin")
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


def test_noise_alone_gives_a_figure_with_empty_panels(tmp_path, monkeypatch, capfd):
    """Flat noise, as from the fake board of a dry run."""

    class Noise:
        def shots(self, block, rng):
            x = rng.uniform(-1, 1, (2, block.n, len(block.readouts)))
            return 0.01 * (x[0] + 1j * x[1])

    figures = []
    monkeypatch.setattr(experiment.plt, "close", figures.append)
    d, _ = measure(tmp_path, Noise(), duration_s=20)
    monkeypatch.undo()
    assert not d["ok"] and "left out" in d["reason"]
    assert len(list(tmp_path.rglob("*.png"))) == 1 and "Traceback" not in capfd.readouterr().err
    texts = [x.get_text() for ax in figures[0].axes for x in ax.texts]
    assert sum("no result" in x for x in texts) == 3
    experiment.plt.close(figures[0])


@pytest.mark.usefixtures("short_twin")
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


@pytest.mark.usefixtures("short_twin")
@pytest.mark.parametrize("how", ["lost connection", "Ctrl-C between I and Q"])
def test_an_interrupted_run_is_analyzed(tmp_path, monkeypatch, how):
    """Both come in the second record; the first one is analyzed and the file is complete."""
    take, write, calls = experiment.acquire_with_retry, h5py.Dataset.__setitem__, []

    def acquire(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2 and how == "lost connection":
            raise ConnectionError("gone")
        return take(*args, **kwargs)

    def setitem(self, args, value):
        write(self, args, value)
        if self.name == "/shots_i" and how != "lost connection":
            monkeypatch.setattr(h5py.Dataset, "__setitem__", write)
            raise KeyboardInterrupt

    monkeypatch.setattr(experiment, "acquire_with_retry", acquire)
    monkeypatch.setattr(h5py.Dataset, "__setitem__", setitem)
    run = dict(shots=310_000, duration_s=1000)
    if how == "lost connection":
        with pytest.raises(ConnectionError):  # after the analysis, so that the session knows
            measure(tmp_path, Pair((200, 300)), **run)
    else:
        measure(tmp_path, Pair((200, 300)), **run)
    (path,) = tmp_path.rglob("*.h5")
    with h5py.File(path) as f:
        assert len(f["shots_i"]) == len(f["shots_q"]) == len(f["t_s"]) == 1
        assert f["ok"][()] and f["separation"].shape == (1, 2) and "shared_h_hz" in f
    assert list(tmp_path.rglob("*.png"))


def test_short_common_bursts_are_not_called_rare(capsys):
    """18000 common bursts per hour of 10 switches in 55 us: hardly one is found as an episode, and the
    step says so. The shared switches tell how many there are."""
    rng = np.random.default_rng(1)
    begin = rng.uniform(0, 41e6, rng.poisson(5 * 41))
    kicks = [np.repeat(begin, rng.poisson(10, len(begin))) for _ in "AB"]
    kicks = [k + rng.exponential(55, len(k)) for k in kicks]
    d = tp.analyze([reads(1, ((200, 200), (300, 300)), kicks)], *TIMING)
    assert d["burst_us"].tolist() == [55, 142, 700, 4000] and d["burst_seen"].shape == (4, 3)
    assert d["burst_seen"][0, 2] < 0.05
    assert not np.any(d["burst_share_hi"][0] < 0.02)
    assert d["seen"] and d["burst_limit_per_hour"][0] > 18000
    assert d["burst_per_hour_lo"][0] < 18000 < d["burst_per_hour_hi"][0]
    text = printed(d, capsys)
    assert "55 us: found in A" in text and "nearly blind" in text and "not shown for any" in text


def test_a_limit_that_is_nan_shows_nothing(shared, capsys):
    nan = {"episode_share_hi": np.full(2, np.nan), "burst_share_hi": np.full((4, 2), np.nan)}
    text = printed(shared[0] | {"episode_valid": np.ones(2)} | nan, capsys)
    assert "not shown" in text and ": shown" not in text
    d = {key: np.full(4, np.nan) for key in ("burst_limit_per_hour", "burst_per_hour_h")}
    d |= {"burst_us": np.array(tp.BURSTS_US), "burst_seen": np.ones((4, 3)), "seen": False}
    d |= {"burst_per_hour_lo": np.zeros(4), "burst_per_hour_hi": np.zeros(4)}
    limits = np.array([[np.nan, 0.001], [0.03, 0.001], [0.01, 0.01], [0.001, 0.002]])
    TwoQubitParity._report_bursts(d | {"burst_share_hi": limits})
    text = capsys.readouterr().out
    assert "shown for bursts of 4 ms; not shown for 55 us, 142 us, 700 us" in text
    assert "shown for bursts of 700 us, 4 ms; not shown for 55 us, 142 us" in text


@pytest.mark.usefixtures("short_twin")
def test_losses_of_the_signal_go_before_the_blobs_are_found():
    """2 ms every second, midpoints 32 sigma from the origin; then a record without a signal for a third
    of the time, which is left out, and one with a single loss of 60 ms."""
    rates = ((200, 200), (300, 300))
    lost = [(s * 1e6, s * 1e6 + 2e3) for s in range(21)]
    d = tp.analyze([reads(1, rates, lost=lost, n=500_000)], *TIMING)
    assert d["ok"] and not d["seen"]
    assert d["separation"] == pytest.approx(np.full((1, 2), 5.0), abs=0.15)
    assert 0.002 < d["cut_share"][0] < 0.004
    half = 300_000
    bad = reads(2, rates, lost=[(4e6, 8.1e6)], n=half)
    good = reads(3, rates, lost=[(5e6, 5.06e6)], n=half)
    d = tp.analyze([bad, good], *TIMING)
    assert d["ok"] and d["used"].tolist() == [False, True]
    assert "1 of 2 records left out: more than 25 % of the time cut out" in d["warnings"]
    assert d["separation"] == pytest.approx(np.full((2, 2), 5.0), abs=0.15)


def test_quiet_qubits_that_always_switch_together_are_no_loss():
    """One switch in the record, in both, with blobs 12 sigma apart: the far reads are the same ones."""
    rng, n = np.random.default_rng(5), 500_000
    sign = np.where(np.arange(n) > 300_000, 1, -1)
    z = [c + 6 * sign * along + rng.normal(size=n) + 1j * rng.normal(size=n) for c, along in FAR]
    assert not tp.lost_reads(z).any()
    noise = rng.normal(size=n) + 1j * rng.normal(size=n)
    z = [np.where(np.arange(n) % 25_000 < 49, noise, x) for x in z]
    assert 0.001 < tp.lost_reads(z).mean() < 0.004


def test_unequal_rates(capsys):
    """100 per second up, 2000 down, and 6 shared ones."""
    records, rng = [], np.random.default_rng(3)
    for seed in (1, 2):
        both = rng.uniform(0, 41e6, rng.poisson(6 * 41))
        records.append(reads(seed, ((100, 2000), (2000, 100)), (both, both)))
    d = tp.analyze(records, *TIMING)
    assert d["seen"] and abs(d["shared_h_hz"] - 6.0) < 3.5 * d["shared_noise_hz"] + 0.3
    # the check without a threshold cannot say anything here, and does not blame bursts
    assert np.isnan(d["corr_shared_hz"]) and "burst" not in d["warnings"]
    assert np.sort(d["mean_gains_hz"], axis=1) == pytest.approx(
        np.array([[106, 2006]] * 2), rel=0.1
    )
    text = printed(d, capsys)
    assert "per second one way" in text and "switches per second of record" in text
    assert "without a threshold: not used" in text


def test_a_slow_and_a_fast_direction_keep_their_efficiency():
    """0.2 per second up, 3000 down, and 1.5 shared ones. A twin with both rates raised in proportion
    has stays shorter than a read: it finds a quarter of its shared switches, the record all of them."""
    both = np.random.default_rng(6).uniform(0, 41e6, 62)
    d = tp.analyze([reads(6, ((0.2, 3000), (3000, 0.2)), (both, both))], *TIMING)
    assert d["seen"] and d["efficiency"][:, 0] == pytest.approx([1, 1], abs=0.25)
    assert d["shared_lo_hz"] < 62 / 41 < d["shared_hi_hz"]
    assert d["shared_h_hz"] == pytest.approx(62 / 41, rel=0.35)


def test_fast_switching_shares_as_much_in_the_twin_as_in_the_record():
    """3000 per second both ways, 8 reads per stay, 300 shared ones: 40 % of them are detected, but 66 %
    of those of a twin in which half of the switches are shared."""
    both = np.random.default_rng(9).uniform(0, 41e6, 300 * 41)
    d = tp.analyze([reads(9, ((3000, 3000), (3000, 3000)), (both, both))], *TIMING)
    assert d["shared_h_hz"] == pytest.approx(300, rel=0.2)


def test_the_limit_is_never_below_the_sensitivity():
    """8000 switches with a partner by chance for 2.5 %: counts 1.9 standard deviations below that
    level still leave a limit of two standard errors. Without sharing it holds in 19 of 20 records, with
    a share of 4 errors the interval does."""
    n, p0, rng = 8000, 0.025, np.random.default_rng(0)
    error = np.sqrt(p0 / n)
    hits = rng.binomial(n, p0, (61, 400))
    hits[0, 0] = n * (p0 - 1.9 * error)
    share = tp.excess_share(np.full(hits.shape, n), hits)
    assert share["h"][0] < -1.5 * error and share["hi"][0] > 1.9 * error
    assert np.all(share["hi"] >= 1.959 * share["noise"]) and np.mean(share["lo"] == 0) > 0.94
    true = 4 * error
    hits[0] = rng.binomial(n, true + (1 - true) * p0, 400)
    share = tp.excess_share(np.full(hits.shape, n), hits)
    assert np.mean((share["lo"] < true) & (true < share["hi"])) > 0.92


@pytest.mark.usefixtures("short_twin")
def test_common_switches_that_come_later_are_counted(capsys):
    """B follows A after 150 us on average. The quoted window of one read period holds a fifth of these switches, and
    the step called the rest a sign of glitches."""
    records = []
    for seed in range(3):
        events = np.sort(np.random.default_rng(seed).uniform(0, 41e6, 164))  # 4 per second
        later = events + np.random.default_rng(50 + seed).exponential(150.0, 164)
        records.append(reads(80 + seed, ((100, 100), (150, 150)), (events, later[later < 41e6])))
    d = tp.analyze(records, *TIMING)
    assert d["seen"] and d["shared_h_hz"] < 2
    assert (
        200 < d["later_window_us"] <= 1000 and abs(d["later_hz"] - 4) < 3 * d["later_err_hz"] < 2.5
    )
    text = printed(d, capsys)
    assert not d["doubt"] and "SHARED" in text and "a delay, or bursts" in text


@pytest.mark.usefixtures("short_twin")
def test_weak_common_glitches_are_not_called_shared(capsys):
    """The signal at 0.9 for 0.3 ms, 5 times per second, moves both points 3 of 5 sigma toward the other
    blob: the quiet qubits seem to switch together and return. Real shared switches stay."""
    rng, quiet, records = np.random.default_rng(2), ((5, 5), (5, 5)), []
    for seed in (1, 2):
        begin = np.sort(rng.uniform(0, 41e6, 5 * 41))
        records.append(reads(seed, quiet, lost=[(t, t + 300) for t in begin], level=0.9))
    d = tp.analyze(records, *TIMING)
    text = printed(d, capsys)
    assert d["seen"] and "SHARED" not in text and "NOT shown to be shared" in text
    assert d["returns"] and d["returning"] > 0.7 and d["returning_expected"] < 0.1
    both = rng.uniform(0, 41e6, 3 * 41)
    d = tp.analyze([reads(3, quiet, (both, both))], *TIMING)
    assert d["seen"] and d["doubt"] == "" and "SHARED switches" in printed(d, capsys)
    assert d["shared_lo_hz"] < 3 < d["shared_hi_hz"]


def test_how_often_shared_switches_return_by_chance():
    """800 s of exact switch times with 10 shared ones per second, through count() against the formula."""
    span, period = 800e6, TIMING[1]
    shifts = np.concatenate([[0.0], *(sign * np.arange(1, 11) * 1e5 for sign in (1, -1))])
    ends = np.array([-np.inf, span]), np.array([0.0, np.inf])
    for seed, rates in enumerate((((200, 200), (300, 300)), ((5, 2000), (5, 2000)))):
        rng = np.random.default_rng(seed)
        both = rng.uniform(0, span, 8000)
        a, b = (switch_times(rng, span, *rate, both)[1] for rate in rates)
        counts = [
            tp.count(*pair, ends, np.array([1.01 * period]), shifts) for pair in ((a, b), (b, a))
        ]
        usual = tp.usual_returns(np.array(rates, float), 10.0, period)
        share, _ = tp._returning(np.array(counts)[..., 0], usual)
        assert share == pytest.approx(usual, abs=0.05), rates


def test_blobs_that_drift_do_not_change_the_rates():
    """By 2 of the 5 sigma between them within a record; at first the rates came out 25 % too high."""
    for drift, seed in ((2.0, 2), (3.0, 3), (0.0, 1)):
        for z, rate in zip(reads(seed, ((200, 200), (300, 300)), drift=drift), (200, 300)):
            d = tp.decode(z, *TIMING[:2])
            assert d["gains_hz"] == pytest.approx([rate] * 2, rel=0.05), drift
            assert d["drift"] == pytest.approx(drift, abs=0.25)


def test_the_run_says_at_once_what_it_can_see(tmp_path, monkeypatch, capsys):
    """After the first record with two blobs, and an error there does not end the run."""
    calls, real = [], tp.burst_visibility

    def none_at_first(*args):
        calls.append(1)
        return real(*args) if len(calls) > 1 else None

    monkeypatch.setattr(tp, "burst_visibility", none_at_first)
    monkeypatch.setattr(TwoQubitParity, "display", lambda *args, **kwargs: None)
    run = dict(shots=310_000, duration_s=50)
    measure(tmp_path / "a", Pair((200, 300)), **run)
    text = capsys.readouterr().out
    i, q = np.random.default_rng(0).normal(size=(2, 2, 100_000))
    assert real(i + 1j * q, *TIMING) is None
    assert len(calls) == 2 and text.index("record 2/") < text.index("found in both: 55 us 0 %")
    assert text.count("nearly blind to common bursts of 55 us, 142 us") == 1

    def broken(*args):
        raise RuntimeError("no twin")

    monkeypatch.setattr(tp, "burst_visibility", broken)
    d, _ = measure(tmp_path / "b", Pair((200, 300)), **run)
    assert len(d["t_s"]) == 4 and d["stopped_by"] == ""
    assert capsys.readouterr().out.count("no twin") == 1


def test_steady_switching_gives_no_episodes():
    """Two hours each: at 60 and 2000 per second switches come in pairs, at 5 per second 2 s hold too
    few of them for a rate. Then one real cluster."""
    rng = np.random.default_rng(4)
    for up, down in ((60, 2000), (5, 5)):
        found = 0
        for _ in range(176):
            t = np.cumsum(rng.exponential((1e6 / up, 1e6 / down), (50 * up, 2)).ravel())
            t = t[t < 41e6]
            found += len(tp.find_episodes(t, 41e6)[0])
        assert found <= 2, (up, down)
        burst = 20e6 + rng.uniform(0, 5e3, 40)
        begin, end = tp.find_episodes(np.sort(np.append(t, burst)), 41e6)
        assert len(begin) == 1 and abs(begin[0] - 20e6) < 1e4 and end[0] < 20.015e6
