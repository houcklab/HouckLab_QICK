"""Tune-up of a short pi/2 pulse for randomized benchmarking, and the calibration of the EF pi pulse.

`GateTuneup` adjusts the drive frequency, gain, derivative weight and virtual-Z phase of one `Gate`
from data only: two rounds of trains, then rounds in which gain, derivative weight and phase are
varied together under random Clifford circuits, then a benchmark of the result with other circuits.
`EFCalibration` measures the anharmonicity and the pi pulse on the 1-2 transition. Both play
through `play_sequences`. docs/experiments/gate_tuneup.md
"""

import json
from dataclasses import asdict, replace

import matplotlib.pyplot as plt
import numpy as np

from qicklab.analysis import gate_tuneup as fits
from qicklab.analysis.clifford_rb import (
    GATES_PER_CLIFFORD,
    calibrate_readout,
    carried_over,
    circuit_set,
    left_over,
    state_probabilities,
)
from qicklab.core.config import GAIN_MAX
from qicklab.core.experiment import ExperimentClass
from qicklab.experiments.gate_sequence import Gate, encode_sequence, max_gates, play_sequences

SCAN = (0.25, 0.5, 0.75, 1.25, 1.5)  # gains of the two-pulse scan that fixes the branch
TARGET_LOSS = 0.35  # loss of contrast (-ln d) of the tuning circuits at the center
SPAN_LOSS = 0.1  # and what one step of a parameter adds: more is not quadratic any more
NEAR = 0.03  # rad: how far the trains can be off (a tail of the line biases them)
DONE = (
    0.12  # converged: what the last step gained, with its error, is less than this part of the loss
)
LOSS = np.array([fits.LOSS_EPS, fits.LOSS_ZETA])
# circuits per setting / per length, each played in two versions. Many circuits with few shots: far
# from the optimum the scatter between circuits is several times the shot noise
N_TUNE, N_CHECK = 32, 16
PASSES = 2  # through all sequences of a round, so that a drift hits every setting alike
TUNE_SEED, CHECK_SEED = 1, 2  # different circuits: the benchmark never saw the tuning
WARN_T1, REFUSE_T1 = 4.5, 2  # relax_delay in T1: below, a warning / no verdict
SMALL = 0.005  # rad: a change of angle or phase that costs less than 5e-6 per gate


def trains_up_to(longest):
    """(setting 0, kind, k): the trains that fix angle, phase and frame of one gate."""
    ks = [2**i for i in range(6) if 2**i <= longest]
    trains = [(0, "angle_ref", k) for k in (0, 1, 2)]
    return trains + [(0, kind, k) for kind in ("angle", "phase", "idle", "idle_ref") for k in ks]


def paired_circuits(lengths, n, seed):
    """n random circuits per length, each as [ends in |0>, the same Cliffords ending in |1>]."""
    return circuit_set(lengths, 2 * n, seed=seed, paired=True).names


class TuneupFailed(RuntimeError):
    """The data say that the setting cannot be tuned; the message says why."""


class GateTuneup(ExperimentClass):
    """Joint tune-up of one pi/2 gate (docs/experiments/gate_tuneup.md).

    cfg: start_gate, ef_gate (dicts of Gate fields, ef_gate None: |2> is not read), shots, tune_rounds,
    and what play_sequences reads. After acquire(): `gate` (the setting to use), `status` "tuned",
    "unchanged", "not converged" or "failed", `reason`.
    """

    # playing ----------------------------------------------------------------------------------
    def _play(self, label, center, items):
        """Play [(Gate, names)] next to the readout calibration of `center`; keep everything.
        Returns the probabilities (item, state) and their errors."""
        cfg = self.cfg
        ef = None if cfg["ef_gate"] is None else Gate(**cfg["ef_gate"])
        prepared = [[], ["X", "X"]] + ([] if ef is None else [["X", "X", "EF"]])
        sequences = [(center, names) for names in prepared] + list(items)
        k = len(prepared)
        shots = int(cfg["shots"])
        iq, info = play_sequences(
            self.soc, self.soccfg, cfg, sequences, shots, ef=ef, passes=PASSES,
            seed=len(self._plays), every=range(k),
        )  # fmt: skip
        gates = list(dict.fromkeys(g for g, _ in sequences))
        raw = {
            "label": label,
            "iq": np.array(iq[k:]),
            "gates": json.dumps([asdict(g) for g in gates]),
            "gate_index": np.array([gates.index(g) for g, _ in items]),
            "sequences": np.array([encode_sequence(names) for _, names in items]),
        }
        raw.update({f"iq_state{j}": z for j, z in enumerate(iq[:k])})
        self._plays.append(raw)
        readout = calibrate_readout(*iq[:k])
        contrast = readout.assign[0, 0] - readout.assign[0, 1]
        noise = np.sqrt(0.5 / min(len(z) for z in iq[:2]))
        print(f"[gate_tuneup] {label}: {len(items)} sequences x {shots} shots in "
              f"{len(info['programs'])} programs, readout contrast {contrast:.3f}")  # fmt: skip
        rest = cfg["relax_delay"] + cfg["length"]  # the prepared states play in every program
        self.wall_us += sum(len(z) * (rest + len(names) * self._slot_us(center))
                            for z, (_, names) in zip(iq, sequences, strict=True))  # fmt: skip
        if not contrast > max(5 * noise, 0.05):
            raise TuneupFailed(
                f"the readout does not tell |0> from the state after two pulses (contrast "
                f"{contrast:.3f} +- {noise:.3f}): no drive, wrong frequency, or no readout"
            )
        if "played" in info:
            raw["played"] = info["played"]
            self._carried += carried_over(iq, info["played"], readout)
            left, left_err = left_over(self._carried)
            if left - 2 * left_err > np.exp(-REFUSE_T1):
                raise TuneupFailed(f"no verdict: shots follow each other after about {-np.log(left):.1f} T1, "
                                   "take a relax_delay of 5 T1 or more")  # fmt: skip
        p, err = state_probabilities(raw["iq"], readout)
        return p, np.hypot(err, 1 / shots)  # no error is zero

    # trains -----------------------------------------------------------------------------------
    def _train_round(self, label, gate, trains, others=(), scan=(), lengths=()):
        """Trains of `gate` (setting 0) and of the settings `others`; returns (fit, benchmark)."""
        settings = [gate, *others]
        items = [
            (settings[s], names) for s, kind, k in trains for names in fits.train_names(kind, k)
        ]
        items += [(replace(gate, gain=round(gate.gain * x)), ["X", "X"]) for x in scan]
        n = len(items)
        if len(lengths):
            items += [(gate, names) for names in paired_circuits(lengths, N_CHECK, TUNE_SEED)]
        p, err = self._play(label, gate, items)
        m = 2 * len(trains)
        extra = None
        if scan:
            extra = ([round(gate.gain * x) / gate.gain for x in scan], 1 - p[m:n, 0], err[m:n, 0])
        fit = fits.fit_trains(trains, *self._pairs(p[:m], err[:m]), extra)
        self._keep(label, gate, trains_eps=fit["eps"][0], trains_eps_err=fit["eps_err"][0],
                   trains_zeta=fit["zeta"][0], trains_zeta_err=fit["zeta_err"][0],
                   trains_phi=fit["phi"], trains_phi_err=fit["phi_err"])  # fmt: skip
        print(f"[gate_tuneup] {label}: angle error {fit['eps'][0]:+.4f}({fit['eps_err'][0]:.4f}), "
              f"phase error {fit['zeta'][0]:+.4f}({fit['zeta_err'][0]:.4f}) rad per pulse, "
              f"frame {self._frequency_error(gate, fit):+.4f} MHz, chi2 {fit['chi2']:.1f}")  # fmt: skip
        if not fit["ok"]:
            raise TuneupFailed(f"{label}: {fit['reason']}")
        return fit, self._benchmark(p[n:], err[n:], lengths) if len(lengths) else None

    @staticmethod
    def _pairs(p, err):
        """(d, error) of trains played as pairs (+, -)."""
        return p[1::2, 0] - p[::2, 0], np.hypot(err[::2, 0], err[1::2, 0])

    @staticmethod
    def _benchmark(p, err, lengths):
        shape = (len(lengths), N_CHECK, 2, -1)
        d, _, out, out_err = fits.pair_signals(p.reshape(shape), err.reshape(shape))
        return fits.benchmark(lengths, d, out, out_err)

    def _slot_us(self, gate):
        return gate.slot_cycles / self.soccfg["gens"][self.cfg["qubit_ch"]]["f_fabric"]

    def _frequency_error(self, gate, fit):
        """Drive frequency minus qubit frequency [MHz]."""
        return fit["phi"] / (2 * np.pi * self._slot_us(gate))

    def _correct(self, gate, fit):
        """The gate with the errors of a train fit taken out: angle, frame frequency, phase."""
        gain = gate.gain * fits.HALF_PI / (fits.HALF_PI + fit["eps"][0])
        # moving the tone by the frame error takes about 4 / pi of its phase out of a pulse
        part = 4 / np.pi * gate.gate_cycles / gate.slot_cycles + gate.idle_cycles / gate.slot_cycles
        zeta = fit["zeta"][0] - part * fit["phi"]
        return self._gate(gate, gain=gain, vz_deg=gate.vz_deg - np.degrees(zeta),
                          freq_mhz=gate.freq_mhz - self._frequency_error(gate, fit))  # fmt: skip

    @staticmethod
    def _gate(gate, gain, **changes):
        if not 1 <= round(gain) <= GAIN_MAX:
            raise TuneupFailed(f"a pi/2 pulse of {gate.gate_cycles} cycles needs gain {gain:.0f}, "
                               f"the DAC has 1..{GAIN_MAX}")  # fmt: skip
        if abs(changes.get("vz_deg", 0.0)) > 80:
            raise TuneupFailed(f"the phase error of the pulse is {-changes['vz_deg']:.0f} deg")
        return replace(gate, gain=round(gain), **{k: float(v) for k, v in changes.items()})

    # random circuits --------------------------------------------------------------------------
    def _side_effect(self, change):
        """(eps, zeta) that a change of drag causes, from the trains."""
        return self.slope * change + self.bend * change**2

    def _moved(self, gate, step):
        """The gate with its errors moved by step = (eps, zeta, drag): gain and phase also take back
        what the change of drag does to them."""
        eps, zeta = step[:2] - self._side_effect(step[2])
        return self._gate(gate, gate.gain * (1 + eps / fits.HALF_PI),
                          vz_deg=gate.vz_deg + np.degrees(zeta), drag=gate.drag + step[2])  # fmt: skip

    def _surface_round(self, label, gate, spans, m):
        """One round over gain, phase and drag; returns (fit, pulses per circuit)."""
        steps = fits.design(3) * spans
        settings = [self._moved(gate, s) for s in steps]
        # what the whole-number gain really does
        for s, g in zip(steps, settings, strict=True):
            s[0] = (g.gain / gate.gain - 1) * fits.HALF_PI + self._side_effect(s[2])[0]
        # trains at the center and at the two other values of drag: where these settings really are
        shaped = [0, 3, 6]
        trains = [(0, "angle_ref", k) for k in (0, 1, 2)]
        trains += [(j, kind, k) for j in range(3) for kind in ("angle", "phase")
                   for k in (1, 2, 4, 8, 16, 32)]  # fmt: skip
        items = [(settings[shaped[j]], names) for j, *t in trains for names in fits.train_names(*t)]
        n = len(items)
        items += [(g, names) for g in settings for names in paired_circuits([m], N_TUNE, TUNE_SEED)]
        p, err = self._play(label, gate, items)
        found = fits.fit_trains(trains, *self._pairs(p[:n], err[:n]))
        if found["ok"]:
            errors = np.array([found["eps"], found["zeta"]])
            off = (errors[:, 1:] - errors[:, :1]) - steps[shaped[1:], :2].T
            steps[shaped[1:], :2] += off.T
            self.slope = self.slope + (off[:, 0] - off[:, 1]) / (2 * spans[2])
            self.bend = self.bend + (off[:, 0] + off[:, 1]) / (2 * spans[2] ** 2)
        shape = (len(settings), N_TUNE, 2, -1)
        d, _, out, out_err = fits.pair_signals(p[n:].reshape(shape), err[n:].reshape(shape))
        loss, without = fits.circuit_loss(d, out, out_err)
        fit = fits.fit_surface(steps / spans, loss, without, [SPAN_LOSS] * 2, NEAR / spans[:2])
        self._keep(label, gate, trains_eps=found["eps"][0], trains_eps_err=found["eps_err"][0],
                   trains_zeta=found["zeta"][0], trains_zeta_err=found["zeta_err"][0])  # fmt: skip
        return fit, m * GATES_PER_CLIFFORD

    # the protocol -----------------------------------------------------------------------------
    def acquire(self, progress=False):
        self._plays, self._history, self.wall_us = [], [], 0.0
        self._carried, self._expected = np.zeros(8), None
        self.start = self.gate = Gate(**self.cfg["start_gate"])
        self.gate_err = dict.fromkeys(("freq_mhz", "gain", "drag", "vz_deg"), np.nan)
        self.status, self.reason, self.checks = "failed", "", {}
        self.error = self.error_err = self.offset_mhz = self.offset_mhz_err = np.nan
        try:
            self._tune()
        except TuneupFailed as err:
            self.gate, self.status, self.reason = self.start, "failed", str(err)
        left, left_err = left_over(self._carried)
        if self.status != "failed" and left - 2 * left_err > np.exp(-WARN_T1):
            text = f"relax_delay is only about {-np.log(left):.1f} T1, errors are read high"
            self.reason = "; ".join(filter(None, (self.reason, text)))
        print(f"[gate_tuneup] {self.status}{': ' + self.reason if self.reason else ''}")
        self.data = {"config": self.cfg, "data": self._record()}
        return self.data

    def _tune(self):
        gate = self.start
        # 1. capture: branch, angle, phase and frequency from short to long trains
        for _ in range(2):
            scan = [x for x in SCAN if round(x * gate.gain) <= GAIN_MAX]
            fit, _ = self._train_round("trains 1", gate, trains_up_to(8), scan=scan)
            if abs(fit["eps"][0]) < 0.5:
                break
            # another branch (3 pi / 2, say): the phase measured there says nothing about pi / 2
            gate = self._correct(gate, fit | {"zeta": [0.0], "phi": 0.0})
        else:
            raise TuneupFailed("two gain scans in a row found an angle far from pi / 2")
        gate = self._correct(gate, fit)

        # 2. longer trains, and how drag changes angle and phase of the pulse
        trains = trains_up_to(32)
        delta = 0.3
        others = [replace(gate, drag=gate.drag + s) for s in (delta, -delta)]
        trains += [
            (s, kind, k) for s in (1, 2) for kind in ("angle", "phase") for k in (1, 2, 4, 8)
        ]
        longest = max_gates(self.soccfg, gate) / GATES_PER_CLIFFORD / 1.3
        lengths = [m for m in (1, 8, 32, 128, 512) if m < longest]
        fit, bench = self._train_round("trains 2", gate, trains, others, lengths=lengths)
        if max(np.abs(fit["eps"][0]), np.abs(fit["zeta"][0])) > 0.3:
            raise TuneupFailed("the correction from the first round did not work: the errors are "
                               f"{fit['eps'][0]:+.2f} and {fit['zeta'][0]:+.2f} rad")  # fmt: skip
        mid, up, down = np.array([fit["eps"], fit["zeta"]]).T
        self.slope = (up - down) / (2 * delta)
        self.bend = (up + down - 2 * mid) / (2 * delta**2)
        gate = after_trains = self._correct(gate, fit)
        self.gate = gate
        self.gate_err["freq_mhz"] = abs(fit["phi_err"] / (2 * np.pi * self._slot_us(gate)))
        if not bench["ok"]:
            raise TuneupFailed("random circuits do not return to the state they should end in")

        # 3. all pulse parameters together, on what random circuits lose
        # loss per pulse of the corrected gate, to start with
        lost = LOSS @ (fit["eps"][0] ** 2, fit["zeta"][0] ** 2)
        per_pulse = max(2 * bench["error"] - lost, bench["error"] / 2)
        spans = np.array([0.0, 0.0, 0.4])
        widest = 2 * spans[2]
        converged = False
        for r in range(int(self.cfg["tune_rounds"])):
            m = int(np.clip(TARGET_LOSS / per_pulse / GATES_PER_CLIFFORD, 4, longest))
            spans[:2] = np.sqrt(SPAN_LOSS / (m * GATES_PER_CLIFFORD) / LOSS)
            fit, pulses = self._surface_round(f"surface {r + 1}", gate, spans, m)
            loss, loss_err, drop, drop_err = (
                fit[k] / pulses for k in ("center", "center_err", "drop", "drop_err")
            )
            if fit["center"] > 1.2:  # nothing left to compare: shorter circuits
                per_pulse *= 4
                continue
            self._history[-1].update(error=loss / 2, error_err=loss_err / 2)
            gate = self._moved(gate, fit["step"] * spans)
            # what trains of the new center should measure, if nothing drifts
            self._expected = self._history[-1], fit["step"] * spans
            self.slope = self.slope + 2 * self.bend * (fit["step"] * spans)[2]  # at the new center
            self._set_errors(gate, fit, spans)
            print(f"[gate_tuneup] surface {r + 1}: {m} Cliffords, error {loss / 2:.2e}"
                  f"({loss_err / 2:.1e}) per gate, better by {drop / 2:.1e}({drop_err / 2:.1e}) at "
                  f"{np.round(fit['step'], 2)}({np.round(fit['step_err'], 2)}) spans")  # fmt: skip
            # done: the step gained little, and drag could not gain more than that either
            left = max(drop + drop_err, fit["left"][2] / pulses)
            converged = left < DONE * loss
            if converged:
                break
            per_pulse = max(loss - drop, loss / 4)
            # the next span of drag: the step that adds SPAN_LOSS, once that is known
            grow = 1.25
            if fit["resolved"][2]:
                grow = np.clip(np.sqrt(SPAN_LOSS / fit["curvature"][2]), 0.5, grow)
            spans[2] = min(spans[2] * grow, widest)
        self.gate = gate
        candidates = {"start": self.start, "trains": after_trains, "tuned": gate}
        self._check(candidates, per_pulse, converged)

    def _set_errors(self, gate, fit, spans):
        """Standard errors of the parameters from the covariance of the last step."""
        to_knobs = np.eye(3)
        to_knobs[:2, 2] = -self.slope
        to_knobs = to_knobs * spans
        e = np.sqrt(np.diag(to_knobs @ fit["step_cov"] @ to_knobs.T))
        self.gate_err.update(
            gain=gate.gain * e[0] / fits.HALF_PI, vz_deg=np.degrees(e[1]), drag=e[2]
        )

    def _check(self, candidates, per_pulse, converged):
        """Benchmark the candidates with circuits the tuning never used, and decide."""
        longest = max_gates(self.soccfg, self.gate) / GATES_PER_CLIFFORD / 1.3
        top = min(longest, 2.0 / per_pulse / GATES_PER_CLIFFORD)
        lengths = np.unique(
            np.maximum(1, np.round(np.array([0, 0.1, 0.25, 0.5, 1.0]) * top))
        ).astype(int)
        circuits = paired_circuits(lengths, N_CHECK, CHECK_SEED)
        trains = trains_up_to(32)
        items = [(gate, names) for gate in candidates.values() for names in circuits]
        n = len(items)
        items += [
            (self.gate, names) for _, kind, k in trains for names in fits.train_names(kind, k)
        ]
        p, err = self._play("check", self.gate, items)
        for j, label in enumerate(candidates):
            rows = slice(j * len(circuits), (j + 1) * len(circuits))
            self.checks[label] = c = self._benchmark(p[rows], err[rows], lengths)
            print(
                f"[gate_tuneup] check: {label:6s} {c['error']:.3e} +- {c['error_err']:.1e} per gate"
            )
        fit = fits.fit_trains(trains, *self._pairs(p[n:], err[n:]))
        tuned = self.checks["tuned"]
        drifted = ", ".join(self._drift(fit, tuned))
        self._keep("check", self.gate, trains_eps=fit["eps"][0], trains_eps_err=fit["eps_err"][0],
                   trains_zeta=fit["zeta"][0], trains_zeta_err=fit["zeta_err"][0], trains_phi=fit["phi"],
                   trains_phi_err=fit["phi_err"], error=tuned["error"], error_err=tuned["error_err"])  # fmt: skip
        if not tuned["ok"]:
            raise TuneupFailed("the tuned gate fails the benchmark")
        self.status, used = "tuned", "tuned"
        if not converged:
            self.status = "not converged"
            self.reason = f"the parameters still moved after {self.cfg['tune_rounds']} rounds"
        if drifted:
            self.status, self.reason = "not converged", f"the check disagrees: {drifted}"

        def worse(than):
            """Tuned minus other error in units of its uncertainty, circuit by circuit."""
            other = self.checks[than]
            if not other["ok"]:
                return -np.inf
            spread = np.sqrt((N_CHECK - 1) * np.var(tuned["jackknife"] - other["jackknife"]))
            return (tuned["error"] - other["error"]) / spread

        moved = [abs(getattr(self.gate, k) - getattr(self.start, k)) / e
                 for k, e in self.gate_err.items() if e > 0]  # fmt: skip
        for label in ("trains", "start"):
            if worse(label) > 2:
                self.status, used = "not converged", label
                self.reason = f"the tuning made the gate worse: the setting '{label}' is returned"
                self.reason += f"; {drifted}" if drifted else ""
        if self.status == "tuned" and max(moved) < 2 and worse("start") > -2:
            self.status, used = "unchanged", "start"
            self.reason = (
                "neither the parameters nor the error changed by more than twice their errors"
            )
        self.gate = candidates[used]
        self.error, self.error_err = self.checks[used]["error"], self.checks[used]["error_err"]

    def _drift(self, fit, tuned):
        """What the check finds different from the rounds before it by more than 3 standard errors.

        Angle and phase error are compared with the last surface round, not with zero: a tail of the
        line shifts what trains read, and the optimum for random circuits is then beside their zero.
        """
        slot = 2 * np.pi * self._slot_us(self.gate)
        self.offset_mhz, self.offset_mhz_err = fit["phi"] / slot, fit["phi_err"] / slot
        print(f"[gate_tuneup] check: angle error {fit['eps'][0]:+.4f}({fit['eps_err'][0]:.4f}), phase error "
              f"{fit['zeta'][0]:+.4f}({fit['zeta_err'][0]:.4f}) rad per pulse, drive frequency off by "
              f"{self.offset_mhz:+.4f}({self.offset_mhz_err:.4f}) MHz, chi2 {fit['chi2']:.1f}")  # fmt: skip
        if not fit["ok"]:
            return [fit["reason"]]
        found = []
        err = np.hypot(self.offset_mhz_err, self.gate_err["freq_mhz"])
        if abs(self.offset_mhz) > 3 * err:
            found.append(f"the drive is {self.offset_mhz:+.3f} +- {err:.3f} MHz off the qubit")
        if self._expected is None:  # no surface round had a contrast to compare with
            return found
        last, step = self._expected
        for j, (key, name) in enumerate((("eps", "angle"), ("zeta", "phase"))):
            change = fit[key][0] - last[f"trains_{key}"] - step[j]
            err = np.hypot(fit[f"{key}_err"][0], last[f"trains_{key}_err"])
            if abs(change) > 3 * np.hypot(err, SMALL):
                found.append(
                    f"the {name} error of the pulse moved by {change:+.4f} +- {err:.4f} rad"
                )
        rise = tuned["error"] - last["error"]
        err = np.hypot(tuned["error_err"], last["error_err"])
        if rise > 3 * err:
            found.append(f"the error per gate is {rise:.1e} +- {err:.1e} above the last round")
        return found

    # record -----------------------------------------------------------------------------------
    def _keep(self, label, gate, **values):
        self._history.append({"label": label, "gate": gate, **values})

    def _record(self):
        """Everything as arrays and strings for the h5 file."""
        out = {"gate_json": json.dumps(asdict(self.gate)), "status": self.status,
               "reason": self.reason, "start_gate_json": json.dumps(asdict(self.start)),
               "slot_ns": 1e3 * self._slot_us(self.gate), "wall_s": self.wall_us * 1e-6,
               "check_offset_mhz": self.offset_mhz, "check_offset_mhz_err": self.offset_mhz_err}  # fmt: skip
        out["left_over"], out["left_over_err"] = left_over(self._carried)
        out.update({f"gate_{k}_err": v for k, v in self.gate_err.items()})
        for key in ("trains_eps", "trains_zeta", "trains_phi", "error"):
            for k in (key, key + "_err"):
                out["round_" + k] = np.array([h.get(k, np.nan) for h in self._history])
        for key in ("freq_mhz", "gain", "drag", "vz_deg"):
            out["round_" + key] = np.array([getattr(h["gate"], key) for h in self._history])
        out["round_label"] = np.array([h["label"] for h in self._history] or [""])
        for name, check in self.checks.items():
            out.update({f"check_{name}_{k}": v for k, v in check.items()})
        for i, raw in enumerate(self._plays):
            out.update({f"play{i}_{k}": v for k, v in raw.items()})
        return out

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        plt.close(figNum)
        fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), num=figNum, layout="constrained")
        label, x = d["round_label"], np.arange(len(d["round_label"]))
        if len(d["round_error"]):
            coherent = d["round_trains_eps"] ** 2 / 6 + d["round_trains_zeta"] ** 2 / 12
            left.semilogy(
                x,
                coherent,
                "s",
                color="tab:gray",
                mfc="none",
                label="angle and phase error (trains)",
            )
            left.errorbar(x, d["round_error"], d["round_error_err"], fmt="o", color="tab:blue",
                          label="random circuits")  # fmt: skip
            left.set_xticks(x, label, rotation=45, ha="right")
            left.legend(frameon=False)
        left.set_ylabel("Error per gate")
        for name, color in (("start", "tab:gray"), ("trains", "tab:orange"), ("tuned", "tab:blue")):
            if f"check_{name}_lengths" not in d:
                continue
            m, z = d[f"check_{name}_lengths"], d[f"check_{name}_contrast"]
            text = f"{name}: {d[f'check_{name}_error']:.2e} per gate"
            right.errorbar(m, z, d[f"check_{name}_contrast_err"], fmt="o", color=color, label=text)
            if f"check_{name}_fit" in d:
                r, B = d[f"check_{name}_fit"]
                t = np.linspace(m.min(), m.max(), 200)
                right.plot(t, B * np.abs(1 - 2 * r) ** t, "-", color=color)
            right.legend(frameon=False)
        right.set_xlabel("Cliffords")
        right.set_ylabel("Contrast")
        g = json.loads(d["gate_json"])
        fig.suptitle(f"{self.titlename}: {d['slot_ns']:.1f} ns, {d['status']}\n{g['freq_mhz']:.3f} MHz, "
                     f"gain {g['gain']}, drag {g['drag']:.3f}, "
                     f"phase {g['vz_deg']:.2f} deg", fontsize=9)  # fmt: skip
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    def save_data(self, data=None):
        print(f"Saving {self.fname}")
        super().save_data((self.data if data is None else data)["data"])


class EFCalibration(ExperimentClass):
    """1-2 transition: the EF tone swept in frequency after a pi pulse, then in gain.

    cfg: ge_gate (dict of a Gate, a calibrated pi/2 pulse; two of them make the pi pulse), ef_gate
    (dict of a Gate: length, first gain and guess of the frequency), ef_span_mhz, ef_points, shots.
    After acquire(): `ef` (Gate of the EF pi pulse, None if the calibration failed), `anharm_mhz`.
    f01 comes from trains with idles, played after the sweeps.
    """

    def _f01(self):
        """(qubit frequency, error) in MHz from trains of the pi/2 pulse and idles; NaN if they fail."""
        ge, trains = Gate(**self.cfg["ge_gate"]), trains_up_to(8)
        names = [[], ["X", "X"]] + [s for _, kind, k in trains for s in fits.train_names(kind, k)]
        iq, _ = play_sequences(self.soc, self.soccfg, self.cfg, [(ge, s) for s in names],
                               int(self.cfg["shots"]), passes=PASSES)  # fmt: skip
        readout = calibrate_readout(*iq[:2])
        if not readout.assign[0, 0] - readout.assign[0, 1] > 0.2:
            return np.nan, np.nan
        p, err = state_probabilities(np.array(iq[2:]), readout)
        fit = fits.fit_trains(trains, *GateTuneup._pairs(p, np.hypot(err, 1 / self.cfg["shots"])))
        if not fit["ok"]:
            return np.nan, np.nan
        turn = 2 * np.pi * ge.slot_cycles / self.soccfg["gens"][self.cfg["qubit_ch"]]["f_fabric"]
        return ge.freq_mhz - fit["phi"] / turn, fit["phi_err"] / turn

    def _sweep(self, gates):
        """Mean IQ after pi, EF pulse for each EF gate, with |0> and |1> of the same programs."""
        ge = Gate(**self.cfg["ge_gate"])
        sequences = [(ge, names) for names in ([], ["X", "X"], ["X", "X", "EF"])]
        iq = [np.array(play_sequences(self.soc, self.soccfg, self.cfg, sequences,
                                      int(self.cfg["shots"]), ef=g, seed=k)[0])
              for k, g in enumerate(gates)]  # fmt: skip
        return np.array(iq)  # (point, state, shot)

    def acquire(self, progress=False):
        cfg = self.cfg
        guess, f_ge = Gate(**cfg["ef_gate"]), cfg["ge_gate"]["freq_mhz"]
        self.ef, self.anharm_mhz = None, np.nan
        f = guess.freq_mhz + np.linspace(-1, 1, int(cfg["ef_points"])) * cfg["ef_span_mhz"]
        line_iq = self._sweep([replace(guess, freq_mhz=float(x)) for x in f])
        pulse_us = guess.gate_cycles / self.soccfg["gens"][cfg["qubit_ch"]]["f_fabric"]
        line = fits.fit_ef_line(f, line_iq[:, 2], pulse_us)
        d = {
            "f_mhz": f,
            "line_iq": line_iq,
            "ef_ok": False,
            "ef_reason": line["reason"],
            "ef_warning": "",
        }
        d.update({f"line_{k}": v for k, v in line.items() if k not in ("ok", "reason")})
        if line["ok"]:
            at = replace(guess, freq_mhz=line["f"])
            gains = np.unique(np.round(np.linspace(0, min(2.2 * guess.gain, GAIN_MAX), 21)))
            rabi_iq = self._sweep([replace(at, gain=int(g)) for g in gains])
            rabi = fits.fit_ef_rabi(gains, rabi_iq[:, 2], rabi_iq[:, 1])
            d.update(gains=gains, rabi_iq=rabi_iq, ef_ok=rabi["ok"], ef_reason=rabi["reason"])
            d["ef_warning"] = rabi["warning"]
            d.update(
                {f"rabi_{k}": v for k, v in rabi.items() if k not in ("ok", "reason", "warning")}
            )
            if rabi["ok"]:
                f01, f01_err = self._f01()
                d.update(f01_mhz=f01, f01_mhz_err=f01_err)
                self.anharm_mhz = line["f"] - (f01 if np.isfinite(f01) else f_ge)
                self.ef = replace(at, gain=round(rabi["gain"]))
                d["ef_json"] = json.dumps(asdict(self.ef))
        d["anharm_mhz"], d["anharm_mhz_err"] = self.anharm_mhz, np.nan
        if d["ef_ok"]:
            d["anharm_mhz_err"] = np.hypot(line["f_err"], f01_err)
            against = (
                f"+- {d['anharm_mhz_err']:.2f} MHz against f01 = {f01:.3f} +- {f01_err:.3f} MHz"
            )
            if not np.isfinite(f01):
                against = (
                    f"MHz against the given f01 = {f_ge:.3f} MHz, which was not measured: no error"
                )
            print(f"[ef_calibration] f12 = {line['f']:.3f} +- {line['f_err']:.3f} MHz, anharmonicity "
                  f"{self.anharm_mhz:.2f} {against}, pi gain {self.ef.gain} +- {rabi['gain_err']:.0f}, "
                  f"moves {100 * rabi['moved']:.0f} % of level 1")  # fmt: skip
            if d["ef_warning"]:
                print(f"[ef_calibration] WARNING: {d['ef_warning']}")
        else:
            print(f"[ef_calibration] failed: {d['ef_reason']}")
        self.data = {"config": cfg, "data": d}
        return self.data

    def display(self, data=None, plotDisp=False, figNum=1, **kwargs):
        d = (self.data if data is None else data)["data"]
        plt.close(figNum)
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), num=figNum, layout="constrained")
        sweeps = [
            (axes[0], d["f_mhz"], d["line_iq"], d["line_a"], d["line_b"], "EF frequency (MHz)")
        ]
        if "gains" in d:
            sweeps.append((axes[1], d["gains"], d["rabi_iq"], d["rabi_a"], d["rabi_b"],
                           "EF gain (DAC units)"))  # fmt: skip
        for ax, x, iq, a, b, name in sweeps:
            # along the fitted displacement: 0 without the pulse, 1 at the full signal
            ax.plot(x, ((iq[:, 2].mean(1) - a) / b).real, "o", color="tab:blue")
            ax.set_xlabel(name)
            ax.set_ylabel("Signal / fitted amplitude")
        t = np.linspace(d["f_mhz"].min(), d["f_mhz"].max(), 300)
        style = "-" if d["line_signal"] >= 6 else "--"
        axes[0].plot(
            t, np.exp(-(((t - d["line_f"]) / d["line_width"]) ** 2) / 2), style, color="black"
        )
        if "gains" in d:
            t = np.linspace(0, d["gains"].max(), 300)
            axes[1].plot(t, np.sin(fits.HALF_PI * t / d["rabi_gain"]) ** 2,
                         "-" if d["ef_ok"] else "--", color="black")  # fmt: skip
        text = (
            f"anharmonicity {d['anharm_mhz']:.2f} MHz"
            if d["ef_ok"]
            else f"failed: {d['ef_reason']}"
        )
        fig.suptitle(f"{self.titlename}: {text}", fontsize=9)
        fig.savefig(self.iname)
        if plotDisp:
            plt.show(block=True)
        plt.close(fig)

    def save_data(self, data=None):
        print(f"Saving {self.fname}")
        super().save_data((self.data if data is None else data)["data"])
