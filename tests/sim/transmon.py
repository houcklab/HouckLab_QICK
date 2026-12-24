"""A simulated transmon that is driven by the emulated timeline (plain numpy).

`Transmon(...)` is a device for `tests.sim.device.SimSoc`. It gets the pulses the program would
play (time, register frequency and phase, gain, envelope samples) and evolves the density matrix of
the lowest levels in the frame rotating at its own 0-1 frequency:

    H / h = sum_j E_j |j><j| + (rabi_mhz / 2) (w a + w* a+),   field = Re[w exp(i 2 pi f t)]

with w piecewise constant on the DAC samples, plus relaxation and heating down and up the ladder and
white dephasing. The generators are phase coherent: a pulse at frequency f played at time t has the
phase 2 pi f t + phase register. Every distinct pulse becomes one superoperator, kept for the life
of the device, so thousands of gates cost one small matrix product each.

After each program run the exact populations at every readout are in `last_populations`.
`gate_errors` gives the simulator's own error of a set of gate words, the number a benchmark has to
return; the split into leakage, incoherent and coherent error follows gates1q.metrics
(next-qubit/gates-1q, commit dfbb6b2).
"""

import numpy as np
from scipy.linalg import expm

from qicklab.experiments.gate_sequence import PULSE_PHASE_DEG, GateSequenceProgram
from tests.sim.device import SimSoc

TWO_PI = 2 * np.pi


def _chain(m):
    """Product m[-1] @ ... @ m[0] along the first axis (or axis -3 of a stack), pairwise."""
    while m.shape[-3] > 1:
        if m.shape[-3] % 2:
            last = m[..., -1:, :, :]
            m = m[..., 1:-1:2, :, :] @ m[..., 0:-1:2, :, :]
            m = np.concatenate([m, last], axis=-3)
        else:
            m = m[..., 1::2, :, :] @ m[..., 0::2, :, :]
    return m[..., 0, :, :]


class Transmon:
    """f_ge, anharm (f_12 - f_01) [MHz]; rabi_mhz: 0-1 Rabi frequency at full gain and envelope 1.

    t1_us: total 0-1 T1 (up plus down), or one value per transition (0-1, 1-2, ...); a single value
    is scaled as 1/j. p_th: ratio of the up to the down rate, the same for every transition.
    tphi_us: white dephasing, coherence (j, k) decays with (j - k)^2 / tphi. detuning_sigma_mhz:
    Gaussian detuning that is constant in a shot and new in every shot. tail = (tau_us, area): the
    line adds area / tau * exp(-t / tau) to its impulse response, relative to the carrier.
    compression: relative loss of amplitude at full scale, growing with the power. clouds: IQ of
    levels 0, 1, 2 (levels above 2 read as the last); noise: Gaussian width per quadrature.
    reset: every sequence starts from the thermal state, as if relax_delay were infinite.
    """

    def __init__(
        self,
        f_ge=2600.0,
        anharm=-200.0,
        levels=4,
        rabi_mhz=100.0,
        t1_us=np.inf,
        tphi_us=np.inf,
        p_th=0.0,
        detuning_sigma_mhz=0.0,
        tail=None,
        compression=0.0,
        clouds=(-1.0 + 0.0j, 1.0 + 0.0j, 0.5 + 2.0j),
        noise=0.3,
        reset=False,
        qubit_gen=1,
        fs=6881.28,
        per_cycle=16,
    ):
        self.f_ge, self.anharm, self.n, self.rabi_mhz = f_ge, anharm, levels, rabi_mhz
        self.qubit_gen, self.fs, self.per_cycle, self.dt = qubit_gen, fs, per_cycle, 1.0 / fs
        self.tail, self.compression = tail, compression
        self.reset = reset
        self.clouds, self.noise = np.asarray(clouds, dtype=complex), noise
        j = np.arange(levels)
        self.levels = j
        self.energy = anharm * j * (j - 1) / 2
        self.a = np.diag(np.sqrt(j[1:]), 1)
        t1 = t1_us / j[1:] if np.ndim(t1_us) == 0 else np.asarray(t1_us, float)[: levels - 1]
        down = 1.0 / t1 / (1 + p_th)
        rate = np.zeros((levels, levels))  # rate[k, j]: jumps j -> k
        rate[j[:-1], j[1:]], rate[j[1:], j[:-1]] = down, p_th * down
        self.D = self._dissipator(rate, 0.0 if np.isinf(tphi_us) else 1.0 / tphi_us)
        if detuning_sigma_mhz:
            x, w = np.polynomial.hermite_e.hermegauss(7)
            self.nodes = list(zip(x * detuning_sigma_mhz, w / w.sum(), strict=True))
        else:
            self.nodes = [(0.0, 1.0)]
        self._cache, self._idle, self._half = {}, {}, {}
        thermal = p_th ** j.astype(float)
        self.thermal = np.diag(thermal / thermal.sum()).astype(complex).ravel()
        self.last_populations = []

    # evolution --------------------------------------------------------------------------------
    @staticmethod
    def _dissipator(rate, gamma_phi):
        """Generator on the row-stacked density matrix (as gates1q.evolve.dissipator)."""
        n, out = len(rate), rate.sum(0)
        D = np.zeros((n * n, n * n))
        for j in range(n):
            for k in range(n):
                D[j * n + k, j * n + k] -= 0.5 * (out[j] + out[k]) + gamma_phi * (j - k) ** 2
                if j != k:
                    D[k * n + k, j * n + j] += rate[k, j]
        return D

    def _idle_op(self, dt_us, delta):
        key = (round(dt_us, 9), delta)
        if key not in self._idle:
            e = self.energy + delta * self.levels
            phase = np.exp(-1j * TWO_PI * np.subtract.outer(e, e).ravel() * dt_us)
            self._idle[key] = phase[:, None] * expm(self.D * dt_us)
        return self._idle[key]

    def unitaries(self, w, offset_mhz=0.0, delta=0.0, per_slice=None):
        """Propagators of the drive samples w (1 = full scale) at f_ge + offset_mhz, one per slice of
        per_slice samples (default: one for all), in the frame rotating at f_ge."""
        w = np.asarray(w) * np.exp(1j * TWO_PI * offset_mhz * (np.arange(len(w)) + 0.5) * self.dt)
        H = 0.5 * self.rabi_mhz * w[:, None, None] * self.a
        H = H + np.conj(np.swapaxes(H, 1, 2)) + np.diag(self.energy + delta * self.levels)
        e, V = np.linalg.eigh(H)
        U = (V * np.exp(-1j * TWO_PI * e * self.dt)[:, None, :]) @ np.conj(np.swapaxes(V, 1, 2))
        m = per_slice or len(w)
        return _chain(U.reshape(-1, m, self.n, self.n))

    def _pulse_op(self, w, offset_mhz, delta):
        """Superoperator of the samples w; the dissipator acts symmetrically around each cycle."""
        U = self.unitaries(w, offset_mhz, delta, self.per_cycle)
        S = np.einsum("sij,skl->sikjl", U, U.conj()).reshape(len(U), self.n**2, self.n**2)
        t = self.per_cycle * self.dt
        if t not in self._half:
            self._half[t] = expm(self.D * t / 2)
        return _chain(self._half[t] @ S @ self._half[t])

    def _wave(self, p, n_extra, c0):
        """Samples of one pulse after the line, followed by n_extra samples of tail; tail at the end."""
        x = p.envelope * (p.gain / 2**15)
        x = x / (1 + self.compression * np.abs(x) ** 2)
        if self.tail is None:
            return x, 0.0
        tau, area = self.tail
        x = np.concatenate([x, np.zeros(n_extra)])
        d = np.exp(-self.dt / tau)
        decay = d ** np.arange(len(x) + 1)
        z = decay * (c0 + np.concatenate([[0], np.cumsum(x / decay[1:])]) * area * (1 - d))
        return x + (z[:-1] + z[1:]) / 2, z[-1]

    def _propagate(self, v, pulses, t0, t1, delta):
        """Evolve v (vectors in columns) from t0 to t1 [us] through the qubit pulses given."""
        t, c, names = t0, 0.0, {}
        for k, p in enumerate(pulses):
            if p.envelope is None:
                raise ValueError("this transmon takes envelope pulses only")
            if p.t_us > t + 1e-7:
                v = self._idle_op(p.t_us - t, delta) @ v
            offset = (p.freq_mhz - self.f_ge + self.fs / 2) % self.fs - self.fs / 2
            theta = TWO_PI * offset * p.t_us + np.deg2rad(p.phase_deg)
            extra = 0
            if self.tail is not None:
                next_t = pulses[k + 1].t_us if k + 1 < len(pulses) else t1
                gap = min(next_t - p.end_us, 10 * self.tail[0])
                extra = max(0, int(round(gap * self.fs / self.per_cycle))) * self.per_cycle
                if k and (p.freq_mhz != pulses[k - 1].freq_mhz or p.t_us > t + 1e-7):
                    c = 0.0  # another tone, or a gap of ten time constants
            c_rel = np.round(c * np.exp(-1j * np.deg2rad(p.phase_deg)), 7)
            if p.addr not in names:
                names[p.addr] = p.envelope.tobytes()
            key = (names[p.addr], p.gain, round(offset, 7), extra, c_rel, delta)
            if key not in self._cache:
                w, c_out = self._wave(p, extra, c_rel)
                self._cache[key] = (self._pulse_op(w, offset, delta), c_out)
            S, c_out = self._cache[key]
            z = np.exp(-1j * theta * self.levels)
            z = np.outer(z, z.conj()).ravel()[:, None]
            v = z * (S @ (z.conj() * v))
            c = c_out * np.exp(1j * np.deg2rad(p.phase_deg))
            t = p.end_us + extra * self.dt
        if t1 > t + 1e-7:
            v = self._idle_op(t1 - t, delta) @ v
        return v

    # device interface -------------------------------------------------------------------------
    def populations(self, block):
        """Level populations at every ADC trigger of a repetition, shape (readouts, levels)."""
        pulses = [p for p in block.pulses if p.gen == self.qubit_gen]
        out = 0
        diag = self.levels * (self.n + 1)
        for delta, weight in self.nodes:
            v = self.thermal[:, None]
            for _ in range(5):  # what one repetition leaves for the next
                start, t, p = v, 0.0, []
                for r in block.readouts:
                    v = self._propagate(
                        v, [q for q in pulses if t <= q.t_us < r.t_us], t, r.t_us, delta
                    )
                    kept = np.zeros_like(v)
                    kept[diag] = v[diag]  # the readout destroys the coherences
                    v, t = self.thermal[:, None] if self.reset else kept, r.t_us
                    p.append(kept[diag, 0].real)
                v = self._propagate(
                    v, [q for q in pulses if q.t_us >= t], t, block.period_us, delta
                )
                if np.abs(v - start)[diag].max() < 1e-6:
                    break
            out = out + weight * np.array(p)
        return out / out.sum(1, keepdims=True)

    def shots(self, block, rng):
        p = self.populations(block)
        self.last_populations.append(p)
        level = (rng.random((block.n, len(p), 1)) > np.cumsum(p, 1)[None, :, :-1]).sum(2)
        z = self.clouds[np.minimum(level, len(self.clouds) - 1)]
        return z + rng.normal(0, self.noise, (*z.shape, 2)) @ np.array([1, 1j])

    # the simulator's own errors ---------------------------------------------------------------
    def channel(self, pulses, t0, t1, freq_mhz=None, turn_deg=0.0, vz_deg=0.0):
        """Superoperator from t0 to t1 in the frame of a drive at freq_mhz (default f_ge) whose
        phase is zero at t0; turn_deg is the phase the program has added to later pulses by t1.
        With a phase vz_deg per pulse the frame lies half of it before and after each pulse."""
        w = TWO_PI * ((self.f_ge if freq_mhz is None else freq_mhz) - self.f_ge)
        S = self._propagate(np.eye(self.n**2, dtype=complex), pulses, t0, t1, 0.0)

        def frame(theta):
            z = np.exp(-1j * theta * self.levels)
            return np.outer(z, z.conj()).ravel()

        phase0 = (TWO_PI * (pulses[0].freq_mhz - self.f_ge) if pulses else w) * t0
        phase0 -= np.deg2rad(vz_deg) / 2
        z0, z1 = frame(phase0), frame(phase0 + w * (t1 - t0) + np.deg2rad(turn_deg))
        return z1.conj()[:, None] * S * z0[None, :]


# metrics of a superoperator (gates1q.metrics.channel_metrics) -----------------------------------
_PAULI = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def channel_metrics(S, target):
    """Average gate infidelity (leakage included), leakage and the unitarity-based incoherent part
    of a superoperator against a 2x2 unitary; coherent = total - leakage - incoherent."""
    n = int(round(np.sqrt(len(S))))
    S4 = S.reshape(n, n, n, n)[:2, :2, :2, :2]
    R = np.einsum("aki,ikjl,bjl->ab", _PAULI, S4, _PAULI).real / 2
    ideal = np.einsum("aij,jk,bkl,il->ab", _PAULI, target, _PAULI, target.conj()).real / 2
    leak = 1 - R[0, 0]
    total = 1 - (np.sum(ideal * R) / 2 + 1 - leak) / 3
    u = np.sum(R[1:, 1:] ** 2) / 3
    incoherent = (1 - np.sqrt(u)) / 2 - leak / 2
    return {
        "total": total,
        "leakage": leak,
        "incoherent": incoherent,
        "coherent": total - leak - incoherent,
    }


def ideal_unitary(names):
    """2x2 unitary of a list of pi/2 gate names; "X" turns about +x, "Y" about +y."""
    U = np.eye(2, dtype=complex)
    for name in names:
        if name != "I":
            phi = -np.deg2rad(
                PULSE_PHASE_DEG[name]
            )  # the field exp(+i 2 pi f t) turns the axis back
            nxy = np.cos(phi) * _PAULI[1] + np.sin(phi) * _PAULI[2]
            U = (np.eye(2) - 1j * nxy) / np.sqrt(2) @ U
    return U


class _Catch:
    """Keeps the emulated repetition instead of simulating it."""

    def shots(self, block, rng):
        self.block = block
        return np.zeros((block.n, len(block.readouts)), dtype=complex)


def gate_errors(device, cfg, gate, sequences):
    """channel_metrics of each sequence (list of gate names) as the compiled program plays it.

    Infidelities of single sequences, in a frame with half of vz_deg before and half after a pulse.
    RB measures the decay instead, which knows no frame: for errors that sit on one side of the
    pulse (a line tail) it can be lower, for the cases in the tests they agree within 2 %.
    """
    catch = _Catch()
    soc = SimSoc(catch)
    GateSequenceProgram(soc.soccfg, dict(cfg, shots=3), [(gate, s) for s in sequences]).acquire(soc)
    slot = gate.slot_cycles / soc.soccfg["gens"][cfg["qubit_ch"]]["f_fabric"]
    qubit = [p for p in catch.block.pulses if p.gen == cfg["qubit_ch"]]
    ends = [p.t_us for p in catch.block.pulses if p.gen == cfg["res_ch"]]
    out = []
    for names, t1 in zip(sequences, ends, strict=True):
        t0 = t1 - len(names) * slot
        played = [p for p in qubit if t0 - 1e-6 < p.t_us < t1 - 1e-6]
        turn = gate.vz_deg * sum(n != "I" for n in names)
        S = device.channel(played, t0, t1, gate.freq_mhz, turn, gate.vz_deg)
        out.append(channel_metrics(S, ideal_unitary(names)))
    return out
