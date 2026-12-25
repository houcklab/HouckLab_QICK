"""One-qubit randomized benchmarking: random Clifford circuits and the analysis of their shots.

Protocol and conventions of next-qubit/gates-1q (commit dfbb6b2, src/gates1q: cliffords.py,
protocols.py, metrics.py), written again in plain numpy. A sequence is a list of pi/2 pulses "X",
"-X", "Y", "-Y" and idles "I", one slot each; a Clifford has 53/24 of them. Errors are average gate
infidelities 1 - F, leakage included, per Clifford or per slot ("per gate").

  standard RB  half of the circuits end in |0>, half in |1>: the difference of the two decays as
               B p^m without an offset, r = (1 - p) / 2 + L1 / 2
  leakage RB   population outside {0, 1}: L1 (1 - q^m) / (1 - q) + b q^m, q = 1 - L1 - L2
               (Wood and Gambetta, PRA 97, 032306)
  purity RB    six tomography rotations after each random circuit; the squared length of the Bloch
               vector decays as u^m and only incoherent errors shrink it (Wallman et al., NJP 17, 113020)

`circuit_set` makes the sequences, `analyze_record` turns IQ shots into the error budget. Nothing
here knows how the sequences were played.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit

_SX, _SY = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]])


def _pi2(phi):
    return (np.eye(2) - 1j * (np.cos(phi) * _SX + np.sin(phi) * _SY)) / np.sqrt(2)


GATE_U = {"I": np.eye(2, dtype=complex), "X": _pi2(0), "-X": _pi2(np.pi),
          "Y": _pi2(np.pi / 2), "-Y": _pi2(-np.pi / 2)}  # fmt: skip

# in order of application (gates1q.cliffords, Table 9 of arXiv:2612.10217)
CLIFFORDS = [s.split() for s in (
    "I", "X", "-X", "Y", "-Y", "-X Y X", "-X -Y X", "Y X", "Y -X", "-Y X", "-Y -X", "-X -Y", "X -Y",
    "-X Y", "X Y", "X X -Y", "X X Y", "Y Y X", "Y Y -X", "X Y X", "-X Y -X", "X X", "Y Y", "Y Y X X",
)]  # fmt: skip
GATES_PER_CLIFFORD = float(np.mean([len(c) for c in CLIFFORDS]))  # 53 / 24


def unitary(names):
    U = np.eye(2, dtype=complex)
    for name in names:
        U = GATE_U[name] @ U
    return U


_U = np.array([unitary(c) for c in CLIFFORDS])


def clifford_index(U):
    """Index of the Clifford equal to U up to a phase."""
    s = np.abs(np.einsum("kij,ij->k", _U.conj(), U))
    if s.max() < 2 - 1e-6:
        raise ValueError("not a Clifford")
    return int(np.argmax(s))


MULT = np.array([[clifford_index(b @ a) for b in _U] for a in _U])  # MULT[a, b]: b after a
INV = np.array([clifford_index(U.conj().T) for U in _U])
_FLIP = clifford_index(unitary(["X", "X"]))

# rotations that bring +-x, +-y, +-z of the Bloch sphere to |0>
TOMOGRAPHY = {"Z": [], "-Z": ["X", "X"], "X": ["-Y"], "-X": ["Y"], "Y": ["X"], "-Y": ["-X"]}


@dataclass
class Circuits:
    """Gate sequences and what each is: number of random Cliffords m, target state (0 or 1; -1 for
    tomography), tomography axis (0..5, order of TOMOGRAPHY; -1 for standard RB), circuit number."""

    names: list
    m: np.ndarray
    target: np.ndarray
    axis: np.ndarray
    circuit: np.ndarray


def random_circuit(m, rng):
    """(gate names, Clifford index of the product) of m random Cliffords."""
    names, c = [], 0
    for k in rng.integers(24, size=m):
        names += CLIFFORDS[k]
        c = MULT[c, k]
    return names, c


def circuit_set(lengths, n_circuits, purity_lengths=(), n_purity=0, seed=0, paired=False):
    """Standard RB (n_circuits per length, every second one ending in |1>) and purity RB circuits.

    paired: a circuit ending in |0> and the next, ending in |1>, have the same random Cliffords and
    the same `circuit` number. Their coherent errors then cancel in P0(0) + P0(1), which is the
    only leakage signal when |2> is read like |1>.
    """
    if paired and n_circuits % 2:
        raise ValueError(f"an even number of circuits per length is needed, not {n_circuits}")
    rng = np.random.default_rng(seed)
    rows = []
    for m in lengths:
        for i in range(n_circuits):
            if not (paired and i % 2):
                names, c = random_circuit(int(m), rng)
            back = MULT[INV[c], _FLIP] if i % 2 else INV[c]
            rows.append((names + CLIFFORDS[back], m, i % 2, -1, i // 2 if paired else i))
    for m in purity_lengths:
        for i in range(n_purity):
            names, _ = random_circuit(int(m), rng)
            rows += [(names + turn, m, -1, k, i) for k, turn in enumerate(TOMOGRAPHY.values())]
    return Circuits([r[0] for r in rows], *(np.array(x, dtype=int) for x in list(zip(*rows))[1:]))


SHORT = (5, 15)  # Cliffords: a gate with an error of 1e-2 has lost its contrast after about 30


def choose_lengths(error_per_gate, longest, fractions=(0.0, 0.1, 0.25, 0.5, 0.75, 1.0), short=()):
    """Clifford lengths for an expected error: up to 1 / (error per Clifford), where the contrast
    has fallen to exp(-2), or up to `longest`. short: more lengths, for a gate worse than expected."""
    top = min(longest, 1 / (error_per_gate * GATES_PER_CLIFFORD))
    m = np.maximum(1, np.round(np.array(fractions) * top))
    return np.unique([*m, *(x for x in short if x < top)]).astype(int)


def coherence_limit(t_us, t1_us, t2_us):
    """Error of an idle of length t with total T1 and white-noise T2 (average infidelity)."""
    return (3 - np.exp(-t_us / t1_us) - 2 * np.exp(-t_us / t2_us)) / 6


# --- readout ---------------------------------------------------------------------------------


@dataclass
class Readout:
    """Discriminator from prepared states. `assign[a, k]` = P(read as a | prepared k); three rows
    when |2> is told from |1>, else row 0 is "read as 0" and row 1 "not 0"."""

    centers: np.ndarray
    whiten: np.ndarray
    assign: np.ndarray
    reads_two: bool
    note: str

    def frequencies(self, iq):
        """Fraction of the shots read as each state, along the last axis of iq."""
        return np.stack([(_nearest(iq, self) == a).mean(-1) for a in range(len(self.assign))], -1)


def _nearest(iq, r):
    iq = np.asarray(iq)
    z = np.stack([iq.real, iq.imag], -1) @ r.whiten
    c = np.stack([r.centers.real, r.centers.imag], -1) @ r.whiten
    # squared distances without a (shots, states, 2) temporary
    return np.argmin(np.stack([((z - ck) ** 2).sum(-1) for ck in c]), axis=0)


def calibrate_readout(iq0, iq1, iq2=None, contrast_two=0.5):
    """Readout from shots of the prepared states 0, 1 and, if given, 2 (nearest center in units of
    the noise). |2> counts as readable when P(read 2 | 2) is above P(read 2 | 0) and P(read 2 | 1) by
    more than contrast_two."""
    prepared = [np.ravel(z) for z in (iq0, iq1, iq2) if z is not None]
    centers = np.array([np.median(z.real) + 1j * np.median(z.imag) for z in prepared])
    cov = np.cov(prepared[0].real, prepared[0].imag)
    whiten = np.linalg.cholesky(np.linalg.inv(cov))

    def build(k, note):
        r = Readout(centers[:k], whiten, np.eye(k), k == 3, note)
        r.assign = np.array([r.frequencies(z) for z in prepared]).T
        return r

    if iq2 is None:
        return build(2, "no |2> reference")
    r = build(3, "0, 1 and 2 are told apart")
    like = int(np.argmax(r.assign[2, :2]))
    seen = r.assign[2, 2] - r.assign[2, like]
    if seen > contrast_two:
        return r
    return build(2, f"|2> is not told from |{like}> (contrast {seen:.2f}): 0 against not 0")


def state_probabilities(iq, readout):
    """(p, error) of the states along a new last axis, from shots along the last axis of iq.

    Corrected with the assignment matrix, so p may leave [0, 1] by its error. Three states when
    readout.reads_two, else two: |0> and "not |0>", correct as long as |2> is empty.
    """
    f = readout.frequencies(iq)
    k = len(readout.assign)
    inv = np.linalg.inv(readout.assign[:, :k])
    p = f @ inv.T
    return p, np.sqrt(np.maximum(f @ (inv.T**2) - p**2, 0) / max(np.shape(iq)[-1] - 1, 1))


def carried_over(iq, played, readout):
    """How much of the state a readout leaves is still there in the next shot: exp(-delay / T1).

    iq: shots of each sequence; played: their order, as play_sequences gives it. A sequence that starts
    in the other state ends in the opposite one, so the covariance of a shot with the shot before it is
    that fraction c, times the variance of the shot before, times what the sequence does to its initial
    state, which is its mean (+1 keeps it, -1 flips it). Returns sums for `left_over`; those of
    several rounds add up.
    """
    M, at = readout.assign, [0] * len(iq)
    sums = np.zeros(8)
    played = list(played)
    while played:
        shots, k = played[:2]
        rows, played = played[2 : 2 + k], played[2 + k :]
        z = np.array([_nearest(iq[i][at[i] : at[i] + shots], readout) == 0 for i in rows])
        z = (2 * z - M[0, 0] - M[0, 1]) / (M[0, 0] - M[0, 1])  # |0>: +1, |1>: -1 on average
        for i in rows:
            at[i] += shots
        mean = np.clip(z.mean(1), -1, 1)
        d, noise = z - z.mean(1, keepdims=True), z.var(1)
        # the shot before has the variance K - mean^2, K = 1 / (polarization of a prepared |0>)^2,
        # because all is read in units of the prepared states: weight K u - v
        u, v, n = mean[1:], mean[:-1] ** 2 * mean[1:], noise[:-1] * noise[1:] / shots
        c = (d[:-1] * d[1:]).mean(1)
        sums += [
            np.sum(x) for x in (u * c, v * c, u**2, u * v, v**2, n * u**2, n * u * v, n * v**2)
        ]
    return sums


def left_over(sums, p_thermal=0.025):
    """(c, its error) from the sums of `carried_over`, NaN if nothing was played.

    p_thermal: population of |1> in equilibrium. A wrong value of 0 or 5 % moves c by 10 %.
    """
    uc, vc, uu, uv, vv, nuu, nuv, nvv = sums
    if not uu > 0:
        return np.nan, np.nan
    c = 0.0
    for _ in range(50):  # a short delay also lowers the polarization of the prepared states
        K = ((1 - np.clip(c, 0, 0.8)) * (1 - 2 * p_thermal)) ** -2.0
        b = K**2 * uu - 2 * K * uv + vv
        c = c + 0.5 * ((K * uc - vc) / b - c)
    return float(c), float(np.sqrt(K**2 * nuu - 2 * K * nuv + nvv) / b)


# --- fits ------------------------------------------------------------------------------------


def _mean(y, var):
    """Mean over circuits and its error: the scatter, but not less than the shot noise."""
    scatter = np.var(y, ddof=1) if len(y) > 1 else 0.0
    return np.mean(y), np.sqrt(max(scatter, np.mean(var), 1e-16) / len(y))


def _contrast(sig, rows0, rows1):
    """Half the difference of the polarizations of circuits ending in 0 and in 1, averaged, with
    the squares of its shot noise and of its observed scatter over (pairs of) circuits."""
    (y0, v0), (y1, v1) = sig.polarization(rows0), sig.polarization(rows1)
    d, n = (y0 - y1) / 2, len(y0)
    return np.mean(d), np.mean(v0 + v1) / 4 / n, np.var(d, ddof=1) / n


def _fit(f, x, y, se, p0, lower=-np.inf, upper=np.inf):
    """(parameters, covariance, chi2 per degree of freedom), errors widened when chi2 > 1."""
    x_scale = np.maximum(np.abs(p0), 1e-7)
    p, cov = curve_fit(f, x, y, p0, se, True, bounds=(lower, upper), x_scale=x_scale, max_nfev=5000)
    chi2 = np.sum(((y - f(x, *p)) / se) ** 2) / max(1, len(y) - len(p))
    return p, cov * max(1.0, chi2), float(chi2)


def _contrast_errors(m, z, shot, seen, n_circuits):
    """Standard errors of the mean contrast z of n_circuits circuits per length m.

    The observed scatter of ten or twenty circuits is too uncertain to weight a fit, so one number
    is taken from all lengths: the share c of the decay rate that is coherent. A coherent error
    makes the Bloch vector walk at random on the sphere, <cos^2> = 1/3 + 2/3 <cos>^3, the rest
    only shrinks it. c is the maximum of the likelihood of the observed variances.
    """
    # the decay rate from the lengths before the contrast is lost: what is left later is scatter
    ok = np.logical_and.accumulate(z > 0.25 * z[0])
    ok[:2] = True
    left = np.maximum(z[ok], 0.05)
    slope = np.polyfit(m[ok], np.log(left), 1, w=left)
    k, B2 = max(-slope[0], 0.0), np.exp(2 * slope[1])
    c = np.linspace(0, 1, 101)[:, None]
    walk = np.exp(-c * k * m)
    scatter = B2 * np.exp(-2 * (1 - c) * k * m) * (1 / 3 + 2 / 3 * walk**3 - walk**2) / n_circuits
    expected = shot + np.maximum(scatter, 0)
    best = np.argmin(np.sum(np.log(expected) + seen / expected, axis=1))
    return np.sqrt(expected[best])


def _slope_guess(x, y):
    """Decay constant per step of a positive decay, from the point nearest to half."""
    k = max(1, int(np.argmin(np.abs(y / y[0] - 0.5))))
    return float(np.clip(-np.log(max(y[k] / y[0], 0.02)) / (x[k] - x[0]), 1e-7, 0.5))


def decay_model(m, r, B, spread=0.0):
    """B (1 - 2 r)^m, or its average over shots whose decay rates differ.

    spread: variance of the rate over the square of its mean, for a gamma distribution. A detuning that is
    normal from shot to shot has 2. r is the average error whatever the spread: the slope at m = 0."""
    if spread < 1e-6:
        return B * np.abs(1 - 2 * r) ** m
    return B * np.maximum(1 - spread * np.log1p(-2 * min(r, 0.49)) * m, 1e-9) ** (-1 / spread)


SPREAD_GAIN = 2.0  # chi2 that a spread of rates has to gain (Akaike)


def _fit_decay_model(m, y, se, r0, B_max):
    """decay_model with and without a spread: the plain one unless the other fits better, and then half the
    difference is added to its error, because a spread that does not show yet makes it read low.
    Returns (r, B, spread, error of r, chi2 per degree of freedom), and (r, error) of the plain fit."""
    p, cov, chi2 = _fit(lambda x, r, B: decay_model(x, r, B), m, y, se, [r0, y[0]],
                        [-0.1, 0], [0.49, B_max])  # fmt: skip
    plain = p[0], np.sqrt(cov[0, 0])
    best = (*p, 0.0, plain[1], chi2)
    if len(m) > 3 and p[0] > 0:
        try:
            q, cov, bent = _fit(decay_model, m, y, se, [1.3 * p[0], p[1], 1.0],
                                [0, 0, 0], [0.49, B_max, 20.0])  # fmt: skip
        except (RuntimeError, ValueError):
            return best, plain
        if chi2 * (len(m) - 2) - bent * (len(m) - 3) > SPREAD_GAIN:
            return (*q, np.sqrt(cov[0, 0]), bent), plain
        best = (*p, 0.0, np.hypot(plain[1], (q[0] - p[0]) / 2), chi2)
    return best, plain


def fit_contrast(m, z, se):
    """Decay of the contrast, see decay_model. Returns dict(r, r_err, B, spread, chi2), r per Clifford
    without leakage."""
    (r, B, spread, r_err, chi2), _ = _fit_decay_model(m, z, se, _slope_guess(m, z) / 2, 1.5)
    return {"r": r, "r_err": r_err, "B": B, "spread": spread, "chi2": chi2}


def leakage_model(m, l1, l2, b):
    s = l1 + l2
    q = (1 - s) ** m
    grown = l1 * np.where(abs(s) < 1e-12, m, -np.expm1(m * np.log1p(-s)) / (s if s else 1.0))
    return grown + b * q


def fit_leakage(m, p2, se, decay):
    """L1 and L2 per Clifford from the population p2 outside {0, 1}.

    The data rarely fix L2. As in gates1q.protocols.fit_leakage it gets a prior: decay of |2>
    alone, `decay` = (value, error) per Clifford, plus L1 (leakage that a pulse causes also returns
    by it) with a width that covers both. L1 may come out negative, so that its error is honest
    when there is no leakage.
    """
    guess = max((p2[-1] - p2[0]) / (m[-1] - m[0]), 1e-7)

    def f(x, l1, l2, b):
        prior = (l2 - decay[0] - abs(l1)) / np.hypot(decay[1], l1)
        return np.append(leakage_model(m, l1, l2, b), prior)

    p, cov, chi2 = _fit(
        f, m, np.append(p2, 0.0), np.append(se, 1.0), [guess, decay[0] + guess, max(p2[0], 1e-4)],
        [-0.1, 0, -1], [0.3, 0.6, 1],
    )  # fmt: skip
    share = np.clip((p[1] - decay[0]) / (2 * abs(p[0]) + 1e-12), 0, 1)
    share_err = min(0.5, np.hypot(np.sqrt(cov[1, 1]), decay[1]) / (2 * abs(p[0]) + 1e-12))
    return {"L1": p[0], "L1_err": np.sqrt(cov[0, 0]), "L2": p[1], "L2_err": np.sqrt(cov[1, 1]),
            "b": p[2], "chi2": chi2, "returned": float(share), "returned_err": float(share_err)}  # fmt: skip


def _outside_errors(m, p2, shot, seen, decay, n):
    """Standard errors of the mean population p2 outside {0, 1} of n (pairs of) circuits.

    Leakage by pulses adds with random phases, so p2 scatters between circuits in proportion to
    itself. One relative scatter is taken for all lengths: with the scatter of each length the
    lengths that came out low would get the largest weight, and L1 would be read low. The
    distribution of such speckle is exponential, and a few circuits mostly miss its tail: once a
    scatter shows, its variance is taken as at least 0.7 of the exponential one.
    """
    each = np.maximum(shot, seen)
    try:
        first = fit_leakage(m, p2, np.full(len(m), np.sqrt(np.mean(each))), decay)
    except (RuntimeError, ValueError):  # the fit that follows reports it
        return np.sqrt(each)
    grown = leakage_model(m, first["L1"], first["L2"], 0.0)
    spread = max(0.0, np.sum(seen - shot)) / max(np.sum(grown**2), 1e-12)
    if spread > 0 and first["L1"] > 0:
        spread = max(spread, 0.7 / n)
    return np.sqrt(shot + spread * grown**2)


def _upper95(value, err, shot_share):
    """One-sided 95 % limit of a leakage. The part of the error that is not shot noise grows with the
    leakage itself, so it is taken at the limit and not at the estimate."""
    t2, value = 1.645**2, max(value, 0.0)
    fixed = err**2 * shot_share
    relative = min((err**2 - fixed) / max(value, 1e-9) ** 2, 0.3)
    a = 1 - t2 * relative
    return (value + np.sqrt(value**2 - a * (value**2 - t2 * fixed))) / a


def fit_purity(m, purity, purity_norm, se, se_norm, leak):
    """Incoherent error per Clifford from the decay of the purity.

    Population that leaves {0, 1} shrinks the Bloch vector too. When it comes back without phase
    (heating) that loss, L1 / 2, is subtracted; when a pulse brings it back in phase, the purity
    divided by the squared population of {0, 1} is what does not decay. The two are weighted with
    the share `returned` of the leakage fit (gates1q.protocols.fit_purity). The purity of a mixture of
    two parities that turn apart levels off at one half, so the decay may have a spread (decay_model).
    """

    def shrink(y, s):
        k = y > 0.05 * y[0]
        return _fit_decay_model(2 * m[k], y[k], s[k], _slope_guess(m[k], y[k]) / 4, 2)

    (a, B, spread, a_err, chi2), plain = shrink(purity, se)
    curve = (a, B, spread)
    if leak is None:
        return {"r": a, "r_err": a_err, "curve": curve, "chi2": chi2, "one_rate": plain}
    (b, _, _, b_err, chi2_b), plain_b = shrink(purity_norm, se_norm)
    a, c, dc = a - leak["L1"] / 2, leak["returned"], leak["returned_err"]
    err = np.hypot((1 - c) * a_err + c * b_err, dc * (b - a))
    one_rate = [(1 - c) * x + c * y for x, y in zip(plain, plain_b, strict=True)]
    one_rate[0] -= (1 - c) * leak["L1"] / 2
    return {"r": (1 - c) * a + c * b, "r_err": err, "curve": curve, "chi2": max(chi2, chi2_b),
            "one_rate": one_rate}  # fmt: skip


def fit_decay(t, y, se):
    """y = A exp(-t / T): (T, error)."""
    p, cov, _ = _fit(
        lambda x, rate, A: A * np.exp(-x * rate),
        t,
        y,
        se,
        [_slope_guess(t, y), y[0]],
        [0, 0],
        np.inf,
    )
    return 1 / p[0], np.sqrt(cov[0, 0]) / p[0] ** 2


# --- the whole record ------------------------------------------------------------------------


class _Signals:
    """Linear estimates from the read-out frequencies f of each sequence, with their shot noise.

    polarization: P0 - P1 when |2> is readable, else 2 P0 up to an offset that drops out of every
    difference taken here. outside: population of |2| and above.
    """

    def __init__(self, f, shots, readout):
        self.f, self.n, self.readout = f, shots, readout
        M = readout.assign
        if readout.reads_two:
            inv = np.linalg.inv(M)
            self.weights = inv[0] - inv[1]
            self.weights_two = inv[2]
        else:
            self.weights = np.array([2.0, 0.0]) / (M[0, 0] - M[0, 1])
            self.both = M[0, 0] + M[0, 1]  # P(read 0) summed over a state and its flip
            self.two_known = M.shape[1] > 2  # else |2> is taken to be read like |1>
            self.blind = self.both - 2 * (M[0, 2] if self.two_known else M[0, 1])

    def _linear(self, w, rows):
        f = self.f[rows]
        y = f @ w
        # not below half a count: a frequency of exactly 0 or 1 has an error too
        return y, np.maximum(f @ w**2 - y**2, 0.5 * np.ptp(w) ** 2 / self.n) / max(self.n - 1, 1)

    def polarization(self, rows):
        return self._linear(self.weights, rows)

    def outside(self, plus, minus):
        """Population outside {0, 1} of each pair of the rows `plus`, `minus`, which hold a state and
        its flip, and its variance. Without a readable |2> only their sum tells it: P0 of both adds
        up to 1 minus the leakage."""
        if self.readout.reads_two:
            (a, va), (b, vb) = (self._linear(self.weights_two, k) for k in (plus, minus))
        else:
            w = np.array([-2.0, 0.0]) / self.blind
            (a, va), (b, vb) = (self._linear(w, k) for k in (plus, minus))
            a, b = a + self.both / self.blind, b + self.both / self.blind
        return (a + b) / 2, (va + vb) / 4


# relax_delay in T1. Below 5 the state left by the shot before shifts the result. By successive shots
# (left_over, exp(-delay / T1)) with some room for its error, or by the fitted T1
WARN_LEFT, REFUSE_LEFT = np.exp(-4.5), np.exp(-2.0)
WARN_T1, REFUSE_T1 = 5.0, 2.5


def analyze_record(
    iq, circuits, readout, slot_us, coherence=None, relax_us=None, left=(np.nan, np.nan)
):
    """Error budget of one gate setting.

    iq: complex (sequence, shot) in the order of `circuits` (a Circuits or an object with its
    arrays); readout: a Readout; slot_us: length of one gate slot; coherence: dict(t_us, iq_t1,
    iq_plus, iq_minus) of the T1 and echo sequences, or None; relax_us: wait between shots, checked
    against T1; left: what `left_over` gives. Returns a flat dict: numbers, arrays of the fitted
    points, `*_ok` flags, `notes` and
    `conditional`: what the errors assume about |2>, empty if nothing. What could not be determined
    is NaN.
    """
    f = readout.frequencies(iq)
    sig = _Signals(f, np.shape(iq)[1], readout)
    out = {"notes": [readout.note], "gates_per_clifford": GATES_PER_CLIFFORD}
    out.update({k: np.nan for name in ("error", "leakage", "incoherent", "coherent")
                for k in (f"{name}_per_gate", f"{name}_per_gate_err")})  # fmt: skip
    out.update(rb_ok=False, leakage_ok=False, purity_ok=False, coherence_ok=False)
    out.update({k: np.nan for k in ("t1_us", "t1_us_err", "t2e_us", "t2e_us_err")})
    out.update(coherence_limit_per_gate=np.nan, coherence_limit_per_gate_err=np.nan)
    out.update({k: np.nan for k in ("leakage_per_gate_upper95", "error_per_gate_low", "error_per_gate_high",
                                    "relax_over_t1", "heating_per_percent")}, conditional="")  # fmt: skip
    seen = readout.assign[0, 0] - readout.assign[0, 1]
    if not seen > 0.2:
        out["notes"] = f"no result: the prepared 0 and 1 are not told apart (contrast {seen:.2f})"
        return out
    n_gates, clifford_us = GATES_PER_CLIFFORD, GATES_PER_CLIFFORD * slot_us
    decay = (0.0, 0.05)  # per Clifford, |2> alone; almost no information without a T1
    if coherence is not None:
        try:
            _analyze_coherence(coherence, readout, slot_us, out)
            decay = (2 * clifford_us / out["t1_us"], clifford_us / out["t1_us"])
        except (RuntimeError, ValueError) as err:
            out["notes"].append(f"T1 / echo fit failed: {err}")

    m = np.asarray(circuits.m)
    target, axis = np.asarray(circuits.target), np.asarray(circuits.axis)
    # leakage and standard RB
    lengths = np.unique(m[axis < 0]).astype(float)
    points = []
    for x in lengths:
        rows = [np.flatnonzero((m == x) & (target == t) & (axis < 0)) for t in (0, 1)]
        (y, var), n = sig.outside(*rows), len(rows[0])
        points.append((*_contrast(sig, *rows), y.mean(), var.mean() / n, y.var(ddof=1) / n))
    z, shot, seen, p2, p2_shot, p2_seen = np.array(points).T
    different = len(np.unique(np.asarray(circuits.circuit)[axis < 0]))
    z_err = _contrast_errors(lengths, z, shot, seen, different)
    leak, two_known = None, readout.reads_two or sig.two_known
    if not readout.reads_two and abs(sig.blind) < 0.2:
        out["notes"].append("|2> is read as 0 and as 1 alike: no leakage number")
        p2_err = np.sqrt(np.maximum(p2_shot, p2_seen))
        two_known = False
    else:
        for _ in range(2):
            p2_err = _outside_errors(lengths, p2, p2_shot, p2_seen, decay, n)
            try:
                leak = fit_leakage(lengths, p2, p2_err, decay)
            except (RuntimeError, ValueError) as err:
                out["notes"].append(f"leakage fit failed: {err}")
                two_known = False
                break
            if two_known or leak["L1"] > -3 * leak["L1_err"]:
                break
            sig.blind, p2 = -sig.blind, -p2  # the pairs add up to more than 1: |2> is read as 0
    out.update(lengths=lengths, contrast=z, contrast_err=z_err, outside=p2, outside_err=p2_err)
    l1, l1_err = (leak["L1"], leak["L1_err"]) if leak else (0.0, 0.0)
    if two_known:
        shot_share = np.mean(p2_shot / p2_err**2)
        out.update(leakage_per_gate=l1 / n_gates, leakage_ok=True, leakage_per_gate_err=l1_err / n_gates,
                   leakage_per_gate_upper95=_upper95(l1, l1_err, shot_share) / n_gates,
                   leakage_fit=np.array([l1, leak["L2"], leak["b"]]), leakage_chi2=leak["chi2"])  # fmt: skip
        if not readout.reads_two and abs(readout.assign[0, 2] - readout.assign[0, 1]) < 0.2:
            out["conditional"] = (
                "right only if the 1-2 pulse works: its effect on the readout is not seen"
            )
    else:
        out["conditional"] = (
            "no leakage number: total, incoherent and coherent are right only if no more leaks than "
            "the sum of the pairs shows"
        )
    try:
        if not z[0] > max(0.1, 5 * z_err[0]):
            raise ValueError(f"the shortest circuits have a contrast of {z[0]:.2f}")
        rb = fit_contrast(lengths, z, z_err)
        # the shot noise of the difference and of the sum of the two targets is independent, but a
        # set of circuits that leaks more loses more contrast too: 1 / 2 for that, not 1 / 4
        r, r_err = rb["r"] + l1 / 2, np.hypot(rb["r_err"], l1_err / 2**0.5)
        out.update(error_per_clifford=r, error_per_clifford_err=r_err, error_per_gate=r / n_gates,
                   error_per_gate_err=r_err / n_gates, contrast_fit=np.array([rb["r"], rb["B"], rb["spread"]]),
                   contrast_chi2=rb["chi2"], rb_ok=bool(rb["r_err"] < 0.5 * rb["r"]))  # fmt: skip
        if not two_known:
            # leakage takes half of itself out of the contrast, so r holds at least L1 / 2; reading
            # |2> as a mixture of 0 and 1 can only hide a part of the leakage in the sum
            low = rb["r"] + max(l1, 0.0) / 2
            out.update(error_per_gate_low=low / n_gates,
                       error_per_gate_high=max(low, 2 * rb["r"]) / n_gates)  # fmt: skip
        if not out["rb_ok"]:
            out["notes"].append("the decay is not resolved: use longer circuits or more shots")
        elif rb["spread"] > 0:
            out["notes"].append(
                "the contrast flattens out: the error seems to differ from shot to shot (slow detuning, "
                "a drive on one of two parity lines); the total is its average over the shots"
            )
        if np.sum(z[1:] > 2 * z_err[1:]) < min(2, len(z) - 1):
            # what is left at long circuits is scatter, and a fit takes it for a slow decay
            out["rb_ok"] = False
            out["notes"].append(
                "no verdict on the total error, the contrast is gone after the shortest circuits: "
                "use shorter lengths"
            )
    except (RuntimeError, ValueError) as err:
        out["notes"].append(f"RB fit failed: {err}")

    # purity RB
    if np.any(axis >= 0):
        try:
            _analyze_purity(sig, circuits, leak, out)
        except (RuntimeError, ValueError, IndexError) as err:
            out["notes"].append(f"purity fit failed: {err}")
    if out["purity_ok"] and out["rb_ok"]:
        lost, lost_err = l1 / n_gates, l1_err / n_gates
        coherent = out["error_per_gate"] - lost - out["incoherent_per_gate"]
        err = np.sqrt(out["error_per_gate_err"] ** 2 + out["incoherent_per_gate_err"] ** 2
                      + lost_err**2 / 4)  # fmt: skip
        out.update(coherent_per_gate=coherent, coherent_per_gate_err=err)
    if out["coherence_ok"]:
        _compare_with_coherence(out, slot_us)
    if relax_us is not None:
        _check_relax_delay(out, relax_us, *left)
    out["notes"] = "; ".join(out["notes"])
    return out


def _check_relax_delay(out, relax_us, left, left_err):
    """Flags and notes for a delay that leaves too much of the state for the next shot.

    Successive shots decide (`left_over`). The fitted T1 does only without them: a short delay
    spoils that fit itself, by up to a factor of three.
    """
    ratio = out["relax_over_t1"] = relax_us / out["t1_us"] if out["coherence_ok"] else np.nan
    out.update(left_over=left, left_over_err=left_err)
    if np.isfinite(left):
        refuse, warn = left - 2 * left_err > REFUSE_LEFT, left - 2 * left_err > WARN_LEFT
        seen = f"{-np.log(left):.1f} T1" if left > 0 else ""
    else:
        refuse, seen = ratio < REFUSE_T1, f"{ratio:.1f} fitted T1"
        warn = ratio * (1 + 2 * out["t1_us_err"] / out["t1_us"]) < WARN_T1
        if np.isnan(ratio):
            out["notes"].append("relax_delay is not checked: neither T1 nor successive shots tell")
    if refuse:
        out.update(rb_ok=False, leakage_ok=False, purity_ok=False, coherence_ok=False)
        out["notes"].append(f"no verdict: relax_delay is {seen}, take 5 T1 or more")
    elif warn:
        out["notes"].append(f"relax_delay is only {seen}: total and limit are read high")


def _compare_with_coherence(out, slot_us):
    """What T1 and the echo say about the budget: incoherent error above their limit, and heating."""
    # a fit with one rate can only read low, so what it has above the limit is real
    least, least_err = out.get("incoherent_one_rate", (np.nan, np.nan))
    excess = out["incoherent_per_gate"] - out["coherence_limit_per_gate"]
    err = np.hypot(least_err, out["coherence_limit_per_gate_err"])
    # a pulse that is far off also spoils the echo, so nothing is said about it
    seen = least - out["coherence_limit_per_gate"] > 3 * err
    if out["coherent_per_gate"] < out["incoherent_per_gate"] and seen:
        out["notes"].append(
            f"incoherent error {excess:.1e} above the limit from T1 and echo: slow frequency noise that the "
            "echo removes, a parity splitting or heating. A better pulse does not remove these"
            + ("" if out["leakage_ok"] else "; it can also be leakage that is not seen here"))  # fmt: skip
    # thermal population p of |1> also drives 1-2, at the rate 2 p / T1, and half of the time is in |1>
    out["heating_per_percent"] = 0.01 * slot_us / out["t1_us"]


def _analyze_coherence(c, readout, slot_us, out):
    """T1 and echo time from the idle sequences played between the circuits."""
    t = np.asarray(c["t_us"], float)

    def signal(iq):
        return _Signals(readout.frequencies(iq), np.shape(iq)[1], readout).polarization(slice(None))

    # the polarization after a pi pulse against its value without one (index -1: the asymptote)
    (y1, v1), (plus, vp), (minus, vm) = (signal(c[k]) for k in ("iq_t1", "iq_plus", "iq_minus"))
    rest, rest_var = y1[-1], v1[-1]
    t1, t1_err = fit_decay(t, (rest - y1[:-1]) / 2, np.sqrt(v1[:-1] + rest_var) / 2)
    t2, t2_err = fit_decay(t, (plus - minus) / 2, np.sqrt(vp + vm) / 2)
    limit = coherence_limit(slot_us, t1, t2)
    grow = [coherence_limit(slot_us, t1 - t1_err, t2), coherence_limit(slot_us, t1, t2 - t2_err)]
    ok = bool(t1_err < 0.5 * t1 and t2_err < 0.5 * t2)
    out.update(t1_us=t1, t1_us_err=t1_err, t2e_us=t2, t2e_us_err=t2_err, coherence_ok=ok,
               coherence_limit_per_gate=limit,
               coherence_limit_per_gate_err=float(np.hypot(*(g - limit for g in grow))))  # fmt: skip
    if not ok:
        raise ValueError(f"T1 = {t1:.3g} +- {t1_err:.2g}, T2E = {t2:.3g} +- {t2_err:.2g} us")


def _analyze_purity(sig, circuits, leak, out):
    m, axis = np.asarray(circuits.m), np.asarray(circuits.axis)
    rows = np.array([np.flatnonzero(axis == k) for k in range(6)])  # (axis, circuit)
    x = m[rows[0]].astype(float)
    purity, outside, var = 0.0, 0.0, 0.0
    for k in (0, 2, 4):
        (a, va), (b, vb) = sig.polarization(rows[k]), sig.polarization(rows[k + 1])
        v = (va + vb) / 4
        d = (a - b) / 2
        purity = purity + d**2 - v  # the shot noise of d adds v to its square on average
        var = var + 4 * d**2 * v + 2 * v**2
        outside = outside + sig.outside(rows[k], rows[k + 1])[0] / 3
    lengths = np.unique(x)
    inside = np.array([1 - outside[x == L].mean() for L in lengths])  # a mean: one circuit is noisy
    y, se = np.array([_mean(purity[x == L], var[x == L]) for L in lengths]).T
    fit = fit_purity(lengths, y, y / inside**2, se, se / inside**2, leak)
    n = GATES_PER_CLIFFORD
    out.update(purity_lengths=lengths, purity=y, purity_err=se, purity_chi2=fit["chi2"],
               purity_fit=np.array(fit["curve"]), incoherent_per_gate=fit["r"] / n,
               incoherent_per_gate_err=fit["r_err"] / n, purity_ok=True,
               incoherent_one_rate=np.array(fit["one_rate"]) / n)  # fmt: skip
    if not (y[0] > 0.1 and fit["r_err"] < 0.5 * abs(fit["r"])):
        out["purity_ok"] = False
        out["notes"].append("the purity decay is not resolved")
