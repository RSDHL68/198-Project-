"""Fourier sampling in the Jacobi factoring algorithm: exact small-instance simulation.

CS 198-148 (Quantum Algorithms DeCal, Fall 2026) final project code.

The algorithm studied is Algorithm 3.1 of Kahanamoku-Meyer, Ragavan, Vaikuntanathan and
Van Kirk, "The Jacobi Factoring Circuit" (arXiv:2412.12558), which builds on Li, Peng, Du
and Suter (Sci. Rep. 2, 260, 2012). For N = P^2 Q the circuit

    1. prepares a uniform superposition over x = 1, ..., M  (M = 2^ell),
    2. multiplies each branch by the phase j_N(x) = (x/N)   (Jacobi symbol),
    3. applies the QFT modulo M and measures y,
    4. classically turns y/M into a candidate denominator.

Here the register size ell is the variable under study. The phase oracle is applied
directly as a diagonal (we do not build the reversible Jacobi-symbol arithmetic), and the
QFT is computed exactly with an FFT. `qft_circuit_probabilities` cross-checks the FFT
against a gate-by-gate QFT circuit (H, controlled-phase and SWAP gates).

The known factors P and Q are used only to *score* outcomes, never to decide them.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, isqrt, log2, floor, ceil

import numpy as np


# ---------------------------------------------------------------------------
# Number theory
# ---------------------------------------------------------------------------

def jacobi(a: int, n: int) -> int:
    """Jacobi symbol (a/n) for odd n > 0, by the reciprocity-based binary algorithm."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n must be a positive odd integer")
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def legendre_by_euler(a: int, p: int) -> int:
    """Legendre symbol (a/p) for an odd prime p, by Euler's criterion (independent check)."""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    return all(n % d for d in range(2, isqrt(n) + 1))


# ---------------------------------------------------------------------------
# Instances and register sizes
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Instance:
    P: int
    Q: int

    def __post_init__(self):
        if not (is_prime(self.P) and is_prime(self.Q)) or self.P == self.Q or 2 in (self.P, self.Q):
            raise ValueError("P and Q must be distinct odd primes")

    @property
    def N(self) -> int:
        return self.P * self.P * self.Q


def paper_register_bits(B_max: int) -> int:
    """ell = floor(2 log2 B_max) + 1 (Algorithm 3.1), i.e. the smallest ell with 2^ell > B_max^2."""
    return (B_max * B_max).bit_length()


def window_register_bits(Q: int) -> int:
    """Smallest ell with 2^ell >= 2 Q^2: the continued-fraction window then holds the two
    grid points nearest each k/Q (same argument as the lecture's T >= 2N^2 for Shor)."""
    return ceil(log2(2 * Q * Q))


def shor_register_bits(N: int) -> int:
    """Lecture 9, slide 12: T = 2^t >= 2 N^2 ancillas for order finding."""
    return ceil(log2(2 * N * N))


# ---------------------------------------------------------------------------
# State preparation and Fourier sampling
# ---------------------------------------------------------------------------

def phase_vector(N: int, M: int, zero_phase: int = 1) -> np.ndarray:
    """Return g[r] = j_N(x) for the register label r = x mod M, x = 1..M (label 0 is x = M).

    Inputs with gcd(x, N) > 1 have Jacobi symbol 0; Algorithm 3.1 allows any value there,
    and we use the fixed phase `zero_phase` (+1 by default) so the oracle stays unitary.
    """
    if zero_phase not in (1, -1):
        raise ValueError("zero_phase must be +1 or -1")
    g = np.empty(M, dtype=float)
    for x in range(1, M + 1):
        s = jacobi(x, N)
        g[x % M] = s if s else zero_phase
    return g


def ideal_vector(Q: int, M: int) -> np.ndarray:
    """The paper's idealised state (Lemma 3.3): amplitudes (x/Q) for x = 1..M, unnormalised."""
    g = np.empty(M, dtype=float)
    for x in range(1, M + 1):
        g[x % M] = legendre_by_euler(x, Q)
    return g


def output_distribution(g: np.ndarray) -> np.ndarray:
    """Exact measurement distribution after H^n, diagonal phases g, and QFT mod M.

    p_y = |sum_x g(x) exp(-2 pi i x y / M)|^2 / (M * ||g||^2). Because g is real,
    p_y = p_{M-y}, so the sign convention of the QFT does not change any probability.
    """
    M = len(g)
    norm2 = float(np.dot(g, g))
    a = np.fft.fft(g)
    p = (a.real ** 2 + a.imag ** 2) / (M * norm2)
    return p


def periodic_limit(N: int, period: int, zero_phase: int = 1, ideal_Q: int | None = None):
    """Large-register limit. For a phase function of period L (L = PQ here), as M -> infinity
    the outcome y/M concentrates on the fractions j/L with weight |c_j|^2, where c_j is the
    length-L DFT coefficient. Returns (j, weight) pairs; weights sum to 1."""
    L = period
    if ideal_Q is None:
        f = np.array([(jacobi(x, N) or zero_phase) for x in range(L)], dtype=float)
    else:
        f = np.array([legendre_by_euler(x, ideal_Q) for x in range(L)], dtype=float)
    c = np.fft.fft(f) / L
    w = (c.real ** 2 + c.imag ** 2) / (np.dot(f, f) / L)
    return [(j, float(w[j])) for j in range(L)]


# ---------------------------------------------------------------------------
# Classical post-processing (never looks at P or Q)
# ---------------------------------------------------------------------------

def continued_fraction(num: int, den: int) -> list[int]:
    terms = []
    while den:
        q, r = divmod(num, den)
        terms.append(q)
        num, den = den, r
    return terms


def convergents(num: int, den: int) -> list[Fraction]:
    """All convergents h_k/k_k of num/den, in order (Lecture 9, slides 13-14)."""
    out = []
    h_prev, h = 0, 1
    k_prev, k = 1, 0
    for a in continued_fraction(num, den):
        h_prev, h = h, a * h + h_prev
        k_prev, k = k, a * k + k_prev
        out.append(Fraction(h, k))
    return out


def decode_paper(y: int, M: int, N: int, B_max: int) -> int | None:
    """Rule A (Algorithm 3.1, step 5): the reduced fraction X1/X2 nearest to y/M with
    X2 <= B_max; output X2. Returns X2 (which may or may not divide N)."""
    return Fraction(y, M).limit_denominator(B_max).denominator


def decode_lecture(y: int, M: int, N: int) -> int | None:
    """Rule B (Lecture 9 style): scan the convergent denominators of y/M in order and return
    the first d with 1 < d < N and d | N. No bound on Q is needed. Returns None on failure."""
    for c in convergents(y, M):
        d = c.denominator
        if 1 < d < N and N % d == 0:
            return d
    return None


def score(p: np.ndarray, decode, inst: Instance) -> dict:
    """Sum the exact outcome probabilities by what the decoder returns."""
    N, P, Q = inst.N, inst.P, inst.Q
    M = len(p)
    by = {"Q": 0.0, "P": 0.0, "P2": 0.0, "PQ": 0.0, "nondivisor": 0.0, "none": 0.0}
    for y in range(M):
        d = decode(y, M)
        if d is None or d == 1:
            by["none"] += p[y]
        elif d == Q:
            by["Q"] += p[y]
        elif d == P:
            by["P"] += p[y]
        elif d == P * P:
            by["P2"] += p[y]
        elif d == P * Q:
            by["PQ"] += p[y]
        else:
            by["nondivisor"] += p[y]
    by["p_Q"] = by["Q"]
    by["p_factor"] = by["Q"] + by["P"] + by["P2"] + by["PQ"]
    by["total"] = float(p.sum())
    return by


def nearest_peak_mass(p: np.ndarray, Q: int) -> float:
    """Probability of the outcomes y_k = round(k M / Q), k = 1..Q-1 (the 'good' outcomes used in
    Shor-style and Lemma 3.4-style lower bounds). Distinct y_k are counted once."""
    M = len(p)
    ys = {int(np.floor(k * M / Q + 0.5)) % M for k in range(1, Q)}
    return float(sum(p[y] for y in ys))


def runs_for_confidence(p: float, target: float = 0.99) -> float:
    """Independent runs needed so that at least one succeeds with probability >= target."""
    if p <= 0:
        return float("inf")
    if p >= 1:
        return 1.0
    return ceil(np.log(1 - target) / np.log(1 - p))


# ---------------------------------------------------------------------------
# Gate-level cross-check: QFT built from H, controlled-phase and SWAP gates
# ---------------------------------------------------------------------------

def _apply_h(state: np.ndarray, q: int, n: int) -> np.ndarray:
    s = state.reshape([2] * n)
    axis = n - 1 - q  # qubit q is bit q of the label (little-endian)
    a0 = np.take(s, 0, axis=axis)
    a1 = np.take(s, 1, axis=axis)
    out = np.stack([(a0 + a1) / np.sqrt(2), (a0 - a1) / np.sqrt(2)], axis=axis)
    return out.reshape(-1)


def _apply_cphase(state: np.ndarray, c: int, t: int, theta: float) -> np.ndarray:
    idx = np.arange(len(state))
    mask = ((idx >> c) & 1) & ((idx >> t) & 1)
    return state * np.where(mask == 1, np.exp(1j * theta), 1.0)


def _apply_swap(state: np.ndarray, a: int, b: int) -> np.ndarray:
    idx = np.arange(len(state))
    ba, bb = (idx >> a) & 1, (idx >> b) & 1
    swapped = idx ^ ((ba ^ bb) << a) ^ ((ba ^ bb) << b)
    return state[swapped]


def qft_circuit_probabilities(g: np.ndarray, inverse: bool = True) -> np.ndarray:
    """Simulate H^n, the diagonal phase oracle g, then a QFT circuit (textbook construction,
    Nielsen & Chuang Fig. 5.1) gate by gate. Returns the measurement distribution."""
    M = len(g)
    n = M.bit_length() - 1
    if 1 << n != M:
        raise ValueError("register size must be a power of two")
    state = np.zeros(M, dtype=complex)
    state[0] = 1.0
    for q in range(n):
        state = _apply_h(state, q, n)
    state = state * g / np.sqrt(np.mean(g * g))  # oracle; rescale so zero-free and +/-1 cases match
    state = state / np.linalg.norm(state)
    sign = -1.0 if inverse else 1.0
    for j in reversed(range(n)):          # most significant qubit first
        state = _apply_h(state, j, n)
        for k in reversed(range(j)):
            state = _apply_cphase(state, k, j, sign * np.pi / 2 ** (j - k))
    for q in range(n // 2):
        state = _apply_swap(state, q, n - 1 - q)
    return np.abs(state) ** 2


# ---------------------------------------------------------------------------
# Convenience
# ---------------------------------------------------------------------------

INSTANCES = {45: Instance(P=3, Q=5), 175: Instance(P=5, Q=7)}
FOUR_OVER_PI2 = 4 / np.pi ** 2


def sample(p: np.ndarray, shots: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.choice(len(p), size=shots, p=p / p.sum())
