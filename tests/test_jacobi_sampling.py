"""Checks for jacobi_sampling.py. Run from the project folder with:  python -m pytest -q"""
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import jacobi_sampling as js  # noqa: E402

PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]


def jacobi_by_factoring(a, n):
    """Definition: product of Legendre symbols over the prime factorisation of n."""
    result, m, p = 1, n, 3
    while m > 1:
        while m % p == 0:
            result *= js.legendre_by_euler(a, p)
            m //= p
        p += 2
    return result


def test_jacobi_matches_definition():
    for n in range(1, 200, 2):
        for a in range(-20, 120):
            assert js.jacobi(a, n) == jacobi_by_factoring(a, n), (a, n)


@pytest.mark.parametrize("P,Q", [(3, 5), (5, 7), (3, 7), (7, 3), (5, 11)])
def test_hidden_character(P, Q):
    """For gcd(x, N) = 1, (x/N) = (x/Q): the public symbol hides a period-Q character."""
    N = P * P * Q
    for x in range(1, 4 * N):
        if gcd(x, N) == 1:
            assert js.jacobi(x, N) == js.legendre_by_euler(x, Q)
        else:
            assert js.jacobi(x, N) == 0


@pytest.mark.parametrize("Q", PRIMES)
def test_gauss_sum_magnitude(Q):
    """|sum_a (a/Q) e^{-2 pi i a k / Q}| = sqrt(Q) for Q not dividing k, and 0 for k = 0."""
    chi = np.array([js.legendre_by_euler(a, Q) for a in range(Q)], dtype=float)
    T = np.fft.fft(chi)
    assert abs(T[0]) < 1e-12
    assert np.allclose(np.abs(T[1:]), np.sqrt(Q))


def test_register_sizes():
    assert js.paper_register_bits(5) == 5 and js.paper_register_bits(7) == 6
    assert js.window_register_bits(5) == 6 and js.window_register_bits(7) == 7
    assert js.shor_register_bits(45) == 12 and js.shor_register_bits(175) == 16
    for B in range(1, 200):
        ell = js.paper_register_bits(B)
        assert 2 ** ell > B * B >= 2 ** (ell - 1)


def test_convergents_and_rules():
    # 13/32 = [0; 2, 2, 6]: convergents 0, 1/2, 2/5, 13/32
    assert js.continued_fraction(13, 32) == [0, 2, 2, 6]
    assert js.convergents(13, 32) == [Fraction(0), Fraction(1, 2), Fraction(2, 5), Fraction(13, 32)]
    assert js.decode_lecture(13, 32, 45) == 5
    assert js.decode_paper(13, 32, 45, 5) == 5
    assert js.decode_lecture(0, 32, 45) is None
    # limit_denominator agrees with brute-force nearest fraction (no ties for these M, B)
    for M in (16, 32, 64, 128):
        for B in (5, 7, 8):
            for y in range(M):
                best = min(((abs(Fraction(y, M) - Fraction(a, b)), b, a)
                            for b in range(1, B + 1) for a in range(0, b + 1) if gcd(a, b) == 1))
                assert js.decode_paper(y, M, 45, B) == Fraction(best[2], best[1]).denominator


@pytest.mark.parametrize("N", [45, 175])
@pytest.mark.parametrize("ell", range(1, 11))
def test_fft_matches_gate_level_qft(N, ell):
    M = 2 ** ell
    g = js.phase_vector(N, M)
    p_fft = js.output_distribution(g)
    p_circ = js.qft_circuit_probabilities(g, inverse=True)
    p_circ_fwd = js.qft_circuit_probabilities(g, inverse=False)
    assert abs(p_fft.sum() - 1) < 1e-12
    assert np.max(np.abs(p_fft - p_circ)) < 1e-12
    assert np.max(np.abs(p_fft - p_circ_fwd)) < 1e-12  # sign convention irrelevant (g real)


@pytest.mark.parametrize("N", [45, 175])
def test_fft_matches_direct_sum(N):
    M = 64
    g = js.phase_vector(N, M)
    x = np.arange(M)
    direct = np.array([abs(np.sum(g * np.exp(-2j * np.pi * x * y / M))) ** 2 for y in range(M)]) / M ** 2
    assert np.allclose(direct, js.output_distribution(g), atol=1e-13)


def test_cross_check_with_191C_reference_values():
    """Independent check against the 191C project's published numbers (results/math-example):
    N=45, zero phase +1, rule A with B_max=5 (M=32) and B_max=8 (M=128)."""
    inst = js.INSTANCES[45]
    for B, ell, pQ, pf in [(5, 5, 0.5004401378489878, 0.6383160342666171),
                           (8, 7, 0.40201235368709964, 0.5428148287783208)]:
        p = js.output_distribution(js.phase_vector(45, 2 ** ell))
        s = js.score(p, lambda y, M: js.decode_paper(y, M, 45, B), inst)
        assert abs(s["p_Q"] - pQ) < 1e-12
        assert abs(s["p_factor"] - pf) < 1e-12


@pytest.mark.parametrize("N", [45, 175])
def test_large_register_approaches_periodic_limit(N):
    """As M grows, the probability mass near each j/(PQ) approaches the period-PQ DFT weight."""
    inst = js.INSTANCES[N]
    L = inst.P * inst.Q
    limit = dict(js.periodic_limit(N, L))
    M = 2 ** 16
    p = js.output_distribution(js.phase_vector(N, M))
    y = np.arange(M)
    for j, w in limit.items():
        dist = np.abs(((y / M - j / L) + 0.5) % 1 - 0.5)
        mass = p[dist < 1 / (2 * L)].sum()
        assert abs(mass - w) < 0.01, (j, mass, w)


def test_postprocessing_never_uses_factors():
    """The decoders take only (y, M, N[, B_max]); scoring is the only place P, Q appear."""
    import inspect
    for f in (js.decode_paper, js.decode_lecture):
        params = set(inspect.signature(f).parameters)
        assert not params & {"P", "Q", "inst"}
