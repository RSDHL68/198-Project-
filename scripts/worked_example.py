"""Worked example: N = 45 = 3^2 * 5 with an ell = 6 qubit Fourier register (M = 64).

Writes results/worked_example.md with every number used in the example, so the report can
quote it directly. Usage:  python scripts/worked_example.py
"""
import sys
from math import gcd, isqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import jacobi_sampling as js  # noqa: E402

N, P, Q, ELL = 45, 3, 5, 6
M = 2 ** ELL


def main():
    lines = [f"# Worked example: N = {N}, ell = {ELL} (M = {M}), zero phase +1", ""]
    lines += ["## 1. Phases over one period PQ = 15", "",
              "| x | gcd(x,45) | (x/45) | (x/5) | phase j_N(x) |", "|---|---|---|---|---|"]
    for x in range(1, P * Q + 1):
        s = js.jacobi(x, N)
        lines.append(f"| {x} | {gcd(x, N)} | {s} | {js.legendre_by_euler(x, Q)} | {s if s else 1} |")
    g = js.phase_vector(N, M)
    nonco = sum(1 for x in range(1, M + 1) if gcd(x, N) > 1)
    lines += ["", f"Inputs x = 1..{M} with gcd(x, N) > 1: {nonco} of {M} ({nonco / M:.3f}).",
              "On every coprime x the Jacobi symbol equals the Legendre symbol (x/5), which has period 5.", ""]

    p = js.output_distribution(g)
    ideal = js.output_distribution(js.ideal_vector(Q, M))
    order = np.argsort(-p)
    lines += ["## 2. Most likely outcomes y (actual state)", "",
              "| y | y/M | p_y (actual) | p_y (ideal) | nearest k/5 | rule A output | rule B output |",
              "|---|---|---|---|---|---|---|"]
    for y in order[:12]:
        k = round(y * Q / M)
        lines.append(f"| {y} | {y / M:.4f} | {p[y]:.4f} | {ideal[y]:.4f} | {k}/5 | "
                     f"{js.decode_paper(int(y), M, N, Q)} | {js.decode_lecture(int(y), M, N)} |")

    lines += ["", "## 3. Post-processing one outcome", ""]
    for y in (38, 39):
        cf = js.continued_fraction(y, M)
        conv = js.convergents(y, M)
        lines += [f"y = {y}: y/M = {y}/{M} = {y / M:.6f}, 3/5 = 0.6",
                  f"- continued fraction: {cf}",
                  f"- convergents: {', '.join(str(c) for c in conv)}",
                  f"- rule A (nearest fraction with denominator <= 5): denominator {js.decode_paper(y, M, N, Q)}",
                  f"- rule B (first convergent denominator dividing 45): {js.decode_lecture(y, M, N)}", ""]
    q = js.decode_paper(38, M, N, Q)
    lines += [f"From d = {q}: N / d = {N // q}, sqrt = {isqrt(N // q)}, so N = {isqrt(N // q)}^2 * {q}.",
              "From d = 3 (rule B on y = 39): Q = N / 3^2 = 5. Either divisor completes the factorisation.", ""]

    sA = js.score(p, lambda y, m: js.decode_paper(y, m, N, Q), js.INSTANCES[N])
    sB = js.score(p, lambda y, m: js.decode_lecture(y, m, N), js.INSTANCES[N])
    lines += ["## 4. Totals at ell = 6", "",
              f"- rule A: P(recover Q) = {sA['p_Q']:.4f}, P(any nontrivial divisor) = {sA['p_factor']:.4f}",
              f"- rule B: P(recover Q) = {sB['p_Q']:.4f}, P(any nontrivial divisor) = {sB['p_factor']:.4f}",
              f"- total probability = {p.sum():.15f}"]
    (ROOT / "results" / "worked_example.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
