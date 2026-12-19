# Results notes for the report (not the report itself)

Project: **Fourier Sampling in the Jacobi Factoring Algorithm** (CS 198-148, Lecture 9: Shor's Algorithm).
These notes collect the definitions, numbers, explanations, figure captions and references you need
to write the 5–8 page report. Every number here comes from a script in this folder;
`results/summary_tables.md` has the full tables. Items marked **[check]** are my explanations,
supported by the numbers but not proved. Read them before you rely on them.

---

## 1. Question and what goes beyond Lecture 9

- **Question (from the approved proposal):** for N = P²Q, how does the size of the Fourier register
  (ℓ qubits, M = 2^ℓ) affect the probability that classical post-processing recovers Q?
- **Why it is open in the paper:** Algorithm 3.1 of Kahanamoku-Meyer et al. fixes
  ℓ = ⌊2 log₂ B_max⌋ + 1, so M > B_max², and proves an Ω(1) success probability for that choice only.
  It does not analyse other ℓ. Its Remark 2 suggests, without proof, that a shorter superposition
  (about B_max^(1+ε)) plus more runs might work, by analogy with Seifert (2001) and Ekerå–Håstad (2017).
- **Beyond the lecture:** Lecture 9 covers order finding, with the phase grid T = 2^t ≥ 2N²
  (slide 12) and continued fractions and convergents (slides 13–16). This project (i) studies a
  different factoring circuit whose hidden period is the factor Q itself, not an order; (ii) treats the
  register size as a variable instead of fixing it from the theory; (iii) compares the paper's
  bounded-denominator post-processing with the lecture's convergent scan.

## 2. Setup (what the code does)

- **Instances:** N = 45 = 3²·5 and N = 175 = 5²·7. Register sizes ℓ = 1…18.
- **State:** uniform superposition over x = 1…M (label x mod M, so x = M is label 0), phase
  j_N(x) = (x/N) (Jacobi symbol), then QFT mod M, then measure y.
  - Inputs with gcd(x, N) > 1 have (x/N) = 0. Algorithm 3.1 allows any value there; we use **phase +1**
    so the oracle is unitary. Fraction of such inputs → 1 − (1 − 1/P)(1 − 1/Q) = **0.467 (N=45)**,
    **0.314 (N=175)**.
  - **Ideal state** (paper's Lemma 3.3, ψ₁): amplitudes (x/Q), i.e. the gcd > 1 inputs removed.
    It isolates the register-size effect from the small-prime effect.
- **Hidden period:** for gcd(x, N) = 1, (x/N) = (x/P)²(x/Q) = (x/Q). So a function computable from N
  alone equals the Legendre symbol mod Q, which has period Q. Its Fourier transform over Z_Q is
  (k/Q)·τ with |τ| = √Q (Gauss sum), so the weight is spread equally over the frequencies k/Q,
  k = 1…Q−1. (Unit tests check the identity and |τ| = √Q.)
- **Simulation:** the phase oracle is applied directly as a diagonal (the reversible Jacobi-symbol
  arithmetic is not built). The QFT is computed exactly by FFT. Because the phases are real,
  p_y = p_{M−y}, so the QFT sign convention does not matter. No noise.
- **Post-processing (never uses P or Q):**
  - **Rule A (paper, Alg. 3.1 step 5):** nearest reduced fraction to y/M with denominator ≤ B_max;
    output the denominator. We take **B_max = Q** (tightest valid bound; an assumption).
  - **Rule B (Lecture 9 style, slides 13–15):** compute the convergents of y/M in order; output the
    first denominator d with 1 < d < N and d | N. Needs no bound on Q.
- **Metrics:** p_Q = P(output = Q) per run; p_factor = P(output is any nontrivial divisor of N).
  For N = P²Q, any of P, Q, P², PQ completes the factorisation (e.g. Q = N/P²).
  **Chance level:** the same rules applied to a uniformly random y.
- **Exact vs sampled:** all probabilities are exact sums over the full distribution. We also drew
  1000 seeded shots per case to mimic an experiment.

## 3. Register-size thresholds (Table T1)

| N | P | Q | bits of N | paper ℓ (M > Q²) | ℓ with M ≥ 2Q² | Shor t (2^t ≥ 2N², Lec. 9) |
|---|---|---|---|---|---|---|
| 45 | 3 | 5 | 6 | 5 | 6 | 12 |
| 175 | 5 | 7 | 8 | 6 | 7 | 16 |

- Why M > Q² suffices for the nearest grid point: |y/M − k/Q| ≤ 1/(2M) < 1/(2Q²), so k/Q is a
  convergent (Hardy–Wright Thm 184 / Nielsen–Chuang Thm 5.1, the same theorem as Lecture 9 slide 15).
  M ≥ 2Q² also covers the second-nearest grid point (|δ| ≤ 1/M), the same reasoning as the lecture's 2N².
- The Jacobi register scales with log Q, Shor's with log N: 5–6 vs 12 qubits (N=45), 6–7 vs 16
  (N=175). Shor also needs an n-bit work register. Lecture 9's T ≥ 2N² rule, applied here, would use
  2–3× more Fourier qubits than this algorithm needs.

## 4. Main results

### R1. Past the paper's ℓ, success levels off at a value set by the small primes, not by ℓ (Fig. 1)
- Rule A, actual state: **p_Q = 0.500 at ℓ = 5 → about 0.52 for ℓ ≥ 9 (N=45)**;
  **0.581 at ℓ = 6 → 0.666 for ℓ ≥ 13 (N=175)**.
- The ideal state goes to 1: 0.931 → 1.000 (N=45), 0.913 → 1.000 (N=175).
- Large-ℓ limits computed independently from the length-PQ DFT of the phase function:
  **0.5198 (N=45) and 0.6661 (N=175)**. The sweep converges to these to 4 decimals (Table T3).
- So beyond about ℓ_paper + 2, extra qubits buy almost nothing. The gap to 1 comes from the
  47% / 31% of inputs with gcd > 1. The paper avoids this with classical preprocessing (trial division up
  to n^c), which would factor these small N outright. That is why the project skips it.
- Outcome breakdown at the limit, rule A, N=45: output Q 0.520, output P 0.142, other denominator
  0.107, output 1 0.231.

### R2. At these sizes, chance is a strong baseline (Fig. 1, dashed)
- With B_max = Q, a uniformly random y gives output Q with probability **0.417 (N=45)** and
  **0.350 (N=175)** at large ℓ, because the fractions with denominator Q cover a big share of [0, 1).
- So the quantum part adds about +0.10 (N=45) and +0.32 (N=175) over chance at large ℓ, and only
  +0.06 at the paper's ℓ for N=45. Report this plainly; it is the main limitation of tiny instances.
- Below the paper's ℓ, N=45 even does better (0.75 at ℓ = 3), but chance there is 0.50. Treat it as a
  small-number effect, not a real gain.

### R3. The lecture's convergent scan oscillates with ℓ (Fig. 2, Table T4)
- Rule B p_Q does not converge. It repeats with period **4 for N=45** and **3 for N=175**:
  N=45 actual cycles 0.422, 0.408, 0.377, 0.390; ideal cycles 0.960, 0.833, 0.540, 0.667.
  N=175 actual cycles 0.618, 0.591, 0.497; ideal 0.987, 0.943, 0.793.
- The period equals the multiplicative order of 2 mod Q (ord₅(2) = 4, ord₇(2) = 3). The pattern
  follows 2^ℓ mod Q (Table T4).
- **Mechanism (verified on an example):** the rule returns the *first* convergent denominator dividing N.
  Whether y/M lands just below or just above k/Q changes the earlier convergents. N=45, ℓ=6, k=3:
  - y = 38 (below 3/5): convergents 0, 1, 1/2, **3/5**, 19/32 → returns 5 (= Q).
  - y = 39 (above 3/5): convergents 0, 1, 1/2, **2/3**, 3/5, … → returns 3 (= P) first.
  Which side the nearest grid point kM/Q falls on depends on kM mod Q, i.e. on 2^ℓ mod Q, hence the
  period ord_Q(2). **[check]** Rule A has no boundary at k/Q, so it converges.
- p_factor (any divisor) does converge: **0.782 (N=45), 0.901 (N=175)**, higher than rule A's
  0.662 / 0.797. If the goal is to factor N rather than recover Q specifically, the lecture's rule is better
  and needs no bound B_max.

### R4. With phase +1 on gcd > 1 inputs, residue and non-residue peaks differ when Q ≡ 1 (mod 4) (Fig. 3, Table T6)
- N=45 (Q = 5 ≡ 1 mod 4): mass near k/5 is **0.186 for k = 1, 4** (residues) but **0.027 for k = 2, 3**
  (non-residues); ideal state 0.250 each.
- N=175 (Q = 7 ≡ 3 mod 4): all six peaks equal, **0.104** each (ideal 0.166).
- The same split holds on six extra instances checked at ℓ = 14 (average residue vs non-residue peak mass):
  Q ≡ 1 mod 4: N = 117 (0.056 vs 0.018), 245 (0.307 vs 0.045), 153 (0.040 vs 0.015);
  Q ≡ 3 mod 4: N = 63, 275, 475 (equal: 0.073, 0.063, 0.035).
- **[check] Likely reason:** the +1 phase on multiples of Q adds a real, k-independent amplitude at every
  k/Q. The character contributes (k/Q)·τ̄. The Gauss sum τ is real (±√Q) for Q ≡ 1 mod 4 and purely
  imaginary for Q ≡ 3 mod 4 (Gauss; Ireland–Rosen Ch. 6). So the two parts interfere (sign set by (k/Q))
  in the first case and add in quadrature in the second. Rule A still succeeds on the weak peaks when they
  are sampled; they are just sampled less.

### R5. Shorter register plus more runs (paper's Remark 2), rule A (Table T5)
- Runs for 99% success × ℓ ("qubit-runs", Fourier register only): N=175 gives 56 (ℓ=4), 40 (5), **36 (6)**,
  **35 (7)**, 40 (8). The minimum is at the paper's ℓ or one above. Shrinking ℓ with this single-sample
  decoder does not help.
- N=45 looks cheaper at ℓ = 3–4, but that is the chance effect of R2.
- Remark 2 really needs multi-sample (simultaneous Diophantine approximation / lattice) post-processing,
  which was not implemented. It is a next step, not a test of the remark.

## 5. Verification (for the "Correctness" criterion)

- 42 unit tests pass (`python -m pytest -q`):
  - Jacobi symbol vs the definition via factorisation (odd n < 200, −20 ≤ a < 120).
  - Hidden character identity for 5 (P, Q) pairs.
  - |Gauss sum| = √Q for Q ≤ 23.
  - Register-size formulas.
  - Convergents, and rule A vs brute-force nearest fraction.
  - **FFT vs a gate-by-gate QFT circuit** (H, controlled-phase, SWAP) for ℓ = 1…10, both N, both QFT
    signs: max difference < 1e-12.
  - FFT vs direct summation.
  - Convergence to the period-PQ limit.
  - The decoders never take P or Q as input.
- **Independent cross-check:** this code reproduces the 191C project's published N=45 values
  (B_max = 5, M = 32: p_Q = 0.50044, p_factor = 0.63832; B_max = 8, M = 128: 0.40201, 0.54281) to 1e-12.
  The two codebases were written separately.
- 1000-shot runs: 72 cases, 95.8% within 1.96 standard errors of the exact value (max 2.46 SE), as
  expected for 95% intervals.
- All distributions sum to 1 within 5e-16.

## 6. Figure captions (suggested facts; reword as you like)

- **Fig. 1** (`figures/fig1_paper_rule_vs_register.pdf`): P(output = Q) per run vs Fourier register size ℓ
  for the paper's post-processing with B_max = Q. Shows the actual state (exact and 1000-shot with 95% CI),
  the ideal state with gcd > 1 inputs removed, and the chance level for a uniformly random y. Dotted lines
  mark the paper's ℓ and the lecture's Shor register t = ⌈log₂ 2N²⌉. The label gives the large-ℓ limit
  from the period-PQ spectrum.
- **Fig. 2** (`figures/fig2_lecture_rule_vs_register.pdf`): the same sweep for the Lecture 9 rule
  (first convergent denominator that divides N). P(output = Q) oscillates with period ord_Q(2);
  P(any divisor of N) converges.
- **Fig. 3** (`figures/fig3_distribution_N45_l6.pdf`): output distribution for N = 45, ℓ = 6 (M = 64).
  Top: ideal state, four equal peaks at kM/5. Bottom: actual state. The gcd > 1 inputs add a peak at y = 0
  and peaks near multiples of M/3 and M/15, and suppress the non-residue peaks k = 2, 3.

## 7. Worked example (results/worked_example.md)

N = 45, ℓ = 6, M = 64. Over x = 1…15, (x/45) = (x/5) whenever gcd(x, 45) = 1; 29 of 64 inputs have
gcd > 1. The most likely outcomes are y = 0 (0.220) and y = 13, 51 (0.157 each), near M/5 = 12.8 and
4M/5 = 51.2. Post-processing y = 38: 38/64 = [0; 1, 1, 2, 6], convergents 0, 1, 1/2, 3/5, 19/32. Rule A
gives 5, rule B gives 5, then P = √(45/5) = 3. Totals at ℓ = 6: rule A p_Q = 0.501, p_factor = 0.636;
rule B p_Q = 0.381, p_factor = 0.669.

## 8. Limitations, dead ends, next steps

- **Toy sizes:** for N = 45 and 175, trial division factors N instantly, and chance is a strong baseline
  (R2). Results show mechanisms, not advantage.
- **B_max = Q assumed for rule A:** a looser bound needs a larger ℓ and lowers chance success. Not swept.
- **Oracle not built:** phases applied directly. No gate counts for the Jacobi arithmetic, no noise
  model, exact QFT (the paper uses Coppersmith's approximate QFT).
- **Python/NumPy, not Qiskit Aer:** the approved proposal said simulator-only Python. The gate-level QFT
  check stands in for a circuit simulation.
- **Zero-symbol phase fixed at +1:** R4 shows the choice matters. Phase −1 is the obvious next variant.
- **Dead end:** the first "large-ℓ limit" for rule B assumed half of each peak's mass falls on each side of
  k/Q. That is wrong: the side is fixed by 2^ℓ mod Q, so p_Q has no limit (R3).
- **Next steps:** multi-sample lattice post-processing to test Remark 2; sweep B_max; larger Q to approach
  the asymptotic regime; a Qiskit Aer version with the reversible oracle.

## 9. References (checked)

The final report cites only 1, 2, 3, 4 and 9 (kept short on purpose); the others are background.

1. G. D. Kahanamoku-Meyer, S. Ragavan, V. Vaikuntanathan, K. Van Kirk, *The Jacobi Factoring Circuit:
   Quantum Factoring with Near-Linear Gates and Sublinear Space and Depth*, STOC 2025,
   doi:10.1145/3717823.3718273; arXiv:2412.12558 (v4). — Algorithm 3.1, Lemmas 3.3–3.4, Remarks 1–2.
2. J. Li, X. Peng, J. Du, D. Suter, *An Efficient Exact Quantum Algorithm for the Integer Square-free
   Decomposition Problem*, Scientific Reports 2, 260 (2012), doi:10.1038/srep00260. — Jacobi symbol in
   superposition + Gauss sums.
3. P. W. Shor, *Polynomial-Time Algorithms for Prime Factorization and Discrete Logarithms on a Quantum
   Computer*, SIAM J. Comput. 26(5), 1484–1509 (1997), doi:10.1137/S0097539795293172. — order finding,
   continued fractions.
4. M. A. Nielsen, I. L. Chuang, *Quantum Computation and Quantum Information*, 10th anniv. ed., Cambridge
   (2010), Thm 5.1 and §5.1 (QFT circuit). — continued-fraction theorem, QFT construction.
5. G. H. Hardy, E. M. Wright, *An Introduction to the Theory of Numbers*, Oxford, Thm 184. — convergent
   criterion |x − p/q| < 1/(2q²).
6. J.-P. Seifert, *Using Fewer Qubits in Shor's Factorization Algorithm via Simultaneous Diophantine
   Approximation*, CT-RSA 2001, LNCS 2020, Springer, pp. 319–327. — shorter registers (Remark 2 context).
7. M. Ekerå, J. Håstad, *Quantum Algorithms for Computing Short Discrete Logarithms and Factoring RSA
   Integers*, PQCrypto 2017, LNCS 10346, Springer, doi:10.1007/978-3-319-59879-6_20. — run/size trade-offs.
8. K. Ireland, M. Rosen, *A Classical Introduction to Modern Number Theory*, 2nd ed., Springer GTM 84
   (1990), Ch. 6. — Gauss sums, sign of τ (used in R4).
9. Lecture 9: Shor's Algorithm, CS 198-148 Quantum Algorithms DeCal, Fall 2026 (slides 12–16).
10. Optional related work: P. Mukhopadhyay, P. Rall, E. B. Marty, H. Krovi, *Improved quantum algorithm for
    factoring integers with Jacobi symbol*, arXiv:2612.06046 (Dec 2026). Claims about half the qubits and
    Toffolis, with LLL-based post-processing. Not used in the experiments.
