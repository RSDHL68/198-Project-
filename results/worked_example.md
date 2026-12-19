# Worked example: N = 45, ell = 6 (M = 64), zero phase +1

## 1. Phases over one period PQ = 15

| x | gcd(x,45) | (x/45) | (x/5) | phase j_N(x) |
|---|---|---|---|---|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 1 | -1 | -1 | -1 |
| 3 | 3 | 0 | -1 | 1 |
| 4 | 1 | 1 | 1 | 1 |
| 5 | 5 | 0 | 0 | 1 |
| 6 | 3 | 0 | 1 | 1 |
| 7 | 1 | -1 | -1 | -1 |
| 8 | 1 | -1 | -1 | -1 |
| 9 | 9 | 0 | 1 | 1 |
| 10 | 5 | 0 | 0 | 1 |
| 11 | 1 | 1 | 1 | 1 |
| 12 | 3 | 0 | -1 | 1 |
| 13 | 1 | -1 | -1 | -1 |
| 14 | 1 | 1 | 1 | 1 |
| 15 | 15 | 0 | 0 | 1 |

Inputs x = 1..64 with gcd(x, N) > 1: 29 of 64 (0.453).
On every coprime x the Jacobi symbol equals the Legendre symbol (x/5), which has period 5.

## 2. Most likely outcomes y (actual state)

| y | y/M | p_y (actual) | p_y (ideal) | nearest k/5 | rule A output | rule B output |
|---|---|---|---|---|---|---|
| 0 | 0.0000 | 0.2197 | 0.0000 | 0/5 | 1 | None |
| 51 | 0.7969 | 0.1573 | 0.2303 | 4/5 | 5 | 5 |
| 13 | 0.2031 | 0.1573 | 0.2303 | 1/5 | 5 | 5 |
| 30 | 0.4688 | 0.0495 | 0.0002 | 2/5 | 2 | 15 |
| 34 | 0.5312 | 0.0495 | 0.0002 | 3/5 | 2 | 15 |
| 43 | 0.6719 | 0.0455 | 0.0025 | 3/5 | 3 | 3 |
| 21 | 0.3281 | 0.0455 | 0.0025 | 2/5 | 3 | 3 |
| 9 | 0.1406 | 0.0256 | 0.0001 | 1/5 | 5 | None |
| 55 | 0.8594 | 0.0256 | 0.0001 | 4/5 | 5 | None |
| 22 | 0.3438 | 0.0147 | 0.0034 | 2/5 | 3 | 3 |
| 42 | 0.6562 | 0.0147 | 0.0034 | 3/5 | 3 | 3 |
| 56 | 0.8750 | 0.0143 | 0.0001 | 4/5 | 5 | None |

## 3. Post-processing one outcome

y = 38: y/M = 38/64 = 0.593750, 3/5 = 0.6
- continued fraction: [0, 1, 1, 2, 6]
- convergents: 0, 1, 1/2, 3/5, 19/32
- rule A (nearest fraction with denominator <= 5): denominator 5
- rule B (first convergent denominator dividing 45): 5

y = 39: y/M = 39/64 = 0.609375, 3/5 = 0.6
- continued fraction: [0, 1, 1, 1, 1, 3, 1, 2]
- convergents: 0, 1, 1/2, 2/3, 3/5, 11/18, 14/23, 39/64
- rule A (nearest fraction with denominator <= 5): denominator 5
- rule B (first convergent denominator dividing 45): 3

From d = 5: N / d = 9, sqrt = 3, so N = 3^2 * 5.
From d = 3 (rule B on y = 39): Q = N / 3^2 = 5. Either divisor completes the factorisation.

## 4. Totals at ell = 6

- rule A: P(recover Q) = 0.5011, P(any nontrivial divisor) = 0.6356
- rule B: P(recover Q) = 0.3813, P(any nontrivial divisor) = 0.6692
- total probability = 1.000000000000000
