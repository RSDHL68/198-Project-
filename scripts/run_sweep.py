"""Register-size sweep for the Jacobi factoring circuit on N = 45 and N = 175.

Writes CSV files to results/:
  sweep.csv       exact success probabilities for every (N, ell, state, rule)
  limits.csv      large-register limits from the period-PQ spectrum
  sampled.csv     1000-shot simulated experiments (seeded) at every ell
  thresholds.csv  register sizes from the paper, the CF window and Shor (Lecture 9)

Usage (from the project folder):  python scripts/run_sweep.py
"""
import csv
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import jacobi_sampling as js  # noqa: E402

ELLS = range(1, 19)
SHOTS = 1000
SEED = 198
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)


def decoders(inst):
    N, Q = inst.N, inst.Q
    return {
        "A_paper_Bmax=Q": lambda y, M: js.decode_paper(y, M, N, Q),
        "B_lecture_convergents": lambda y, M: js.decode_lecture(y, M, N),
    }


def label_outcomes(decode, M, inst):
    """Category of each outcome y: 'Q', 'P', 'P2', 'PQ', 'nondivisor' or 'none'."""
    N, P, Q = inst.N, inst.P, inst.Q
    names = {Q: "Q", P: "P", P * P: "P2", P * Q: "PQ"}
    cats = np.empty(M, dtype=object)
    for y in range(M):
        d = decode(y, M)
        if d is None or d == 1:
            cats[y] = "none"
        else:
            cats[y] = names.get(d, "nondivisor")
    return cats


def summarise(p, cats):
    out = {c: float(p[cats == c].sum()) for c in ("Q", "P", "P2", "PQ", "nondivisor", "none")}
    out["p_Q"] = out["Q"]
    out["p_factor"] = out["Q"] + out["P"] + out["P2"] + out["PQ"]
    out["total"] = float(p.sum())
    return out


def limit_for_rule(inst, decode, ideal: bool):
    """Large-M limit: mass |c_j|^2 sits symmetrically just either side of j/L (L = PQ)."""
    L = inst.P * inst.Q
    weights = js.periodic_limit(inst.N, L, ideal_Q=inst.Q if ideal else None)
    big = 2 ** 40
    names = {inst.Q: "Q", inst.P: "P", inst.P ** 2: "P2", inst.P * inst.Q: "PQ"}
    tally = {"Q": 0.0, "P": 0.0, "P2": 0.0, "PQ": 0.0, "nondivisor": 0.0, "none": 0.0}
    for j, w in weights:
        for side in (+1, -1):
            num = (j * big + side) % (L * big)
            d = decode(num, L * big)
            key = "none" if d is None or d == 1 else names.get(d, "nondivisor")
            tally[key] += w / 2
    tally["p_Q"] = tally["Q"]
    tally["p_factor"] = tally["Q"] + tally["P"] + tally["P2"] + tally["PQ"]
    return tally


def main():
    sweep_rows, sample_rows, limit_rows, thr_rows = [], [], [], []
    rng_seed = SEED
    for N, inst in js.INSTANCES.items():
        thr_rows.append(dict(
            N=N, P=inst.P, Q=inst.Q, n_bits=N.bit_length(),
            ell_paper=js.paper_register_bits(inst.Q),
            ell_window=js.window_register_bits(inst.Q),
            t_shor_lecture=js.shor_register_bits(N),
            ord_Q_of_2=next(k for k in range(1, inst.Q) if pow(2, k, inst.Q) == 1),
            noncoprime_density=1 - (1 - 1 / inst.P) * (1 - 1 / inst.Q),
        ))
        decs = decoders(inst)
        for ell in ELLS:
            M = 2 ** ell
            states = {
                "actual": js.output_distribution(js.phase_vector(N, M, zero_phase=1)),
                "ideal": js.output_distribution(js.ideal_vector(inst.Q, M)),
                "uniform": np.full(M, 1.0 / M),
            }
            near = js.nearest_peak_mass(states["actual"], inst.Q)
            near_ideal = js.nearest_peak_mass(states["ideal"], inst.Q)
            noncoprime = sum(1 for x in range(1, M + 1) if np.gcd(x, N) > 1) / M
            for rule, dec in decs.items():
                cats = label_outcomes(dec, M, inst)
                for state, p in states.items():
                    s = summarise(p, cats)
                    sweep_rows.append(dict(
                        N=N, P=inst.P, Q=inst.Q, ell=ell, M=M, state=state, rule=rule,
                        p_Q=s["p_Q"], p_factor=s["p_factor"],
                        d_Q=s["Q"], d_P=s["P"], d_P2=s["P2"], d_PQ=s["PQ"],
                        d_nondivisor=s["nondivisor"], d_none=s["none"],
                        total=s["total"],
                        runs99_Q=js.runs_for_confidence(s["p_Q"]),
                        runs99_factor=js.runs_for_confidence(s["p_factor"]),
                        nearest_peak_mass=near if state == "actual" else (near_ideal if state == "ideal" else np.nan),
                        noncoprime_fraction=noncoprime,
                    ))
                # simulated finite-shot experiment on the actual state
                ys = js.sample(states["actual"], SHOTS, rng_seed)
                rng_seed += 1
                hits_Q = int(np.sum(cats[ys] == "Q"))
                hits_f = int(np.sum(np.isin(cats[ys], ["Q", "P", "P2", "PQ"])))
                sample_rows.append(dict(N=N, ell=ell, rule=rule, shots=SHOTS, seed=rng_seed - 1,
                                        hits_Q=hits_Q, freq_Q=hits_Q / SHOTS,
                                        hits_factor=hits_f, freq_factor=hits_f / SHOTS))
            print(f"N={N} ell={ell:2d} done", flush=True)
        for rule, dec in decs.items():
            for ideal in (False, True):
                t = limit_for_rule(inst, dec, ideal)
                if rule.startswith("B_"):
                    # Rule B's decision boundary sits exactly at k/Q, so which side the grid point
                    # nearest k/Q falls on matters; that side is fixed by 2^ell mod Q and cycles
                    # with period ord_Q(2). p_Q therefore has no limit (see sweep.csv); only the
                    # side-independent quantity p_factor converges.
                    t = {**t, "p_Q": np.nan, "Q": np.nan, "P": np.nan, "P2": np.nan, "PQ": np.nan}
                limit_rows.append(dict(N=N, rule=rule, state="ideal" if ideal else "actual",
                                       p_Q=t["p_Q"], p_factor=t["p_factor"],
                                       d_Q=t["Q"], d_P=t["P"], d_P2=t["P2"], d_PQ=t["PQ"],
                                       d_nondivisor=t["nondivisor"], d_none=t["none"]))

    for name, rows in [("sweep", sweep_rows), ("sampled", sample_rows),
                       ("limits", limit_rows), ("thresholds", thr_rows)]:
        with open(OUT / f"{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    print("wrote", [p.name for p in sorted(OUT.glob("*.csv"))])


if __name__ == "__main__":
    main()
