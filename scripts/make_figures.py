"""Figures for the report, built from results/*.csv (run scripts/run_sweep.py first).

Usage:  python scripts/make_figures.py      -> figures/fig1..fig3 (.pdf and .png)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import jacobi_sampling as js  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2, "pdf.fonttype": 42,
})

sweep = pd.read_csv(RES / "sweep.csv")
sampled = pd.read_csv(RES / "sampled.csv")
thr = pd.read_csv(RES / "thresholds.csv").set_index("N")
limits = pd.read_csv(RES / "limits.csv")
RULE_A, RULE_B = "A_paper_Bmax=Q", "B_lecture_convergents"


def series(N, rule, state, col):
    d = sweep[(sweep.N == N) & (sweep.rule == rule) & (sweep.state == state)].sort_values("ell")
    return d.ell.to_numpy(), d[col].to_numpy()


def reference_lines(ax, N):
    t = thr.loc[N]
    for x, text in [(int(t.ell_paper), f"paper ℓ = {int(t.ell_paper)}"),
                    (int(t.t_shor_lecture), f"Shor (Lec. 9)\nt = {int(t.t_shor_lecture)}")]:
        ax.axvline(x, color=INK2, lw=0.8, ls=(0, (2, 2)), zorder=0)
        ax.text(x + 0.25, 0.03, text, color=INK2, fontsize=7, va="bottom", ha="left")


def finish(ax, N):
    t = thr.loc[N]
    ax.set_title(f"N = {N} = {int(t.P)}² · {int(t.Q)}", color=INK, loc="left")
    ax.set_xlim(0.5, 18.5)
    ax.set_ylim(0, 1.05)
    ax.set_xticks(range(2, 19, 2))
    ax.set_xlabel("Fourier register size ℓ (qubits), M = 2^ℓ")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


# Figure 1: paper's post-processing (nearest fraction, denominator <= B_max = Q)
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
for ax, N in zip(axes, (45, 175)):
    reference_lines(ax, N)
    x, y = series(N, RULE_A, "ideal", "p_Q")
    ax.plot(x, y, color=ORANGE, marker="o", ms=4, label="ideal state (no gcd > 1 inputs)")
    x, y = series(N, RULE_A, "actual", "p_Q")
    ax.plot(x, y, color=BLUE, marker="o", ms=4, label="actual state (exact)")
    s = sampled[(sampled.N == N) & (sampled.rule == RULE_A)].sort_values("ell")
    err = 1.96 * np.sqrt(s.freq_Q * (1 - s.freq_Q) / s.shots)
    ax.errorbar(s.ell + 0.18, s.freq_Q, yerr=err, fmt="s", ms=3, mfc="white", mec=BLUE,
                ecolor=BLUE, elinewidth=0.8, capsize=0, label="actual, 1000 shots (95% CI)")
    x, y = series(N, RULE_A, "uniform", "p_Q")
    ax.plot(x, y, color=INK2, lw=1.2, ls="--", label="random guess (uniform y)")
    lim = limits[(limits.N == N) & (limits.rule == RULE_A) & (limits.state == "actual")].p_Q.iloc[0]
    ax.text(18.4, lim + 0.04, f"ℓ → ∞ limit {lim:.3f}", color=INK, fontsize=7, ha="right", va="bottom")
    finish(ax, N)
axes[0].set_ylabel("P(output = Q) per run")
h, l = axes[0].get_legend_handles_labels()
fig.tight_layout(rect=(0, 0.11, 1, 1))
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0))
save(fig, "fig1_paper_rule_vs_register")

# Figure 2: Lecture 9 post-processing (scan convergents, first denominator dividing N)
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
for ax, N in zip(axes, (45, 175)):
    reference_lines(ax, N)
    x, y = series(N, RULE_B, "ideal", "p_Q")
    ax.plot(x, y, color=ORANGE, marker="o", ms=4, label="P(output = Q), ideal state")
    x, y = series(N, RULE_B, "actual", "p_factor")
    ax.plot(x, y, color=AQUA, marker="o", ms=4, label="P(any divisor of N), actual")
    x, y = series(N, RULE_B, "actual", "p_Q")
    ax.plot(x, y, color=BLUE, marker="o", ms=4, label="P(output = Q), actual")
    x, y = series(N, RULE_B, "uniform", "p_factor")
    ax.plot(x, y, color=INK2, lw=1.2, ls="--", label="random guess, any divisor")
    finish(ax, N)
axes[0].set_ylabel("probability per run")
h, l = axes[0].get_legend_handles_labels()
fig.tight_layout(rect=(0, 0.11, 1, 1))
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0))
save(fig, "fig2_lecture_rule_vs_register")

# Figure 3: output distribution for N = 45, ell = 6
N, Q, P, ell = 45, 5, 3, 6
M = 2 ** ell
p_act = js.output_distribution(js.phase_vector(N, M))
p_id = js.output_distribution(js.ideal_vector(Q, M))
fig, axes = plt.subplots(2, 1, figsize=(7.0, 2.8), sharex=True, sharey=True)
for ax, p, color, title in [(axes[0], p_id, ORANGE, "ideal state: amplitudes (x/5)"),
                            (axes[1], p_act, BLUE, "actual state: phases (x/45), +1 when gcd(x,45) > 1")]:
    for k in range(1, Q):
        ax.axvline(k * M / Q, color=INK2, lw=0.8, ls=(0, (2, 2)), zorder=0)
    ax.bar(np.arange(M), p, width=0.7, color=color, edgecolor="white", linewidth=0.3)
    ax.set_title(title, loc="left", fontsize=9, color=INK)
    ax.set_ylabel("p(y)")
    ax.grid(axis="x", visible=False)
axes[0].text(1, axes[0].get_ylim()[1] * 0.85, "dotted: k·M/5",
             color=INK2, fontsize=7, ha="left")
axes[1].set_xlabel(f"measured y  (N = 45, ℓ = {ell}, M = {M})")
axes[1].set_xlim(-1, M)
fig.tight_layout()
save(fig, "fig3_distribution_N45_l6")
print("wrote", sorted(p.name for p in FIG.iterdir()))
