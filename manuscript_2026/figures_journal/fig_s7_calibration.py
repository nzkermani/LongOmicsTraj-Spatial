"""Supplementary Figure S7: reliability diagrams of probabilistic OTS in simulation with known truth, all six
settings (3, 4, 8 subjects per group x noise SD 0.15, 0.3), pooled over 50 replicates; with the spread of the
expected calibration error (ECE) over replicates. Input: results/simulation/sim_ots_probabilities_bins.csv,
sim_ots_probabilities.csv. Usage: python fig_s7_calibration.py OUT.png"""
import os
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt

SIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "simulation")
OUT = sys.argv[1] if len(sys.argv) > 1 else "figS7.png"
GRID, INK = figstyle.GRID, figstyle.INK
bn = pd.read_csv(f"{SIM}/sim_ots_probabilities_bins.csv"); runs = pd.read_csv(f"{SIM}/sim_ots_probabilities.csv")
STY = {"model": ("#1f5fb0", "o", "-", "Model"), "unmoderated": ("#11966a", "^", ":", "Unmoderated model"),
       "bootstrap": ("#d9541e", "s", "--", "Bootstrap"),
       "hard": ("#555555", "X", "none", "Hard label")}
fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.1), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.15], wspace=0.12, hspace=0.45))
for i, sd in enumerate((0.15, 0.3)):
    for j, ns in enumerate((3, 4, 8)):
        ax = axes[i, j]; ax.grid(color=GRID); ax.set_axisbelow(True)
        ax.plot([0, 1], [0, 1], color="#888888", lw=0.8, ls=":")
        bb = bn[(bn.subjects == ns) & (bn.noise_sd == sd)].groupby(["method", "bin"])[["n", "sum_conf", "hits"]].sum().reset_index()
        for m in ("hard", "unmoderated", "model", "bootstrap"):
            d = bb[(bb.method == m) & (bb.n >= 50)]; c, mk, ls, nm = STY[m]
            ax.plot(d.sum_conf / d.n, d.hits / d.n, color=c, marker=mk, ls=ls, ms=3.5, lw=1.1, label=nm)
        ax.set_xlim(0.1, 1.03); ax.set_ylim(0.1, 1.03); ax.set_aspect("equal")
        ax.set_xticks([0.2, 0.6, 1.0]); ax.set_yticks([0.2, 0.6, 1.0])
        if j: ax.set_yticklabels([])
        else: ax.set_ylabel(f"Noise SD {sd}\nObserved frequency correct")
        if i == 1: ax.set_xlabel("Predicted probability")
        else: ax.set_xticklabels([])
        if i == 0: ax.set_title(f"{ns} subjects per group", loc="left")
    # ECE across replicates, per method, for the three subject numbers
    ax = axes[i, 3]; ax.grid(axis="y", color=GRID); ax.set_axisbelow(True)
    for k, m in enumerate(("model", "unmoderated", "bootstrap")):
        for j, ns in enumerate((3, 4, 8)):
            e = runs[(runs.subjects == ns) & (runs.noise_sd == sd) & (runs.method == m)].ece.values
            x = j + (k - 1) * 0.28
            ax.boxplot([e], positions=[x], widths=0.22, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=STY[m][0], alpha=0.35, edgecolor=STY[m][0]),
                       medianprops=dict(color=STY[m][0], lw=1.4), whiskerprops=dict(color=STY[m][0]), capprops=dict(color=STY[m][0]))
    ax.set_xticks([0, 1, 2], ["3", "4", "8"]); ax.set_ylim(0, max(0.2, runs[runs.method != "hard"].ece.max() * 1.05))
    ax.set_ylabel("ECE per replicate"); ax.yaxis.set_label_position("right"); ax.yaxis.tick_right()
    if i == 1: ax.set_xlabel("Subjects per group")
    else: ax.set_title("ECE, 50 replicates", loc="left")
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.45, -0.02))
fig.subplots_adjust(bottom=0.17)
fig.savefig(OUT)
print(OUT)
