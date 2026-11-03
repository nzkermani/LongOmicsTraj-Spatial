"""Figures for the fibrosis per-cell-type network analysis (library-size controlled run)."""
import json, glob, os, itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = "data/fibrosis/networks_authorCT_resid"
RAW = "data/fibrosis/networks_authorCT"
FIG = "figures"; os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.axisbelow": True})
T = json.load(open(f"{RES}/celltype_network_tests.json"))
Traw = json.load(open(f"{RAW}/celltype_network_tests.json"))
HEALTHY = ["VUHD069", "VUHD095", "VUHD113", "VUHD116", "THD0008", "THD0011"]
PF = ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78", "VUILD91", "VUILD96"]
types = [t for t in T if T[t]["donors_paired"] >= 4]
types.sort(key=lambda t: T[t]["sim_HH"] - T[t]["sim_H_PF"], reverse=True)

# ---- Fig 1: similarity summary per cell type with p-values ------------------
fig, ax = plt.subplots(figsize=(11, 4.8))
x = np.arange(len(types)); w = 0.26
for k, (key, col, lab) in enumerate((("sim_HH", BLUE, "healthy – healthy"),
                                      ("sim_H_PF", ORANGE, "healthy – fibrosis (MF)"),
                                      ("sim_PF_PF", AQUA, "fibrosis – fibrosis"))):
    ax.bar(x + (k - 1) * (w + 0.01), [T[t][key] for t in types], w, color=col, label=lab)
for i, t in enumerate(types):
    p1 = T[t]["p_healthy_vs_pf_TMA_stratified"]
    top = max(T[t]["sim_HH"], T[t]["sim_H_PF"], T[t]["sim_PF_PF"])
    ax.text(i, top + 0.03, f"p={p1:.3f}" if p1 == p1 else "n/a", ha="center", fontsize=8, color=INK)
ax.set_xticks(x, [t.replace(" ", "\n", 1) for t in types], fontsize=8.5)
ax.set_ylabel("Network similarity (disattenuated; 1 = self)"); ax.set_ylim(0, 1.05)
ax.grid(axis="y", color=GRID)
ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=9)
ax.set_title("Per-cell-type gene networks: fibrotic lungs differ from healthy", loc="left",
             color=INK, pad=24)
fig.text(0.01, 0.01, "Donor-level exact test of healthy–healthy vs healthy–fibrosis similarity, "
         "permuting disease labels within TMA slide (TMA1, 2, 4). Expression regressed on log library "
         "size per network. Authors' cell-type labels.", fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(f"{FIG}/fig_fibrosis_similarity.png", dpi=150)
plt.close(fig)

# ---- Fig 2: paired LF -> MF drift from healthy ------------------------------
show = [t for t in types if T[t]["donors_paired"] >= 6]
fig, axs = plt.subplots(1, len(show), figsize=(2.1 * len(show), 3.9), sharey=True)
for a, t in zip(np.atleast_1d(axs), show):
    S = pd.read_csv(f"{RES}/similarity_{t.replace('/', '_').replace(' ', '_')}.csv", index_col=0)
    H = [h for h in HEALTHY if h in S.index]
    for d in PF:
        if f"{d}_LF" in S.index and f"{d}_MF" in S.index:
            lf = S.loc[f"{d}_LF", H].mean(); mf = S.loc[f"{d}_MF", H].mean()
            a.plot([0, 1], [lf, mf], color=ORANGE if mf < lf else MUTED, lw=1.4, marker="o", ms=4)
    p = T[t]["p_MF_further_than_LF"]
    a.set_title(f"{t}\np = {p:.3f}", fontsize=8.5, loc="left")
    a.set_xticks([0, 1], ["less\nfibrotic", "more\nfibrotic"], fontsize=8)
    a.set_xlim(-0.3, 1.3); a.grid(axis="y", color=GRID)
np.atleast_1d(axs)[0].set_ylabel("Mean similarity to healthy networks")
fig.suptitle("Paired cores: does more-fibrotic tissue drift further from healthy? (orange = yes, grey = no)",
             x=0.01, ha="left", fontsize=11, color=INK)
fig.text(0.01, 0.01, "One line per patient (paired cores on the same slide). Exact one-sided sign-flip "
         "test over patients.", fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.05, 1, 0.93)); fig.savefig(f"{FIG}/fig_fibrosis_paired.png", dpi=150)
plt.close(fig)
print("written", types, show)
