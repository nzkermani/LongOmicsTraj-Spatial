"""Per-cell-type gene networks in pulmonary fibrosis at journal width (7 in), dark labels.
(Full draft Figure 6; Bioinformatics version Figure 4.) Same inputs as vannan_pipeline/make_figure6_v2.py."""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "/home/claude"); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests

RES = "/home/claude/vannan_data/networks_authorCT_resid"
OUT = f"{figstyle.OUTDIR}/fig_fibrosis_networks.png"
INK, DARK, GRID, BG = figstyle.INK, figstyle.DARK, figstyle.GRID, figstyle.BG
BLUE, ORANGE, GREEN, LORANGE, GREY = "#1f5fb0", "#d9541e", "#11966a", "#f0a382", "#8a8a8a"
T = json.load(open(f"{RES}/celltype_network_tests.json"))
HEALTHY = ["VUHD069", "VUHD095", "VUHD113", "VUHD116", "THD0008", "THD0011"]
PF = ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78", "VUILD91", "VUILD96"]
types = [t for t in T if T[t]["donors_paired"] >= 4]
types.sort(key=lambda t: T[t]["sim_HH"] - T[t]["sim_H_PF"], reverse=True)
pA = np.array([T[t]["p_healthy_vs_pf_TMA_stratified"] for t in types]); qA = multipletests(pA, method="fdr_bh")[1]
pB = np.array([T[t]["p_MF_further_than_LF"] for t in types]); qB = multipletests(pB, method="fdr_bh")[1]
show = [t for t in types if T[t]["donors_paired"] >= 6]
NICE = {"Interstitial Macrophages": "Interstitial\nmacrophages", "Alveolar FBs": "Alveolar\nfibroblasts",
        "Monocytes/MDMs": "Monocytes/\nMDMs", "Capillary": "Capillary\nendothelium", "AT2": "AT2",
        "SMCs/Pericytes": "SMCs/\npericytes", "Venous": "Venous\nendothelium", "CD4+ T-cells": "CD4+\nT cells"}
nice = lambda t: NICE.get(t, t.replace(" ", "\n", 1))

fig = plt.figure(figsize=(7.0, 8.0))
gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 0.85, 0.95], hspace=0.95)

# A
ax = fig.add_subplot(gs[0]); x = np.arange(len(types)); w = 0.26
for k, (key, col, lab) in enumerate((("sim_HH", BLUE, "Healthy – healthy"), ("sim_H_PF", ORANGE, "Healthy – fibrosis"),
                                      ("sim_PF_PF", GREEN, "Fibrosis – fibrosis"))):
    ax.bar(x + (k - 1) * (w + 0.01), [T[t][key] for t in types], w, color=col, label=lab)
for i, t in enumerate(types):
    top = max(T[t]["sim_HH"], T[t]["sim_H_PF"], T[t]["sim_PF_PF"])
    ax.text(i, top + 0.025, f"q = {qA[i]:.3f}", ha="center", fontsize=7,
            fontweight="bold" if qA[i] < 0.05 else "normal")
ax.set_xticks(x, [nice(t) for t in types], fontsize=7)
ax.set_ylabel("Network similarity\n(1 = as similar as to itself)"); ax.set_ylim(0, 1.12)
ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)
ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.2)
ax.set_title("A  Healthy versus fibrosis, donor-level test within TMA slide (bold: q < 0.05)", loc="left",
             fontweight="bold", pad=20)

# B
gb = gs[1].subgridspec(1, len(show), wspace=0.12)
for k, t in enumerate(show):
    ax = fig.add_subplot(gb[0, k])
    S = pd.read_csv(f"{RES}/similarity_{t.replace('/', '_').replace(' ', '_')}.csv", index_col=0)
    H = [h for h in HEALTHY if h in S.index]
    for d in PF:
        if f"{d}_LF" in S.index and f"{d}_MF" in S.index:
            lf = S.loc[f"{d}_LF", H].mean(); mf = S.loc[f"{d}_MF", H].mean()
            ax.plot([0, 1], [lf, mf], color=ORANGE if mf < lf else GREY, lw=1.1, marker="o", ms=3)
    i = types.index(t)
    ax.set_title(f"{nice(t)}\nq = {qB[i]:.2f}", fontsize=7, loc="left")
    ax.set_xticks([0, 1], ["less", "more"], fontsize=7); ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(0.33, 0.86); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)
    if k == 0:
        ax.set_ylabel("Similarity to\nhealthy networks")
        ax.text(0, 1.4, "Orange: the more-fibrotic core is further from healthy networks", transform=ax.transAxes, fontsize=7.5, color=DARK)
        ax.text(0, 1.55, "B  Paired cores from the same lung, less versus more fibrotic (exploratory)",
                transform=ax.transAxes, fontsize=8.5, fontweight="bold")
    else:
        ax.set_yticklabels([])

# C
E = pd.read_csv(f"{RES}/postn_edges_per_donor.csv")
grp = ["healthy", "less fibrotic", "more fibrotic"]; gc = {"healthy": BLUE, "less fibrotic": LORANGE, "more fibrotic": ORANGE}
gcs = gs[2].subgridspec(1, 3, width_ratios=[1, 1, 1.3], wspace=0.35)
for j, (col, lab, q) in enumerate((("POSTN_COL3A1", "POSTN–COL3A1", 0.003), ("POSTN_COL1A1", "POSTN–COL1A1", 0.02))):
    ax = fig.add_subplot(gcs[0, j])
    for g_i, g in enumerate(grp):
        v = E.loc[E.group == g, col].values
        ax.scatter(g_i + np.linspace(-0.16, 0.16, len(v)), v, s=18, color=gc[g], edgecolor="white", lw=0.5, zorder=3)
        ax.plot([g_i - 0.25, g_i + 0.25], [v.mean()] * 2, color=INK, lw=1.3)
    ax.axhline(0, color=DARK, lw=0.7)
    ax.set_xticks(range(3), ["H", "LF", "MF"]); ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.12, 0.36); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)
    ax.set_title(f"{lab}, q = {q}", fontsize=7.5, loc="left")
    if j == 0:
        ax.set_ylabel("Correlation per donor\n(alveolar fibroblasts)")
        ax.text(0, 1.3, "C  Edges passing donor-level FDR", transform=ax.transAxes, fontsize=8.5, fontweight="bold")
    else:
        ax.set_yticklabels([])
ax = fig.add_subplot(gcs[0, 2]); ax.axis("off")
ax.text(0, 0.6, "H: healthy\nLF: less-fibrotic core\nMF: more-fibrotic core\nBlack bar: group mean", fontsize=7.5, va="center")
fig.savefig(OUT)
print(OUT, show)
