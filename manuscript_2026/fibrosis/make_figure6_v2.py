"""Figure 6 (revision): fibrosis cell-type networks with BH q-values; paired test (exploratory);
the two significant donor-level edges (POSTN-collagen in alveolar fibroblasts) per donor."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests
RES = "data/fibrosis/networks_authorCT_resid"
OUT = "figures/fig6_fibrosis_networks_v2.png"
BG, INK, MUTED, GRID = "#fcfcfb", "#1f1f1e", "#6b6a64", "#e6e5e0"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.facecolor": BG, "figure.facecolor": BG})
T = json.load(open(f"{RES}/celltype_network_tests.json"))
HEALTHY = ["VUHD069", "VUHD095", "VUHD113", "VUHD116", "THD0008", "THD0011"]
PF = ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78", "VUILD91", "VUILD96"]
types = [t for t in T if T[t]["donors_paired"] >= 4]
types.sort(key=lambda t: T[t]["sim_HH"] - T[t]["sim_H_PF"], reverse=True)
pA = np.array([T[t]["p_healthy_vs_pf_TMA_stratified"] for t in types]); qA = multipletests(pA, method="fdr_bh")[1]
pB = np.array([T[t]["p_MF_further_than_LF"] for t in types]); qB = multipletests(pB, method="fdr_bh")[1]

fig = plt.figure(figsize=(13, 8.6))
gs = fig.add_gridspec(2, 8, height_ratios=[1.05, 1], hspace=0.75, wspace=0.6)
ax = fig.add_subplot(gs[0, :6]); x = np.arange(len(types)); w = 0.26
for k, (key, col, lab) in enumerate((("sim_HH", BLUE, "healthy – healthy"), ("sim_H_PF", ORANGE, "healthy – fibrosis"),
                                      ("sim_PF_PF", AQUA, "fibrosis – fibrosis"))):
    ax.bar(x + (k - 1) * (w + 0.01), [T[t][key] for t in types], w, color=col, label=lab)
for i, t in enumerate(types):
    top = max(T[t]["sim_HH"], T[t]["sim_H_PF"], T[t]["sim_PF_PF"])
    ax.text(i, top + 0.03, f"p = {pA[i]:.3f}\nq = {qA[i]:.3f}", ha="center", fontsize=7.8,
            color=INK, fontweight="bold" if qA[i] < 0.05 else "normal")
ax.set_xticks(x, [t.replace(" ", "\n", 1) for t in types], fontsize=8)
ax.set_ylabel("Network similarity\n(disattenuated; 1 = self)"); ax.set_ylim(0, 1.12); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8)
ax.set_title("A. Healthy versus fibrosis, donor-level test stratified by TMA (bold: q < 0.05)", loc="left", color=INK, fontsize=10, pad=22)
ax.tick_params(length=0)

# C: POSTN edges
E = pd.read_csv(f"{RES}/postn_edges_per_donor.csv")
grp = ["healthy", "less fibrotic", "more fibrotic"]; gc = {"healthy": BLUE, "less fibrotic": "#f3b49a", "more fibrotic": ORANGE}
for j, (col, lab, q) in enumerate((("POSTN_COL3A1", "POSTN–COL3A1", 0.003), ("POSTN_COL1A1", "POSTN–COL1A1", 0.02))):
    ax = fig.add_subplot(gs[0, 6 + j])
    for g_i, g in enumerate(grp):
        v = E.loc[E.group == g, col].values
        xs = g_i + np.linspace(-0.16, 0.16, len(v))
        ax.scatter(xs, v, s=26, color=gc[g], edgecolor=BG, lw=0.8, zorder=3)
        ax.plot([g_i - 0.25, g_i + 0.25], [v.mean()] * 2, color=INK, lw=1.4)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(range(3), ["H", "LF", "MF"], fontsize=7.5); ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.12, 0.36); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(length=0)
    ax.set_title(f"{lab}\nq = {q}", fontsize=8.5, loc="left", color=INK)
    if j == 0:
        ax.set_ylabel("Correlation per donor\n(alveolar fibroblasts)")
        ax.text(0, 1.17, "C. Edges passing donor-level FDR\nH healthy; LF/MF less/more fibrotic core", transform=ax.transAxes, fontsize=10, color=INK)

# B: paired
show = [t for t in types if T[t]["donors_paired"] >= 6]
for k, t in enumerate(show):
    ax = fig.add_subplot(gs[1, k])
    S = pd.read_csv(f"{RES}/similarity_{t.replace('/', '_').replace(' ', '_')}.csv", index_col=0)
    H = [h for h in HEALTHY if h in S.index]
    for d in PF:
        if f"{d}_LF" in S.index and f"{d}_MF" in S.index:
            lf = S.loc[f"{d}_LF", H].mean(); mf = S.loc[f"{d}_MF", H].mean()
            ax.plot([0, 1], [lf, mf], color=ORANGE if mf < lf else MUTED, lw=1.3, marker="o", ms=3.5)
    i = types.index(t)
    ax.set_title(f"{t.replace(' ', chr(10), 1)}\np = {pB[i]:.3f}, q = {qB[i]:.2f}", fontsize=7.6, loc="left", color=INK)
    ax.set_xticks([0, 1], ["less", "more"], fontsize=7.5); ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(0.33, 0.86); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(length=0)
    if k == 0:
        ax.set_ylabel("Mean similarity to\nhealthy networks")
        ax.text(0, 1.3, "B. Paired cores, more versus less fibrotic (exploratory; no q < 0.05). Orange: more-fibrotic core further from healthy",
                transform=ax.transAxes, fontsize=10, color=INK)
    else:
        ax.set_yticklabels([])
fig.suptitle("Figure 6. Per-cell-type gene networks in pulmonary fibrosis (6 healthy, 8 fibrosis donors; library-size controlled)",
             x=0.01, ha="left", fontsize=11, color=INK)
fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor=BG); print(OUT, show)
