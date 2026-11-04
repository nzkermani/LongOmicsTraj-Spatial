"""Benchmark against commonly used methods, at journal width (7 in) with dark labels and no faded bars.
(Full draft Figure 8; Bioinformatics version Figure 3.) Same inputs as bench/fig8_benchmark.py."""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/home/claude"); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

B = "/home/claude/bench"
OUT = f"{figstyle.OUTDIR}/fig_benchmark.png"
INK, DARK, GRID, BG = figstyle.INK, figstyle.DARK, figstyle.GRID, figstyle.BG
BLUE, LBLUE, NAVY, GREEN, ORANGE, LORANGE, GREY = "#1f5fb0", "#8dbcf2", "#0d366b", "#11966a", "#d9541e", "#f0a382", "#555555"


def sty(ax):
    ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)


fig = plt.figure(figsize=(7.0, 8.2))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05], hspace=0.8, wspace=0.42)

# A: depth patterns that differ between groups
d = pd.read_csv(f"{B}/depth_bench.csv"); s = d[d.n_dis == 20].groupby(["offset", "method"])[["recall", "fdp"]].mean().reset_index()
order = ["voom_tmm", "limma_logcpm", "lot_relative_strict", "lot_relative_majority", "lot_none_majority", "lot_median_majority"]
lab = {"voom_tmm": "limma-voom\n(TMM)", "limma_logcpm": "limma,\nlog-CP10k", "lot_relative_strict": "LOT relative,\nall donors",
       "lot_relative_majority": "LOT relative,\n2 of 3 donors", "lot_none_majority": "LOT none,\n2 of 3 donors",
       "lot_median_majority": "LOT median,\n2 of 3 donors"}
ax = fig.add_subplot(gs[0, :]); sty(ax); x = np.arange(len(order)); w = 0.19
for j, (off, nm) in enumerate([(False, "no offset"), (True, "donor offset")]):
    t = s[s.offset == off].set_index("method").reindex(order)
    ax.bar(x + (j * 2 - 1.5) * w, t.recall, w, color=[BLUE, LBLUE][j], label=f"Recall, {nm}")
    ax.bar(x + (j * 2 - 0.5) * w, t.fdp, w, color=[ORANGE, LORANGE][j], label=f"False-discovery proportion, {nm}")
ax.set_xticks(x, [lab[m] for m in order]); ax.set_ylim(0, 1.05)
ax.set_title("A  Finding genes whose depth pattern differs between groups (20 planted genes, 30 replicates)",
             loc="left", fontweight="bold")
ax.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.32), handlelength=1.2)

# B: edge-level calibration
f = pd.read_csv(f"{B}/net_fast.csv"); k = pd.read_csv(f"{B}/net_metakh.csv"); c = pd.read_csv(f"{B}/net_cscore_all.csv")
sel = lambda df: df[(df.design == "6v8") & (df.ncell == 600)]
rows = []
for tau in (0.1, 0.25):
    nf = sel(f)[(sel(f).delta == 0) & (sel(f).tau == tau)]; nk = sel(k)[(sel(k).delta == 0) & (sel(k).tau == tau)]
    nc = c[(c.delta == 0) & (c.tau == tau)]
    rows.append(dict(tau=tau, donor=nf.edge_donor_any.mean(), kh=nk.edge_meta_kh_any.mean(), cscore_donor=nc.edge_cscore_any.mean(),
                     dl=nf.edge_meta_any.mean(), pooled=nf.edge_pooled_any.mean(), cscore_diff=nc.cscore_diff_any.mean()))
R = pd.DataFrame(rows)
meths = [("donor", "Donor edge\ntest (ours)", BLUE), ("cscore_donor", "CS-CORE in\ndonor test", GREEN),
         ("kh", "Meta-analysis,\nKnapp–\nHartung", NAVY), ("dl", "Meta-analysis,\nDerSimonian–\nLaird", LBLUE),
         ("pooled", "Pooled cells\n(DGCA)", ORANGE), ("cscore_diff", "diff_CSCORE\n(100 perm.)", LORANGE)]
ax = fig.add_subplot(gs[1, :]); sty(ax); x = np.arange(len(meths))
for j, tau in enumerate((0.1, 0.25)):
    ax.bar(x + (j - 0.5) * 0.36, [R[R.tau == tau][m].iloc[0] for m, _, _ in meths], 0.34,
           color=[cc for _, _, cc in meths], edgecolor="white" if j == 0 else INK, lw=0.6,
           hatch=None if j == 0 else "////")
ax.axhline(0.05, color=INK, lw=0.9, ls=(0, (3, 2))); ax.text(len(meths) - 0.45, 0.07, "5%", fontsize=7.5, ha="right")
ax.set_xticks(x, [l for _, l, _ in meths]); ax.set_ylim(0, 1.05); ax.set_ylabel("Null replicates with\nany edge called")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("B  Edge-level calibration with no rewiring (6 v 8 donors, 600 cells)", loc="left", fontweight="bold")
ax.legend([Patch(facecolor="#9a9a9a", edgecolor="white"), Patch(facecolor="#9a9a9a", edgecolor=INK, hatch="////")],
          ["Donor heterogeneity τ = 0.1", "τ = 0.25"], frameon=False, loc="upper left", ncol=2)

# C: power
p = pd.read_csv("/home/claude/sim/sim_networks.csv"); p = p[(p.nH == 6) & (p.ncell == 600) & (p.tau == 0.25)]
g = p.groupby("delta").pA.apply(lambda v: (v < 0.05).mean())
wg = pd.concat([pd.read_csv(f"{B}/net_wgcna.csv"), pd.read_csv(f"{B}/net_wgcna2.csv")])
wg = wg[wg.tau == 0.25].groupby("delta").wgcna_min_Z.apply(lambda v: (v < 2).mean())
kk = sel(k)[sel(k).tau == 0.25].groupby("delta")[["edge_meta_kh_recall", "edge_donor_recall"]].mean()
cc = c[c.tau == 0.25].groupby("delta").edge_cscore_recall.mean()
ax = fig.add_subplot(gs[2, 0]); sty(ax)
for y, l, col, mk, ls in [(g, "Network test (ours), power", BLUE, "o", "-"), (wg, "WGCNA module preservation", GREY, "s", "-"),
                          (kk.edge_meta_kh_recall, "Meta-analysis (KH), edge recall", NAVY, "D", "--"),
                          (kk.edge_donor_recall, "Donor edge test (ours), edge recall", BLUE, "o", "--"),
                          (cc, "CS-CORE in donor test, edge recall", GREEN, "^", "--")]:
    ax.plot(y.index, y.values, color=col, marker=mk, ls=ls, lw=1.5, ms=4.5, label=l, mec="white", mew=0.6)
ax.set_xticks([0, 0.25, 0.5, 1]); ax.set_ylim(0, 1.05); ax.set_xlabel("Rewiring strength δ (1 = sign flip)")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("C  Power with rewiring (τ = 0.25)", loc="left", fontweight="bold")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=1, fontsize=7, handlelength=2.2)

# D: robustness to the window source
src = {"GASTON\nconsensus": "/home/claude/dlpfc_pipeline/lot", "Manual\nlayers": "/home/claude/dlpfc_pipeline/lot_manual",
       "BANKSY\ndomains": "/home/claude/dlpfc_pipeline/lot_banksy"}
ax = fig.add_subplot(gs[2, 1]); sty(ax); x = np.arange(3); cols = {"none": LBLUE, "median": ORANGE, "relative": BLUE}
for j, cn in enumerate(["none", "median", "relative"]):
    v = [pd.read_csv(f"{d0}/threshold_sensitivity_1000_{cn}_hybrid.csv").same_all3.iloc[0] for d0 in src.values()]
    ax.bar(x + (j - 1) * 0.27, v, 0.25, color=cols[cn], label={"none": "No centring", "median": "Median", "relative": "Relative"}[cn])
    for xi, vi in zip(x + (j - 1) * 0.27, v):
        ax.text(xi, vi + 0.012, f"{vi*100:.0f}", ha="center", fontsize=6.8)
ax.set_xticks(x, list(src.keys())); ax.set_ylim(0, 0.6); ax.set_ylabel("Same topology in all 3 donors")
    
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("D  Robustness to the window source", loc="left", fontweight="bold")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3, handlelength=1.2)
fig.savefig(OUT)
print(OUT)
