"""Benchmark against commonly used methods, at journal width (7 in) with dark labels and no faded bars.
(Full draft Figure 8; Bioinformatics version Figure 3.) Same inputs as bench/fig8_benchmark.py."""
import sys
import numpy as np, pandas as pd
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
B = os.path.join(RES, "benchmark")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig_benchmark.png")
INK, DARK, GRID, BG = figstyle.INK, figstyle.DARK, figstyle.GRID, figstyle.BG
BLUE, LBLUE, NAVY, GREEN, ORANGE, LORANGE, GREY = "#1f5fb0", "#8dbcf2", "#0d366b", "#11966a", "#d9541e", "#f0a382", "#555555"


def sty(ax):
    ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)


fig = plt.figure(figsize=(7.0, 9.0))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.45], hspace=0.8, wspace=0.42)

# A: depth patterns that differ between groups
d = pd.read_csv(f"{B}/depth_bench.csv")
# limma-voom with the donor as the unit (sections summed per donor and window, donor blocked) replaces the
# section-blocked voom of depth_bench.csv (depth_bench_voom_donor.R; same simulated data)
vd = pd.read_csv(f"{B}/depth_bench_voom_donor.csv"); vd = vd[vd.method == "voom_donor_sum"].assign(method="voom_donor")
d = pd.concat([d[d.method != "voom_tmm"], vd[d.columns.intersection(vd.columns)]])
s = d[d.n_dis == 20].groupby(["offset", "method"])[["recall", "fdp"]].mean().reset_index()
print("A:", s.round(3).to_dict("records"))
order = ["voom_donor", "limma_logcpm", "lot_relative_strict", "lot_relative_majority", "lot_none_majority", "lot_median_majority"]
lab = {"voom_donor": "limma-voom,\ndonor pseudobulk", "limma_logcpm": "limma,\nlog-CP10k", "lot_relative_strict": "LOT relative,\nall donors",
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
# diff_CSCORE rerun with 1,000 donor relabellings and a (b + 1)/(n + 1) p value: tau = 0.1 only (5 replicates)
c1 = pd.read_csv(f"{B}/net_cscore_1000perm_delta0.csv")
R["cscore_diff_1000"] = [c1.cscore_diff_any.mean(), np.nan]
print("B:", R.round(3).to_dict("records"), "n reps 1000-perm:", len(c1))
meths = [("donor", "Donor edge\ntest (ours)", BLUE), ("cscore_donor", "CS-CORE in\ndonor test", GREEN),
         ("kh", "Meta-analysis,\nKnapp–\nHartung", NAVY), ("dl", "Meta-analysis,\nDerSimonian–\nLaird", LBLUE),
         ("pooled", "Pooled cells\n(DGCA)", ORANGE), ("cscore_diff", "diff_CSCORE\n100 perm.,\np = 0 allowed", LORANGE),
         ("cscore_diff_1000", "diff_CSCORE\n1,000 perm.,\ncorrected p", LORANGE)]
ax = fig.add_subplot(gs[1, :]); sty(ax); x = np.arange(len(meths))
for j, tau in enumerate((0.1, 0.25)):
    vals = [R[R.tau == tau][m].iloc[0] for m, _, _ in meths]
    ax.bar(x + (j - 0.5) * 0.36, np.nan_to_num(vals), 0.34,
           color=[cc for _, _, cc in meths], edgecolor="white" if j == 0 else INK, lw=0.6,
           hatch=None if j == 0 else "////")
    for xi, v in zip(x, vals):
        if np.isnan(v):
            ax.text(xi + (j - 0.5) * 0.36, 0.075, "n.d.", ha="center", va="bottom", fontsize=7, color=DARK)
        elif v == 0:
            ax.text(xi + (j - 0.5) * 0.36, 0.075, "0%", ha="center", va="bottom", fontsize=7, color=INK)
ax.axhline(0.05, color=INK, lw=0.9, ls=(0, (3, 2))); ax.text(-0.55, 0.07, "5%", fontsize=7.5, ha="left")
ax.set_xticks(x, [l for _, l, _ in meths]); ax.set_ylim(0, 1.05); ax.set_ylabel("Null replicates with\nany edge called")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("B  False edge calls with no rewiring (6 v 8 donors, 600 cells)", loc="left", fontweight="bold")
ax.legend([Patch(facecolor="#9a9a9a", edgecolor="white"), Patch(facecolor="#9a9a9a", edgecolor=INK, hatch="////")],
          ["Donor heterogeneity τ = 0.1", "τ = 0.25"], frameon=False, loc="upper left", ncol=2)

# C: power
p = pd.read_csv(os.path.join(RES, "simulation", "sim_networks.csv")); p = p[(p.nH == 6) & (p.ncell == 600) & (p.tau == 0.25)]
g = p.groupby("delta").pA.apply(lambda v: (v < 0.05).mean())
wg = pd.concat([pd.read_csv(f"{B}/net_wgcna.csv"), pd.read_csv(f"{B}/net_wgcna2.csv")])
wg = wg[wg.tau == 0.25].groupby("delta").wgcna_min_Z.apply(lambda v: (v < 2).mean())
kk = sel(k)[sel(k).tau == 0.25].groupby("delta")[["edge_meta_kh_recall", "edge_donor_recall"]].mean()
cc = c[c.tau == 0.25].groupby("delta").edge_cscore_recall.mean()
ax = fig.add_subplot(gs[2, 0]); sty(ax)
for y, l, col, mk, ls in [(g, "Network test (ours), power", BLUE, "o", "-"), (wg, "WGCNA module preservation, unsigned", GREY, "s", "-"),
                          (kk.edge_meta_kh_recall, "Meta-analysis (KH), edge recall", NAVY, "D", "--"),
                          (kk.edge_donor_recall, "Donor edge test (ours), edge recall", BLUE, "o", "--"),
                          (cc, "CS-CORE in donor test, edge recall", GREEN, "^", "--")]:
    ax.plot(y.index, y.values, color=col, marker=mk, ls=ls, lw=1.5, ms=4.5, label=l, mec="white", mew=0.6)
# signed WGCNA (networkType = "signed"), run at delta = 0 and 1 only (5 replicates each)
ws = pd.read_csv(f"{B}/net_wgcna_signed.csv"); ws = ws[ws.tau == 0.25].groupby("delta").wgcna_signed_min_Z.apply(lambda v: (v < 2).mean())
print("C signed WGCNA:", ws.to_dict(), "unsigned:", wg.round(2).to_dict())
ax.plot(ws.index, ws.values, color=GREY, marker="s", ls="none", ms=5.5, mfc="white", mew=1.3, label="WGCNA, signed networks (δ = 0, 1)")
ax.set_xticks([0, 0.25, 0.5, 1]); ax.set_ylim(0, 1.05); ax.set_xlabel("Rewiring strength δ (1 = sign flip)")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("C  Power with rewiring (τ = 0.25)", loc="left", fontweight="bold")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=1, fontsize=7, handlelength=2.2)

# D: window sources - how well windows match the layers (x) against cross-donor agreement (y)
W = os.path.join(RES, "windows")
S = pd.read_csv(os.path.join(W, "window_sources_summary.csv")).set_index("source")
med = lambda f: pd.read_csv(os.path.join(W, f)).ari.median()
# ARI: median over 12 sections against manual layers grouped into upper / deep / white matter.
# Annotation-named GASTON and BANKSY values are those in Table 1 (computed with the original window runs).
pts = [("gaston_annotation", 0.68, "GASTON (annot.)", "ann"), ("banksy_annotation", 0.62, "BANKSY (annot.)", "ann"),
       ("gaston_marker", med("naming_gaston_marker_eval.csv"), "GASTON", "mk"),
       ("banksy_marker", med("naming_banksy_marker_eval.csv"), "BANKSY", "mk"),
       ("graphst_marker", med("naming_graphst_marker_eval.csv"), "GraphST", "mk"),
       ("banksy_lam02_annotation", med("naming_banksy_lam02_annotation_eval.csv"), "BANKSY (annot.), \u03bb 0.2", "ann"),
       ("banksy_lam02_marker", med("naming_banksy_lam02_marker_eval.csv"), "BANKSY, \u03bb 0.2", "mk"),
       ("graphst_refined_marker", med("naming_graphst_refined_marker_eval.csv"), "GraphST, refined", "mk"),
       ("spatialpca_marker", med("naming_spatialpca_marker_eval.csv"), "SpatialPCA", "mk"),
       ("ae_expr", med("ae_expr_eval.csv"), "Expression AE", "mk"),
       ("mrf", med("mrf_shared_beta1_depth_eval.csv"), "Markov random field", "mk"),
       ("ae_image", med("ae_image_eval.csv"), "H&E image AE\n(control)", "ctl")]
# label positions in data coordinates (x, y, horizontal alignment); the zoomed axes leave the image control off scale
lp = {"GASTON (annot.)": (0.689, 0.460, "left"), "BANKSY (annot.)": (0.607, 0.4885, "right"), "GASTON": (0.603, 0.471, "right"),
      "Expression AE": (0.529, 0.445, "left"), "BANKSY": (0.502, 0.4015, "center"), "GraphST": (0.528, 0.3835, "right"),
      "SpatialPCA": (0.647, 0.3825, "center"), "GraphST, refined": (0.556, 0.3665, "left"), "BANKSY (annot.), \u03bb 0.2": (0.633, 0.4755, "left"), "BANKSY, \u03bb 0.2": (0.550, 0.344, "left"), "Markov random field": (0.758, 0.4065, "center")}
ax = fig.add_subplot(gs[2, 1]); ax.grid(color=GRID); ax.set_axisbelow(True)
nm = float(np.median([pd.read_csv(os.path.join(W, f"{k}_threshold_relative.csv")).iloc[0].null_mean for k, *_ in pts]))
ref = S.loc["manual", "agree_relative"]
ax.axhline(ref, color=INK, lw=0.9, ls=(0, (3, 2))); ax.text(0.815, ref + 0.004, f"manual layers {ref:.0%}", fontsize=6.8, ha="right")
sty_ = {"ann": dict(color=ORANGE, marker="s"), "mk": dict(color=BLUE, marker="o")}
for k, a, l, g in pts:
    y = S.loc[k, "agree_relative"]
    if g == "ctl":
        ctl = (a, y); continue
    big = k == "spatialpca_marker"
    ax.scatter(a, y, s=46 if big else 34, edgecolor=INK if big else "white", lw=0.8, zorder=3, **sty_[g])
    tx, ty, h = lp[l]; ax.text(tx, ty, "\u03bb 0.2" if k == "banksy_lam02_annotation" else l, fontsize=6.8, ha=h, va="center", fontweight="bold" if big else "normal")
# arrows: each method's default run -> its authors' recommended setting (GraphST refinement; BANKSY lambda 0.2 for Visium)
for a0, f0, a1, f1 in [("graphst_marker", "naming_graphst_marker_eval.csv", "graphst_refined_marker", "naming_graphst_refined_marker_eval.csv"),
                       ("banksy_marker", "naming_banksy_marker_eval.csv", "banksy_lam02_marker", "naming_banksy_lam02_marker_eval.csv"),
                       ("banksy_annotation", None, "banksy_lam02_annotation", "naming_banksy_lam02_annotation_eval.csv")]:
    x0 = 0.62 if f0 is None else med(f0)
    ax.annotate("", xy=(med(f1), S.loc[a1, "agree_relative"]), xytext=(x0, S.loc[a0, "agree_relative"]),
                arrowprops=dict(arrowstyle="-|>", color=DARK, lw=0.8, shrinkA=4, shrinkB=4, mutation_scale=7))
ax.text(0.815, 0.4185, f"Off scale: H&E image control (ARI {ctl[0]:.2f}, {ctl[1]:.0%});\npermutation null mean {nm:.0%}",
        fontsize=6.5, color=DARK, va="bottom", ha="right")
ax.set_xlim(0.45, 0.82); ax.set_ylim(0.33, 0.505)
ax.set_xlabel("Match to layers (median ARI, 3 windows)"); ax.set_ylabel("Same topology in all 3 donors\n(relative centring)")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("D  Window sources: layer match vs agreement", loc="left", fontweight="bold")
ax.legend([plt.Line2D([], [], ls="", **sty_["ann"]), plt.Line2D([], [], ls="", **sty_["mk"])],
          ["Windows named by annotation", "Named by marker genes"], frameon=False, loc="upper center",
          bbox_to_anchor=(0.5, -0.3), ncol=1, fontsize=7, handletextpad=0.3)
fig.savefig(OUT)
print(OUT)
