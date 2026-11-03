"""Figures for the DLPFC benchmark report (static PNGs)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

RES = "dlpfc_out/results"
FIG = "dlpfc_out/figures"
BLUE, ORANGE = "#2a78d6", "#eb6834"          # validated categorical slots 1-2
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "axes.axisbelow": True})

step12 = [json.loads(l) for l in open(f"{RES}/step12_log.jsonl") if l.startswith("{")]
order = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
         "151673", "151674", "151675", "151676"]
by = {r["sample"]: r for r in step12}

# ---- Fig 1: annotation ARI per section -------------------------------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 3.8), gridspec_kw=dict(width_ratios=[2.2, 1]))
x = np.arange(len(order)); w = 0.38
a1.bar(x - w / 2 - 0.01, [by[s]["ari_depth"] for s in order], w, color=BLUE,
       label="Depth + segmentation (spatial)")
a1.bar(x + w / 2 + 0.01, [by[s]["ari_kmeans"] for s in order], w, color=ORANGE,
       label="k-means on same PCs (non-spatial)")
a1.set_xticks(x, order, rotation=45, ha="right"); a1.set_ylabel("ARI vs manual layers")
for xx, lab in ((1.5, "Donor 1"), (5.5, "Donor 2"), (9.5, "Donor 3")):
    a1.text(xx, 0.68, lab, ha="center", color=MUTED, fontsize=9)
for b in (3.5, 7.5):
    a1.axvline(b, color=GRID, lw=1)
a1.set_ylim(0, 0.72); a1.legend(frameon=False, loc="lower left", fontsize=8.5, ncol=2,
                                bbox_to_anchor=(0, 0.995))
a1.set_title("Layer annotation accuracy per section", loc="left", color=INK, pad=28)
a2.bar(range(len(order)), [by[s]["spearman_depth_vs_layer"] for s in order], 0.7, color=BLUE)
a2.set_xticks(range(len(order)), [s[-2:] for s in order]); a2.set_ylim(0, 1)
a2.set_ylabel("Spearman ρ"); a2.set_xlabel("section (last 2 digits)")
a2.set_title("Depth vs true layer order", loc="left", color=INK, pad=28)
fig.tight_layout(); fig.savefig(f"{FIG}/fig1_annotation.png", dpi=150); plt.close(fig)

# ---- Fig 2: depth maps for a good and a weak section ------------------------
LAYERS = ["L1", "L2", "L3", "L4", "L5", "L6", "WM"]
LPAL = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
fig, ax = plt.subplots(2, 3, figsize=(11, 7.2))
for row, s in enumerate(("151673", "151675")):
    r = np.load(f"{RES}/{s}_depth.npz", allow_pickle=True)
    xy = r["xy"]; xs, ys = xy[:, 0], -xy[:, 1]
    tcol = [LPAL[LAYERS.index(t)] if t in LAYERS else "#dddddd" for t in r["truth"]]
    ax[row, 0].scatter(xs, ys, c=tcol, s=3, linewidths=0)
    ax[row, 0].set_title(f"{s}: manual layers (L1 light → WM dark)", fontsize=9.5, loc="left")
    sc = ax[row, 1].scatter(xs, ys, c=r["depth"], s=3, linewidths=0, cmap="viridis")
    ax[row, 1].set_title(f"learned depth (ρ = {by[s]['spearman_depth_vs_layer']:.2f})",
                         fontsize=9.5, loc="left")
    names = r["names"][r["domain"]]
    icol = [LPAL[LAYERS.index(t)] if t in LAYERS else "#dddddd" for t in names]
    ax[row, 2].scatter(xs, ys, c=icol, s=3, linewidths=0)
    ax[row, 2].set_title(f"inferred layers (ARI = {by[s]['ari_depth']:.2f})", fontsize=9.5, loc="left")
    for a in ax[row]:
        a.set_aspect("equal"); a.axis("off")
fig.text(0.01, 0.01, "Inferred domains are coloured by their majority manual label "
         "(naming only). Bottom row: a section where the depth fit folds back on itself.",
         fontsize=8.5, color=MUTED)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f"{FIG}/fig2_depth_maps.png", dpi=150); plt.close(fig)

# ---- Fig 3: calibration ----------------------------------------------------
d = json.load(open(f"{RES}/step34_pairs.json")); rows = d["rows"]
types = ["adjacent", "~300 um apart", "between donors"]
rng = np.random.default_rng(0)
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
for a, key, lab in ((axs[0], "similarity_disattenuated", "Network similarity (disattenuated)"),
                    (axs[1], "empirical_rate", "Differential-edge rate (empirical null)")):
    data = [[r[key] for r in rows if r["type"] == t] for t in types]
    a.boxplot(data, widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=2),
              boxprops=dict(color=MUTED), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
    for i, v in enumerate(data):
        a.scatter(i + 1 + rng.uniform(-0.15, 0.15, len(v)), v, s=10, color=BLUE, alpha=0.55,
                  linewidths=0)
    a.set_xticks([1, 2, 3], [f"{t}\n(n={len(v)})" for t, v in zip(types, data)])
    a.set_title(lab, loc="left", color=INK)
    # pairwise two-sided Mann-Whitney U tests, drawn as brackets
    top = max(max(v) for v in data); span = top - min(min(v) for v in data)
    for k, (i, j) in enumerate(((0, 1), (1, 2), (0, 2))):
        p = mannwhitneyu(data[i], data[j], alternative="two-sided").pvalue
        y = top + span * (0.07 + 0.11 * k); h = span * 0.025
        a.plot([i + 1, i + 1, j + 1, j + 1], [y, y + h, y + h, y], color=MUTED, lw=1)
        txt = f"p = {p:.2g}" if p >= 1e-3 else f"p = {p:.1e}"
        a.text((i + j) / 2 + 1, y + h * 1.4, txt, ha="center", va="bottom", fontsize=8.5,
               color=INK)
    a.set_ylim(top=top + span * 0.45)
axs[0].axhline(1, color=MUTED, ls="--", lw=1)
axs[0].text(3.45, 1.0, "= self", color=MUTED, fontsize=8, va="center")
fig.text(0.01, 0.01, "Each point = one section pair × depth window (L3, L5, L6, WM "
         "where present in both; L4 too thin to form a window). 150 shared HVGs.\n"
         "p: two-sided Mann–Whitney U. Points share sections, so they are not fully "
         "independent; treat p-values as approximate.", fontsize=8.5, color=MUTED)
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(f"{FIG}/fig3_calibration.png", dpi=150); plt.close(fig)
print("figures written")
