"""Figures for the DLPFC benchmark, version 2 (official GASTON + consensus)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, wilcoxon

BASE = "dlpfc_out"
RG, RO, FIG = f"{BASE}/results_gaston", f"{BASE}/results", f"{BASE}/figures_v2"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"     # validated categorical slots 1-3
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "axes.axisbelow": True})
ORDER = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
         "151673", "151674", "151675", "151676"]
own = {json.loads(l)["sample"]: json.loads(l) for l in open(f"{RO}/step12_log.jsonl") if l.startswith("{")}
gst = {}
for l in open(f"{RG}/log.jsonl"):
    if l.startswith("{"):
        r = json.loads(l); gst.setdefault(r["sample"], {})[r["rule"]] = r
SERIES = [("Own re-implementation", BLUE, lambda s: own[s]["ari_depth"], lambda s: own[s]["spearman_depth_vs_layer"]),
          ("GASTON, lowest loss (default)", ORANGE, lambda s: gst[s]["min_loss"]["ari"],
           lambda s: gst[s]["min_loss"]["spearman_depth_vs_layer"]),
          ("GASTON, consensus restart", AQUA, lambda s: gst[s]["consensus"]["ari"],
           lambda s: gst[s]["consensus"]["spearman_depth_vs_layer"])]

# ---- Fig 1: depth order and ARI per section, three methods ---------------
fig, axs = plt.subplots(2, 1, figsize=(12, 6.6), sharex=True)
x = np.arange(len(ORDER)); w = 0.26
for k, (lab, col, fa, fr) in enumerate(SERIES):
    axs[0].bar(x + (k - 1) * (w + 0.01), [fr(s) for s in ORDER], w, color=col, label=lab)
    axs[1].bar(x + (k - 1) * (w + 0.01), [fa(s) for s in ORDER], w, color=col)
axs[0].set_ylabel("Depth vs layer order (ρ)"); axs[0].set_ylim(-0.2, 1.08)
axs[1].set_ylabel("ARI vs manual layers"); axs[1].set_ylim(0, 0.75)
axs[0].axhline(0, color=MUTED, lw=0.8)
for a in axs:
    for b in (3.5, 7.5):
        a.axvline(b, color=GRID, lw=1)
for xx, lab in ((1.5, "Donor 1"), (5.5, "Donor 2"), (9.5, "Donor 3")):
    axs[1].text(xx, 0.70, lab, ha="center", color=MUTED, fontsize=9)
axs[1].set_xticks(x, ORDER, rotation=45, ha="right")
axs[0].legend(frameon=False, loc="lower left", ncol=3, fontsize=9, bbox_to_anchor=(0, 1.0))
med = lambda f: np.median([f(s) for s in ORDER])
pr = wilcoxon([SERIES[2][3](s) for s in ORDER], [SERIES[1][3](s) for s in ORDER]).pvalue
pa = wilcoxon([SERIES[2][2](s) for s in ORDER], [SERIES[1][2](s) for s in ORDER]).pvalue
axs[0].set_title(f"Depth coordinate: median ρ own {med(SERIES[0][3]):.2f}, GASTON default "
                 f"{med(SERIES[1][3]):.2f}, consensus {med(SERIES[2][3]):.2f} "
                 f"(consensus vs default, Wilcoxon p = {pr:.3f})", loc="left", fontsize=10,
                 color=INK, pad=26)
axs[1].set_title(f"Layer annotation: median ARI {med(SERIES[0][2]):.2f} / {med(SERIES[1][2]):.2f} / "
                 f"{med(SERIES[2][2]):.2f} (consensus vs default, p = {pa:.2f})", loc="left",
                 fontsize=10, color=INK)
fig.tight_layout(); fig.savefig(f"{FIG}/fig1_methods_per_section.png", dpi=150); plt.close(fig)

# ---- Fig 2: restart landscape (loss vs correctness) -----------------------
fig, axs = plt.subplots(3, 4, figsize=(12.5, 8.4), sharey=True)
for a, s in zip(axs.ravel(), ORDER):
    d = json.load(open(f"{RG}/{s}_restarts.json"))
    L = np.array([r["loss"] for r in d]); R = np.array([r["rho"] for r in d])
    a.scatter(L, R, s=14, color=MUTED, alpha=0.6, linewidths=0, label="restart")
    for rule, col, mk in (("min_loss", ORANGE, "s"), ("consensus", AQUA, "D")):
        sd = gst[s][rule]["seed"]
        a.scatter(L[sd], R[sd], s=60, color=col, marker=mk, edgecolor="white", lw=1.2, zorder=3)
    c = spearmanr(L, R)[0]
    a.set_title(f"{s}  corr(loss, ρ) = {c:+.2f}", fontsize=9, loc="left")
    a.set_ylim(0, 1.05); a.tick_params(labelsize=7.5)
for a in axs[:, 0]:
    a.set_ylabel("|ρ| depth vs layers", fontsize=9)
for a in axs[-1]:
    a.set_xlabel("final training loss", fontsize=9)
h = [plt.Line2D([], [], marker="o", ls="", color=MUTED, label="restart (30 per section)"),
     plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="picked by lowest loss (GASTON default)"),
     plt.Line2D([], [], marker="D", ls="", color=AQUA, label="picked by consensus")]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=9)
fig.suptitle("Lower training loss does not mean a more faithful depth map", x=0.01, ha="left",
             fontsize=12, color=INK)
fig.tight_layout(rect=(0, 0.04, 1, 0.97)); fig.savefig(f"{FIG}/fig2_restart_landscape.png", dpi=150)
plt.close(fig)

# ---- Fig 3: depth maps, default vs consensus ------------------------------
LAYERS = ["L1", "L2", "L3", "L4", "L5", "L6", "WM"]
LPAL = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
fig, ax = plt.subplots(2, 3, figsize=(11, 7.4))
for row, s in enumerate(("151673", "151676")):
    rl = np.load(f"{RG}/{s}_min_loss_depth.npz", allow_pickle=True)
    rc = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
    xy = rc["xy"]; xs, ys = xy[:, 0], -xy[:, 1]
    tcol = [LPAL[LAYERS.index(t)] if t in LAYERS else "#dddddd" for t in rc["truth"]]
    ax[row, 0].scatter(xs, ys, c=tcol, s=3, linewidths=0)
    ax[row, 0].set_title(f"{s}: manual layers (L1 light → WM dark)", fontsize=9.5, loc="left")
    for col, (r, rule, lab) in enumerate(((rl, "min_loss", "GASTON default"), (rc, "consensus", "consensus"))):
        ax[row, col + 1].scatter(xs, ys, c=r["depth"], s=3, linewidths=0, cmap="viridis")
        g = gst[s][rule]
        ax[row, col + 1].set_title(f"{lab}: ρ = {g['spearman_depth_vs_layer']:.2f}, ARI = {g['ari']:.2f}",
                                   fontsize=9.5, loc="left")
    for a in ax[row]:
        a.set_aspect("equal"); a.axis("off")
fig.text(0.01, 0.01, "Isodepth from official GASTON (30 restarts). Same software; only the "
         "rule for choosing among restarts differs.", fontsize=8.5, color=MUTED)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f"{FIG}/fig3_depth_maps.png", dpi=150); plt.close(fig)

# ---- Fig 4: calibration with donor-level permutation p-values -------------
rows = json.load(open(f"{RG}/consensus_step34_pairs.json"))["rows"]
perm = json.load(open(f"{RG}/consensus_step5_permutation.json"))
types = ["adjacent", "~300 um apart", "between donors"]
rng = np.random.default_rng(0)
fig, a = plt.subplots(figsize=(7.5, 4.6))
data = [[r["similarity_disattenuated"] for r in rows if r["type"] == t] for t in types]
a.boxplot(data, widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=2),
          boxprops=dict(color=MUTED), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
for i, v in enumerate(data):
    a.scatter(i + 1 + rng.uniform(-0.15, 0.15, len(v)), v, s=10, color=BLUE, alpha=0.55, linewidths=0)
a.set_xticks([1, 2, 3], [f"{t}\n(n={len(v)})" for t, v in zip(types, data)])
a.axhline(1, color=MUTED, ls="--", lw=1); a.text(3.3, 1.012, "1 = self", color=MUTED, fontsize=8, va="bottom", ha="left")
top = max(max(v) for v in data); span = top - min(min(v) for v in data)
p_all = perm["all windows"]
for k, (i, j, txt) in enumerate(((0, 1, f"p = {p_all['p_adjacent']:.3f} (27 pairings)"),
                                  (0, 2, f"within vs between donors: p = {p_all['p_donor']:.4f} "
                                         f"(5,775 partitions)"))):
    y = top + span * (0.08 + 0.13 * k); h = span * 0.025
    a.plot([i + 1, i + 1, j + 1, j + 1], [y, y + h, y + h, y], color=MUTED, lw=1)
    a.text((i + j) / 2 + 1, y + h * 1.4, txt, ha="center", va="bottom", fontsize=8.5, color=INK)
a.set_ylim(top=top + span * 0.42)
a.set_ylabel("Network similarity (disattenuated)")
a.set_title("Cross-sample network similarity, consensus depth windows", loc="left", color=INK)
per = "; ".join(f"{w} p = {perm[w]['p_donor']:.2g}" for w in ("L3", "L5", "L6", "WM") if w in perm)
fig.text(0.01, 0.01, f"Exact donor-level permutation tests (sections as units).\nPer window, within vs "
         f"between donors: {per}.", fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(f"{FIG}/fig4_calibration.png", dpi=150); plt.close(fig)
print("v2 figures written")
