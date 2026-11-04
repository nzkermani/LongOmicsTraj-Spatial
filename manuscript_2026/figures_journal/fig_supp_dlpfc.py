"""Supplementary DLPFC figures at journal width (7 in), dark labels: restart landscape (loss vs depth fidelity),
depth maps under the two selection rules, and network calibration. Same data and logic as
dlpfc_pipeline/make_figures_v2.py (Figures 2, 3 and 5 of the full draft)."""
import sys, json
import numpy as np
sys.path.insert(0, "/home/claude"); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

RG = "/home/claude/dlpfc_pipeline/results_gaston"; OUT = figstyle.OUTDIR
INK, DARK, GRID = figstyle.INK, figstyle.DARK, figstyle.GRID
BLUE, ORANGE, AQUA, GREY = "#1f5fb0", "#d9541e", "#11966a", "#8a8a8a"
ORDER = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
         "151673", "151674", "151675", "151676"]
gst = {}
for l in open(f"{RG}/log.jsonl"):
    if l.startswith("{"):
        r = json.loads(l); gst.setdefault(r["sample"], {})[r["rule"]] = r

# restart landscape
fig, axs = plt.subplots(3, 4, figsize=(7.0, 6.0), sharey=True)
for a, s in zip(axs.ravel(), ORDER):
    d = json.load(open(f"{RG}/{s}_restarts.json"))
    L = np.array([r["loss"] for r in d]); R = np.array([r["rho"] for r in d])
    a.scatter(L, R, s=9, color=GREY, linewidths=0)
    for rule, col, mk in (("min_loss", ORANGE, "s"), ("consensus", AQUA, "D")):
        sd = gst[s][rule]["seed"]
        a.scatter(L[sd], R[sd], s=34, color=col, marker=mk, edgecolor="white", lw=0.8, zorder=3)
    a.set_title(f"{s}\ncorr(loss, ρ) = {spearmanr(L, R)[0]:+.2f}", fontsize=7.5, loc="left")
    a.set_ylim(0, 1.05); a.tick_params(labelsize=6.5); a.grid(color=GRID); a.set_axisbelow(True)
    a.xaxis.set_major_locator(plt.MaxNLocator(3))
for a in axs[:, 0]:
    a.set_ylabel("|ρ|, depth vs layers")
for a in axs[-1]:
    a.set_xlabel("Final training loss")
h = [plt.Line2D([], [], marker="o", ls="", color=GREY, label="Restart (30 per section)"),
     plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="Lowest loss (GASTON default)"),
     plt.Line2D([], [], marker="D", ls="", color=AQUA, label="Consensus")]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=0.8, w_pad=0.6)
fig.savefig(f"{OUT}/figS_restart_landscape.png"); plt.close(fig)

# depth maps
LAYERS = ["L1", "L2", "L3", "L4", "L5", "L6", "WM"]
LPAL = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
fig, ax = plt.subplots(2, 3, figsize=(7.0, 4.9))
for row, s in enumerate(("151673", "151676")):
    rl = np.load(f"{RG}/{s}_min_loss_depth.npz", allow_pickle=True)
    rc = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
    xy = rc["xy"]; xs, ys = xy[:, 0], -xy[:, 1]
    ax[row, 0].scatter(xs, ys, c=[LPAL[LAYERS.index(t)] if t in LAYERS else "#dddddd" for t in rc["truth"]], s=1.2, linewidths=0)
    ax[row, 0].set_title(f"{s}: manual layers\n(L1 light → white matter dark)", fontsize=7.5, loc="left")
    for col, (r, rule, lab) in enumerate(((rl, "min_loss", "Lowest loss (default)"), (rc, "consensus", "Consensus"))):
        sc = ax[row, col + 1].scatter(xs, ys, c=r["depth"], s=1.2, linewidths=0, cmap="viridis")
        g = gst[s][rule]
        ax[row, col + 1].set_title(f"{lab}\nρ = {g['spearman_depth_vs_layer']:.2f}, ARI = {g['ari']:.2f}", fontsize=7.5, loc="left")
    for a in ax[row]:
        a.set_aspect("equal"); a.axis("off")
cb = fig.colorbar(sc, ax=ax, shrink=0.5, pad=0.02); cb.set_label("Isodepth (pia → white matter)"); cb.ax.tick_params(labelsize=6.5)
fig.savefig(f"{OUT}/figS_depth_maps.png"); plt.close(fig)

# network calibration
rows = json.load(open(f"{RG}/consensus_step34_pairs.json"))["rows"]
perm = json.load(open(f"{RG}/consensus_step5_permutation.json"))
types = ["adjacent", "~300 um apart", "between donors"]; names = ["Adjacent", "About 300 µm apart", "Different donors"]
rng = np.random.default_rng(0)
fig, a = plt.subplots(figsize=(4.6, 3.6))
data = [[r["similarity_disattenuated"] for r in rows if r["type"] == t] for t in types]
a.boxplot(data, widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=1.8),
          boxprops=dict(color=DARK), whiskerprops=dict(color=DARK), capprops=dict(color=DARK))
for i, v in enumerate(data):
    a.scatter(i + 1 + rng.uniform(-0.15, 0.15, len(v)), v, s=8, color=BLUE, linewidths=0, alpha=0.8)
a.set_xticks([1, 2, 3], [f"{t}\n(n = {len(v)})" for t, v in zip(names, data)])
a.axhline(1, color=DARK, ls="--", lw=0.8); a.text(3.45, 1.006, "1 = self", fontsize=7, va="bottom", ha="right")
top = max(max(v) for v in data); span = top - min(min(v) for v in data); p_all = perm["all windows"]
for k, (i, j, txt) in enumerate(((0, 1, f"p = {p_all['p_adjacent']:.3f}"), (0, 2, f"p = {p_all['p_donor']:.4f}"))):
    y = top + span * (0.08 + 0.14 * k); hh = span * 0.025
    a.plot([i + 1, i + 1, j + 1, j + 1], [y, y + hh, y + hh, y], color=DARK, lw=0.9)
    a.text((i + j) / 2 + 1, y + hh * 1.4, txt, ha="center", va="bottom", fontsize=7.5)
a.set_ylim(top=top + span * 0.45); a.grid(axis="y", color=GRID); a.set_axisbelow(True); a.tick_params(axis="x", length=0)
a.set_ylabel("Network similarity (disattenuated)")
fig.savefig(f"{OUT}/figS_network_calibration.png"); plt.close(fig)
print("done", {w: perm[w]["p_donor"] for w in ("L3", "L5", "L6", "WM") if w in perm})
