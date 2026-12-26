"""Figure 1 (revision): official GASTON only, lowest-loss (default) versus consensus restart, per section."""
import sys, json, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "dlpfc", "gaston_rules_log.jsonl")
OUT = sys.argv[1] if len(sys.argv) > 1 else "fig1_restart_selection.png"
ORANGE, AQUA, INK, MUTED, GRID = "#d9541e", "#11966a", "#1a1a1a", "#3a3a3a", "#d6d6d6"
plt.rcParams.update({"axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "axes.axisbelow": True})
ORDER = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
         "151673", "151674", "151675", "151676"]
gst = {}
for l in open(LOG):
    if l.startswith("{"):
        r = json.loads(l); gst.setdefault(r["sample"], {})[r["rule"]] = r
SER = [("GASTON, lowest loss (default)", ORANGE, "min_loss"), ("GASTON, consensus restart", AQUA, "consensus")]
rho = {k: [gst[s][k]["spearman_depth_vs_layer"] for s in ORDER] for _, _, k in SER}
ari = {k: [gst[s][k]["ari"] for s in ORDER] for _, _, k in SER}
fig, axs = plt.subplots(2, 1, figsize=(7.0, 4.4), sharex=True)
x = np.arange(len(ORDER)); w = 0.36
for k, (lab, col, key) in enumerate(SER):
    axs[0].bar(x + (k - 0.5) * (w + 0.02), rho[key], w, color=col, label=lab)
    axs[1].bar(x + (k - 0.5) * (w + 0.02), ari[key], w, color=col)
axs[0].set_ylabel("Depth vs layer order (ρ)"); axs[0].set_ylim(-0.2, 1.08); axs[0].axhline(0, color=MUTED, lw=0.8)
axs[1].set_ylabel("ARI vs manual layers"); axs[1].set_ylim(0, 0.75)
for a in axs:
    for b in (3.5, 7.5):
        a.axvline(b, color="#8a8a8a", lw=0.9, ls=(0, (3, 2)))
for xx, lab in ((1.5, "Donor 1"), (5.5, "Donor 2"), (9.5, "Donor 3")):
    axs[1].text(xx, 0.70, lab, ha="center", color=INK, fontsize=8, fontweight="bold")
axs[1].set_xticks(x, ORDER, rotation=45, ha="right")
axs[0].legend(frameon=False, loc="lower left", ncol=2, fontsize=7.5, bbox_to_anchor=(0, 1.0), borderaxespad=0)
# Sections are nested in three donors, so no section-level test is shown (descriptive medians only).
axs[0].set_title(f"Depth coordinate: median ρ default {np.median(rho['min_loss']):.2f}, consensus "
                 f"{np.median(rho['consensus']):.2f}", loc="left", fontsize=8.5, color=INK, pad=18)
axs[1].set_title(f"Layer annotation: median ARI default {np.median(ari['min_loss']):.2f}, consensus "
                 f"{np.median(ari['consensus']):.2f}", loc="left", fontsize=8.5, color=INK)
fig.tight_layout(); fig.savefig(OUT); print(OUT, np.median(rho['min_loss']), np.median(rho['consensus']), np.median(ari['min_loss']), np.median(ari['consensus']))
