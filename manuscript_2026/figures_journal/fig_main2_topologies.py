"""Depth topologies by donor under no, median and relative centring; cross-donor reproducibility;
fate of the median-centring flat->up genes. Journal width (7 in), dark labels.
(Full draft Figure 4; Bioinformatics version Figure 2.)"""
import sys
import numpy as np, pandas as pd
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "dlpfc")
OUT = sys.argv[1] if len(sys.argv) > 1 else "fig_topologies_centring.png"
INK, DARK, GRID, BG = figstyle.INK, figstyle.DARK, figstyle.GRID, figstyle.BG
ORDER = ["up_up", "flat_up", "down_up", "up_flat", "flat_flat", "down_flat", "up_down", "flat_down", "down_down"]
COL = {"up_up": "#0d366b", "flat_up": "#2f78d6", "down_up": "#8dbcf2", "up_flat": "#11966a",
       "flat_flat": "#cfcdc6", "down_flat": "#7fcfae", "up_down": "#f0a382", "flat_down": "#d9541e",
       "down_down": "#8a300c"}
CEN = [("none", "No centring"), ("median", "Median centring"), ("relative", "Relative centring")]
O = {c: pd.read_csv(f"{L}/ots_{c}_hybrid.csv", index_col=0) for c, _ in CEN}
R = {c: pd.read_csv(f"{L}/threshold_sensitivity_1000_{c}_hybrid.csv").iloc[0] for c, _ in CEN}

fig = plt.figure(figsize=(7.0, 7.0))
gs = fig.add_gridspec(4, 3, height_ratios=[1, 0.32, 1.25, 0.42], hspace=0.72, wspace=0.18)
for i, (c, title) in enumerate(CEN):
    ax = fig.add_subplot(gs[0, i])
    t = pd.DataFrame({d: O[c][d].value_counts(normalize=True) for d in O[c].columns}).T \
          .reindex(columns=ORDER, fill_value=0).fillna(0)
    left = np.zeros(len(t))
    for k in ORDER:
        ax.barh([s.replace("Donor", "Donor ") for s in t.index], t[k], left=left, color=COL[k], edgecolor=BG, lw=0.6)
        left += t[k].values
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_xlabel("Fraction of genes")
    ax.set_title(f"{'ABC'[i]}  {title}", loc="left", fontweight="bold")
    ax.tick_params(axis="y", length=0)
    if i: ax.set_yticklabels([])
lax = fig.add_subplot(gs[1, :]); lax.axis("off")
lax.legend([Patch(color=COL[k]) for k in ORDER], [k.replace("_", "→") for k in ORDER], ncol=5, frameon=False,
           loc="center", title="Topology (upper→deep, deep→white matter)", title_fontsize=7.5, fontsize=7.5,
           handlelength=1.2, columnspacing=1.2)

bot = gs[2, :].subgridspec(1, 2, width_ratios=[1.75, 1], wspace=0.42)
ax = fig.add_subplot(bot[0, 0])
x = np.arange(3); cols = ["#8dbcf2", "#d9541e", "#1f5fb0"]
ax.bar(x, [R[c].same_all3 for c, _ in CEN], 0.55, color=cols, edgecolor=BG)
for k, (c, _) in enumerate(CEN):
    r = R[c]
    ax.plot([k - 0.33, k + 0.33], [r.null_mean, r.null_mean], color=INK, lw=1.4)
    ax.plot([k - 0.33, k + 0.33], [r.null_max, r.null_max], color=INK, lw=1, ls=(0, (2, 2)))
    ax.text(k, max(r.same_all3, r.null_max) + 0.015,
            f"{r.same_all3:.0%}\nκ = {r.fleiss_kappa:.2f}, z = {r.z:.1f}\np = {r.p:.3f}", ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(x, [t for _, t in CEN]); ax.set_ylim(0, 0.8); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True)
ax.set_ylabel("Same topology in all three donors")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
ax.set_title("D  Cross-donor reproducibility", loc="left", fontweight="bold")
ax.text(-0.45, 0.79, "Black lines: permutation null\nmean (solid) and maximum (dashed)", fontsize=7, ha="left", va="top", color=DARK)
ax.tick_params(axis="x", length=0)

ax = fig.add_subplot(bot[0, 1])
sh = lambda d: d[(d.iloc[:, 0] == d.iloc[:, 1]) & (d.iloc[:, 1] == d.iloc[:, 2])].iloc[:, 0]
fu = sh(O["median"]); fu = fu[fu == "flat_up"].index
rel = O["relative"].loc[fu]
cat = np.where((rel == "flat_up").all(axis=1), "flat→up",
               np.where((rel == "flat_flat").all(axis=1), "flat→flat", "differ"))
order = ["flat→flat", "flat→up", "differ"]
vc = pd.Series(cat).value_counts().reindex(order).fillna(0)
ax.barh(vc.index, vc.values, color=["#cfcdc6", "#2f78d6", "#8dbcf2"], edgecolor=BG)
for j, v in enumerate(vc.values):
    ax.text(v + 1.5, j, f"{int(v)}", va="center", fontsize=7.5)
ax.invert_yaxis(); ax.set_xlabel("Genes"); ax.tick_params(axis="y", length=0); ax.set_xlim(0, max(vc.values) * 1.25)
ax.set_title(f"E  {len(fu)} genes flat→up in all\ndonors after median centring", loc="left", fontweight="bold")
# the relative-centring labels shown in E are explained in the caption (differ: not the same in all donors)
# F: how many donors share each gene's OTS (relative centring, consensus-GASTON windows)
Lr = O["relative"]; nun = Lr.nunique(axis=1)
parts = [("Same OTS in all three donors", (nun == 1).mean(), "#1f5fb0", "white"),
         ("Same in two of three", (nun == 2).mean(), "#8dbcf2", INK),
         ("All differ", (nun == 3).mean(), "#cfcdc6", INK)]
print("F:", [(t, round(v, 4)) for t, v, *_ in parts])
ax = fig.add_subplot(gs[3, :]); left = 0
for t, v, c, tc in parts:
    ax.barh([0], [v], left=left, color=c, edgecolor=BG, lw=0.8, height=0.6)
    ax.text(left + v / 2, 0, f"{t}\n{v:.0%}" if v > 0.15 else f"All differ\n{v:.0%}", ha="center", va="center", fontsize=7.5, color=tc)
    left += v
ax.set_xlim(0, 1); ax.set_ylim(-0.45, 0.75); ax.set_yticks([])
ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "25%", "50%", "75%", "100%"]); ax.set_xlabel("Fraction of the 1,929 genes")
for sp in ("left", "top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("F  Most disagreement is partial: 91% of genes share an OTS in at least two donors",
             loc="left", fontweight="bold")
fig.savefig(OUT)
print(OUT, len(fu), vc.to_dict())
