"""Figure 2 at print size (7 in wide, about 4.7 in tall): depth topologies by donor under no, median and relative
centring (A-C); cross-donor reproducibility (D); donors sharing an OTS (E); reliability of probabilistic OTS in
simulation with 3 and 8 subjects per group (F, G). The fate of the median-centring flat->up genes is drawn as
Supplementary Figure S8 (second output). Usage: python fig_main2_print.py FIG2.png FIGS8.png"""
import sys
import numpy as np, pandas as pd
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "dlpfc")
OUT = sys.argv[1] if len(sys.argv) > 1 else "fig_topologies_centring.png"
OUT_S8 = sys.argv[2] if len(sys.argv) > 2 else "figS8_median_flat_up.png"
INK, DARK, GRID, BG = figstyle.INK, figstyle.DARK, figstyle.GRID, figstyle.BG
ORDER = ["up_up", "flat_up", "down_up", "up_flat", "flat_flat", "down_flat", "up_down", "flat_down", "down_down"]
COL = {"up_up": "#0d366b", "flat_up": "#2f78d6", "down_up": "#8dbcf2", "up_flat": "#11966a",
       "flat_flat": "#cfcdc6", "down_flat": "#7fcfae", "up_down": "#f0a382", "flat_down": "#d9541e",
       "down_down": "#8a300c"}
CEN = [("none", "No centring"), ("median", "Median centring"), ("relative", "Relative centring")]
O = {c: pd.read_csv(f"{L}/ots_{c}_hybrid.csv", index_col=0) for c, _ in CEN}
R = {c: pd.read_csv(f"{L}/threshold_sensitivity_1000_{c}_hybrid.csv").iloc[0] for c, _ in CEN}

fig = plt.figure(figsize=(7.0, 8.9))

fig = plt.figure(figsize=(7.0, 4.75))
gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.26, 1.6], hspace=0.62)
top = gs[0].subgridspec(1, 3, wspace=0.12)
for i, (c, title) in enumerate(CEN):
    ax = fig.add_subplot(top[0, i])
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
lax = fig.add_subplot(gs[1]); lax.axis("off")
lax.legend([Patch(color=COL[k]) for k in ORDER], [k.replace("_", "→") for k in ORDER], ncol=9, frameon=False,
           loc="center", fontsize=7, handlelength=1.0, handletextpad=0.35, columnspacing=0.75)
bot = gs[2].subgridspec(1, 4, width_ratios=[1.45, 0.95, 1, 1], wspace=0.62)
# D: reproducibility
ax = fig.add_subplot(bot[0, 0])
x = np.arange(3); cols = ["#8dbcf2", "#d9541e", "#1f5fb0"]
ax.bar(x, [R[c].same_all3 for c, _ in CEN], 0.6, color=cols, edgecolor=BG)
for k, (c, _) in enumerate(CEN):
    r = R[c]
    ax.plot([k - 0.36, k + 0.36], [r.null_mean, r.null_mean], color=INK, lw=1.4)
    ax.plot([k - 0.36, k + 0.36], [r.null_max, r.null_max], color=INK, lw=1, ls=(0, (2, 2)))
    ax.text(k, max(r.same_all3, r.null_max) + 0.015, f"{r.same_all3:.0%}",
            ha="center", va="bottom", fontsize=7, linespacing=1.05)
    print("D", c, round(r.same_all3, 4), round(r.fleiss_kappa, 3), round(r.z, 2), round(r.p, 4), round(r.null_mean, 3), round(r.null_max, 3))
ax.set_xticks(x, ["None", "Median", "Relative"]); ax.set_xlabel("Centring"); ax.set_ylim(0, 0.8)
ax.grid(axis="y", color=GRID); ax.set_axisbelow(True)
ax.set_ylabel("Same OTS in all three donors")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}")); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
ax.set_title("D  Reproducibility", loc="left", fontweight="bold"); ax.tick_params(axis="x", length=0)
# E: how many donors share each gene's OTS (relative centring)
Lr = O["relative"]; nun = Lr.nunique(axis=1)
parts = [((nun == 1).mean(), "#1f5fb0"), ((nun == 2).mean(), "#8dbcf2"), ((nun == 3).mean(), "#cfcdc6")]
print("E:", [round(v, 4) for v, _ in parts])
ax = fig.add_subplot(bot[0, 1])
ax.bar([0, 1, 2], [v for v, _ in parts], color=[c for _, c in parts], width=0.68)
for j, (v, _) in enumerate(parts): ax.text(j, v + 0.012, f"{v * 100:.0f}", ha="center", va="bottom", fontsize=7)
ax.set_xticks([0, 1, 2], ["3", "2", "0"]); ax.set_xlabel("Donors sharing it"); ax.set_xlim(-0.6, 2.6)
ax.set_ylim(0, 0.58); ax.set_yticks([0, 0.25, 0.5], ["0", "25", "50"]); ax.set_ylabel("Fraction of genes (%)")
ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)
ax.set_title("E  Shared OTS", loc="left", fontweight="bold")
# F, G: reliability in simulation (noise SD 0.3; 3 and 8 subjects per group)
SIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "simulation")
bn = pd.read_csv(f"{SIM}/sim_ots_probabilities_bins.csv"); sm = pd.read_csv(f"{SIM}/sim_ots_probabilities_summary.csv")
SD = 0.3
sty = {"model": ("#1f5fb0", "o", "-", "Model"), "bootstrap": ("#d9541e", "s", "--", "Bootstrap"), "hard": ("#555555", "X", "", "Hard")}
for k, (NS, letter) in enumerate([(3, "F"), (8, "G")]):
    bb = bn[(bn.subjects == NS) & (bn.noise_sd == SD)].groupby(["method", "bin"])[["n", "sum_conf", "hits"]].sum().reset_index()
    ax = fig.add_subplot(bot[0, k + 2]); ax.grid(color=GRID); ax.set_axisbelow(True); ece = {}
    ax.plot([0, 1], [0, 1], color="#888888", lw=0.8, ls=":", zorder=1)
    for m in ("hard", "model", "bootstrap"):
        d = bb[(bb.method == m) & (bb.n >= 50)]; c, mk, ls, nm = sty[m]
        e = sm[(sm.subjects == NS) & (sm.noise_sd == SD) & (sm.method == m)].iloc[0]
        ax.plot(d.sum_conf / d.n, d.hits / d.n, color=c, marker=mk, ls=ls or "none", ms=3.8, lw=1.1, label=nm)
        ece[m] = e.ece_mean
        print(letter, m, "ECE", round(e.ece_mean, 3))
    print(letter, "ECE for caption:", {m: round(v, 2) for m, v in ece.items()})
    ax.set_xlim(0, 1.03); ax.set_ylim(0, 1.03); ax.set_aspect("equal")
    ax.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"]); ax.set_yticks([0, 0.5, 1.0], ["0", "0.5", "1"])
    ax.set_xlabel("Predicted probability")
    if k == 0: ax.set_ylabel("Observed frequency")
    ax.set_title(f"{letter}  {NS} subjects", loc="left", fontweight="bold")
h, l = ax.get_legend_handles_labels()
fig.legend(h, l, loc="lower right", bbox_to_anchor=(0.985, -0.045), ncol=3, frameon=False, fontsize=7, handlelength=1.5, columnspacing=1.0)
fig.savefig(OUT)
plt.close(fig)

# Supplementary Figure S8: the 137 genes median centring labels flat->up in all donors, under relative centring
sh = lambda d: d[(d.iloc[:, 0] == d.iloc[:, 1]) & (d.iloc[:, 1] == d.iloc[:, 2])].iloc[:, 0]
fu = sh(O["median"]); fu = fu[fu == "flat_up"].index
rel = O["relative"].loc[fu]
cat = np.where((rel == "flat_up").all(axis=1), "flat→up", np.where((rel == "flat_flat").all(axis=1), "flat→flat", "differ"))
order = ["flat→flat", "flat→up", "differ"]
vc = pd.Series(cat).value_counts().reindex(order).fillna(0)
fig, ax = plt.subplots(figsize=(3.5, 1.9))
ax.barh(vc.index, vc.values, color=["#cfcdc6", "#2f78d6", "#8dbcf2"], edgecolor=BG)
for j, v in enumerate(vc.values): ax.text(v + 1.5, j, f"{int(v)}", va="center", fontsize=7.5)
ax.invert_yaxis(); ax.set_xlabel("Genes"); ax.tick_params(axis="y", length=0); ax.set_xlim(0, max(vc.values) * 1.25)
ax.set_ylabel("OTS under relative centring")
fig.savefig(OUT_S8); plt.close(fig)
print(OUT, OUT_S8, len(fu), vc.to_dict())
