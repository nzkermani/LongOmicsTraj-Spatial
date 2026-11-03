"""Figure 4 (revision): depth topologies by donor under no, median and relative centring;
cross-donor reproducibility (1,000 permutations); fate of median-centring flat_up genes."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
L = "dlpfc_out/lot"
OUT = "dlpfc_out/figures_v2/fig4_depth_topologies_centring.png"
BG, INK, MUTED, GRID = "#fcfcfb", "#1f1f1e", "#6b6a64", "#e6e5e0"
ORDER = ["up_up", "flat_up", "down_up", "up_flat", "flat_flat", "down_flat", "up_down", "flat_down", "down_down"]
COL = {"up_up": "#0d366b", "flat_up": "#3987e5", "down_up": "#9ec5f4", "up_flat": "#1baf7a",
       "flat_flat": "#d9d7d0", "down_flat": "#8fd6b9", "up_down": "#f3b49a", "flat_down": "#eb6834",
       "down_down": "#9e3a12"}
CEN = [("none", "No centring"), ("median", "Median centring"), ("relative", "Relative centring")]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.facecolor": BG, "figure.facecolor": BG})
O = {c: pd.read_csv(f"{L}/ots_{c}_hybrid.csv", index_col=0) for c, _ in CEN}
R = {c: pd.read_csv(f"{L}/threshold_sensitivity_1000_{c}_hybrid.csv").iloc[0] for c, _ in CEN}

fig = plt.figure(figsize=(13, 7.4))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.62, wspace=0.42)
for i, (c, title) in enumerate(CEN):
    ax = fig.add_subplot(gs[0, i])
    t = pd.DataFrame({d: O[c][d].value_counts(normalize=True) for d in O[c].columns}).T.reindex(columns=ORDER, fill_value=0).fillna(0)
    left = np.zeros(len(t))
    for k in ORDER:
        ax.barh(t.index, t[k], left=left, color=COL[k], edgecolor=BG, lw=1, label=k.replace("_", "→"))
        left += t[k].values
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel("Fraction of genes")
    ax.set_title(f"{'ABC'[i]}. {title}", loc="left", color=INK, fontsize=10)
    ax.tick_params(length=0)
fig.axes[2].legend(fontsize=7.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5),
                   title="upper→deep, deep→WM", title_fontsize=7.5)

# D: reproducibility
ax = fig.add_subplot(gs[1, 0:2])
x = np.arange(3); cols = ["#9ec5f4", "#eb6834", "#2a78d6"]
ax.bar(x, [R[c].same_all3 for c, _ in CEN], 0.5, color=cols, edgecolor=BG)
for k, (c, _) in enumerate(CEN):
    r = R[c]
    ax.plot([k - 0.32, k + 0.32], [r.null_mean, r.null_mean], color=INK, lw=1.6)
    ax.plot([k - 0.32, k + 0.32], [r.null_max, r.null_max], color=INK, lw=1, ls=(0, (2, 2)))
    ax.text(k, max(r.same_all3, r.null_max) + 0.015, f"{r.same_all3:.0%}\nκ = {r.fleiss_kappa:.2f}, z = {r.z:.1f}\np = {r.p:.3f}",
            ha="center", va="bottom", fontsize=8, color=INK)
ax.set_xticks(x, [t for _, t in CEN]); ax.set_ylim(0, 0.72); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True)
ax.set_ylabel("Genes with the same topology\nin all three donors")
ax.set_title("D. Cross-donor reproducibility (hybrid k = 0.25; 1,000 window-order permutations)", loc="left", color=INK, fontsize=10)
ax.text(2.45, 0.69, "solid: null mean   dashed: null max", fontsize=7.5, color=MUTED, ha="right")
ax.tick_params(length=0)

# E: median flat_up genes under relative centring
ax = fig.add_subplot(gs[1, 2])
sh = lambda d: d[(d.iloc[:, 0] == d.iloc[:, 1]) & (d.iloc[:, 1] == d.iloc[:, 2])].iloc[:, 0]
fu = sh(O["median"]); fu = fu[fu == "flat_up"].index
rel = O["relative"].loc[fu]
cat = np.where((rel == "flat_up").all(axis=1), "flat→up (all donors)",
               np.where((rel == "flat_flat").all(axis=1), "flat→flat (all donors)", "mixed"))
vc = pd.Series(cat).value_counts().reindex(["flat→flat (all donors)", "flat→up (all donors)", "mixed"]).fillna(0)
ax.barh(vc.index, vc.values, color=["#d9d7d0", "#3987e5", "#9ec5f4"], edgecolor=BG)
for j, v in enumerate(vc.values):
    ax.text(v + 2, j, f"{int(v)}", va="center", fontsize=8.5, color=INK)
ax.invert_yaxis(); ax.set_xlabel("Genes"); ax.tick_params(length=0)
ax.set_title(f"E. The {len(fu)} genes median centring calls\nflat→up in all donors, under relative centring",
             loc="left", color=INK, fontsize=10, pad=24)
ax.text(0, 1.025, "mostly housekeeping genes, e.g. RPS8, HMGN2, PSMB2, H3F3A", transform=ax.transAxes, fontsize=7.5, color=MUTED)
fig.suptitle("Figure 4. Depth topologies across donors: relative centring removes donor 2's offset and keeps the shared fall into white matter",
             x=0.01, ha="left", fontsize=11, color=INK)
fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor=BG)
print(OUT, len(fu), vc.to_dict())
