"""Figure: LongOmicsTraj depth topologies on DLPFC, uncentred vs median-centred windows."""
import re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = "dlpfc_out"
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
ORDER = ["up_up", "flat_up", "down_up", "up_flat", "flat_flat", "down_flat", "up_down", "flat_down", "down_down"]
# sequential-ish palette per topology family (validated categorical slots where possible)
COL = {"up_up": "#0d366b", "flat_up": "#3987e5", "down_up": "#9ec5f4", "up_flat": "#1baf7a",
       "flat_flat": "#d9d7d0", "down_flat": "#8fd6b9", "up_down": "#f3b49a", "flat_down": "#eb6834",
       "down_down": "#9e3a12"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
fig = plt.figure(figsize=(14, 5.0)); gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.1, 1], wspace=0.55)
for i, (d, title) in enumerate((("lot", "Uncentred windows"), ("lot_c", "Median-centred windows"))):
    o = pd.read_csv(f"{B}/{d}/ots_by_donor.csv")
    t = pd.crosstab(o["group"], o["topology_label"], normalize="index").reindex(columns=ORDER, fill_value=0)
    ax = fig.add_subplot(gs[i]); left = np.zeros(len(t))
    for c in ORDER:
        ax.barh(t.index, t[c], left=left, color=COL[c], edgecolor="white", lw=1, label=c); left += t[c].values
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel("fraction of genes")
    ax.set_title(title, loc="left", color=INK)
    if i == 1:
        ax.legend(ncol=1, fontsize=7.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
ax = fig.add_subplot(gs[2])
rows = []
for d, lab in (("lot", "original\nuncentred"), ("lot_matched", "matched\nuncentred"),
               ("lot_c", "original\ncentred"), ("lot_matched_c", "matched\ncentred")):
    txt = open(f"{B}/{d}/run_log.txt").read()
    m = re.search(r"Same OTS in all 3 donors: ([\d.]+) \(null median ([\d.]+), max ([\d.]+); p = ([\d.]+)\); Fleiss kappa = ([\d.]+)", txt)
    rows.append((lab, *map(float, m.groups())))
x = np.arange(len(rows))
ax.bar(x, [r[1] for r in rows], 0.55, color=["#9ec5f4", "#9ec5f4", "#2a78d6", "#2a78d6"], edgecolor="white")
for k, r in enumerate(rows):
    ax.plot([k - 0.3, k + 0.3], [r[2], r[2]], color=INK, lw=1.5)
    ax.plot([k - 0.3, k + 0.3], [r[3], r[3]], color=INK, lw=1, ls=":")
    ax.text(k, r[1] + 0.01, f"κ={r[5]:.2f}\np={r[4]:.3f}", ha="center", fontsize=8, color=INK)
ax.set_xticks(x, [r[0] for r in rows], fontsize=8.5); ax.set_ylim(0, 0.42)
ax.set_ylabel("genes with the same topology in all 3 donors")
ax.set_title("Cross-donor reproducibility", loc="left", color=INK)
ax.text(-0.45, 0.405, "solid line: null median   dotted: null max", fontsize=7.5, color=MUTED, ha="left")
fig.suptitle("LongOmicsTraj depth topologies on DLPFC (windows: upper → deep → white matter)",
             x=0.01, ha="left", fontsize=12, color=INK)
fig.text(0.01, 0.01, "Donor 2 showed a window-wide upper→deep shift in 95% of genes; centring each "
         "section×window profile on its median removes it. Null: window order shuffled within sections "
         "(200 permutations).\nMyelin genes (MBP, MOBP, PLP1, CNP) are up_up in all donors in every setting.",
         fontsize=8, color=MUTED)
fig.subplots_adjust(left=0.06, right=0.99, top=0.84, bottom=0.2); fig.savefig(f"{B}/figures_v2/fig5_longomicstraj_depth.png", dpi=150)
print("ok")
