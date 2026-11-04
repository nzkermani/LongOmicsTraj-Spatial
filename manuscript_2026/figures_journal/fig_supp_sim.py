"""Figure 7 (network simulation) and Figure S2 (centring simulation) from the simulation CSVs.
Usage (repository root): python simulation/make_sim_figures.py [results/simulation]"""
import sys, pandas as pd
sys.path.insert(0, "/home/claude"); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt
IN = "/home/claude/sim"; OUT = figstyle.OUTDIR
d = pd.read_csv(f"{IN}/sim_networks.csv"); d["design"] = d.nH.astype(str) + " v " + d.nD.astype(str)
BG, INK, MUT, GRID = "#ffffff", "#1a1a1a", "#3a3a3a", "#e3e3e3"
C = {"net": "#1f5fb0", "edge": "#d9541e", "pooled": "#11966a"}; MK = {"net": "o", "edge": "s", "pooled": "D"}
NAMES = {"net": "Donor-level network test", "edge": "Donor-level edge test", "pooled": "Pooled-cell test (DGCA)"}


def style(ax):
    ax.set_facecolor(BG); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    for s in ["left", "bottom"]: ax.spines[s].set_color("#3a3a3a")
    ax.tick_params(colors=MUT, labelsize=7, length=0)


fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.8)); fig.patch.set_facecolor(BG)
designs = ["3 v 3", "6 v 8", "10 v 10"]
for col, tau in enumerate([0.1, 0.25]):
    ax = axs[0, col]; style(ax); n = d[(d.delta == 0) & (d.tau == tau)]; lab = []
    for i, (dz, nc) in enumerate([(a, b) for a in designs for b in (150, 600)]):
        s = n[(n.design == dz) & (n.ncell == nc)]
        vals = {"net": (s.pA < 0.05).mean(), "edge": s.edge_any.mean(), "pooled": s.pooled_any.mean()}
        for j, k in enumerate(["net", "edge", "pooled"]):
            ax.bar(i + (j - 1) * 0.26, vals[k], 0.24, color=C[k], label=None if i else NAMES[k])
        lab.append(f"{dz.replace(' v ', 'v')}\n{nc}")
    ax.axhline(0.05, color=INK, lw=1, ls=(0, (3, 2))); ax.text(5.6, 0.07, "5%", fontsize=7, color=INK, ha="right")
    ax.set_xticks(range(6)); ax.set_xticklabels(lab, fontsize=7); ax.set_xlabel("Donors (healthy v disease), cells per donor", fontsize=7.5, color=INK); ax.set_ylim(0, 1.05)
    ax.set_title(f"A{col+1}  No rewiring, τ = {tau}", fontsize=8, loc="left", color=INK, fontweight="bold")
    ax.set_ylabel("Replicates with any call", fontsize=7.5, color=INK)
fig.legend(*axs[0, 0].get_legend_handles_labels(), fontsize=7, frameon=False, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.03))
for col, dz in enumerate(["6 v 8", "10 v 10"]):
    ax = axs[1, col]; style(ax)
    s = d[(d.design == dz) & (d.ncell == 600) & (d.tau == 0.25)]
    g = s.groupby("delta").agg(net=("pA", lambda x: (x < 0.05).mean()), edge=("edge_recall", "mean"),
                               pooled=("pooled_recall", "mean"), pfdp=("pooled_fdp", "mean"))
    for k, lbl in [("net", "Network test: power"), ("edge", "Edge test: recall"), ("pooled", "Pooled test: recall")]:
        ax.plot(g.index, g[k], color=C[k], lw=2, marker=MK[k], ms=5, label=lbl, mec=BG)
    ax.plot(g.index[1:], g.pfdp[1:], color=C["pooled"], lw=1.5, ls=(0, (3, 2)), label="Pooled test: false-discovery proportion")
    ax.set_ylim(0, 1.05); ax.set_xticks([0, 0.25, 0.5, 1]); ax.set_xlabel("Rewiring strength δ", fontsize=7.5, color=INK)
    ax.set_title(f"B{col+1}  Rewiring, {dz} donors, 600 cells", fontsize=8, loc="left", color=INK, fontweight="bold")
fig.legend(*axs[1, 0].get_legend_handles_labels(), fontsize=7, frameon=False, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.06))
fig.tight_layout(h_pad=1.5); fig.savefig(f"{OUT}/figS_simulation_networks.png")

c = pd.read_csv(f"{IN}/sim_centring.csv")
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.7), sharey=True); fig.patch.set_facecolor(BG)
CC = {"none": "#555555", "median": "#d9541e", "relative": "#1f5fb0"}; M2 = {"none": "s", "median": "D", "relative": "o"}
for ax, fu in zip(axs, [0.5, 0.75, 0.9]):
    style(ax); s = c[(c.frac_up == fu) & (c.donor2_offset == 0.5)]
    for k in ["none", "median", "relative"]:
        t = s[s.centred == k]
        ax.plot(t.pi_changing, t.accuracy, color=CC[k], lw=2, marker=M2[k], ms=5, mec=BG,
                label={"none": "No centring", "median": "Median centring", "relative": "Relative centring"}[k])
    ax.set_title(f"{int(fu*100)}% of changes upward", fontsize=8, loc="left", color=INK, fontweight="bold")
    ax.set_xlabel("Fraction of genes changing", fontsize=7.5, color=INK); ax.set_ylim(0, 1)
axs[0].set_ylabel("Topology accuracy vs truth", fontsize=7.5, color=INK); axs[0].legend(fontsize=7, frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig(f"{OUT}/figS_simulation_centring.png")
print("written")
