"""Supplementary figure: HLCA label transfer to the 343-gene Xenium panel, recall per class against the authors'
labels, for three approaches. Journal width, dark labels. Inputs: vannan_pipeline/results/hlca_*_validation*.json."""
import sys, json
sys.path.insert(0, "/home/claude"); import figstyle; figstyle.apply(8)
import matplotlib.pyplot as plt

R = "/home/claude/vannan_pipeline/results"
a = json.load(open(f"{R}/hlca_offtheshelf_validation_2samples.json"))
b = json.load(open(f"{R}/hlca_panel_validation.json"))
S = [("Off-the-shelf CellTypist (2 samples)", a["coarse_accuracy"], a["per_class"], "#1f5fb0", "o"),
     ("Panel-restricted classifier", b["plain"]["xenium_accuracy"], b["plain"]["per_class"], "#d9541e", "s"),
     ("Panel-restricted, per-dataset z-score", b["zscore"]["xenium_accuracy"], b["zscore"]["per_class"], "#11966a", "D")]
classes = sorted(S[2][2], key=lambda k: S[2][2][k]["recall"])
fig, ax = plt.subplots(figsize=(5.2, 5.6))
for j, (lab, acc, pc, col, mk) in enumerate(S):
    ax.scatter([pc[c]["recall"] if c in pc else float("nan") for c in classes], [i + (j - 1) * 0.18 for i in range(len(classes))],
               s=22, color=col, marker=mk, label=f"{lab}; overall {acc:.0%}", zorder=3, edgecolor="white", lw=0.4)
ax.set_yticks(range(len(classes)), classes); ax.set_xlim(0, 1); ax.set_ylim(-0.7, len(classes) - 0.3)
ax.grid(axis="x", color=figstyle.GRID); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Recall against the authors' cell-type labels")
ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.4, 1.0), fontsize=7.2)
fig.savefig(f"{figstyle.OUTDIR}/figS_label_transfer.png")
print([round(s[1], 3) for s in S])
