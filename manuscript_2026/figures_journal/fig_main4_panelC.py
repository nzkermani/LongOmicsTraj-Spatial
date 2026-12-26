"""Figure 4, panel C revised (Dec 2026 review): per-donor POSTN correlations in alveolar fibroblasts with each
patient's less- and more-fibrotic cores connected, and the paired difference (more minus less fibrotic, mean with
95% t CI, paired t test) in each panel title. Panels A-B are kept from the existing figure image, because the
per-cell-type similarity matrices they are drawn from are not in this repository; the new panel C replaces the old
one below them.
Usage: python fig_main4_panelC.py FIG4_IN.png FIG4_OUT.png"""
import os
import sys

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle  # noqa: E402
figstyle.apply(8)
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
E = pd.read_csv(os.path.join(HERE, "..", "results", "fibrosis", "postn_edges_per_donor.csv"))
E["patient"] = E.unit.str.replace("_LF", "", regex=False).str.replace("_MF", "", regex=False)
INK, DARK, GRID = figstyle.INK, figstyle.DARK, figstyle.GRID
BLUE, ORANGE, LORANGE, PAIR = "#1f5fb0", "#d9541e", "#f0a382", "#9a9a9a"
CUT_Y = 1300          # last row of panels A-B kept from the existing image (blank band 1255-1472)


def paired(col):
    w = E[E.group != "healthy"].pivot(index="patient", columns="group", values=col).dropna()
    d = w["more fibrotic"] - w["less fibrotic"]
    ci = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=d.std(ddof=1) / np.sqrt(len(d)))
    return w, d.mean(), ci, stats.ttest_rel(w["more fibrotic"], w["less fibrotic"]).pvalue


def panel_c(width_in):
    fig = plt.figure(figsize=(width_in, 3.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.0], wspace=0.35, left=0.1, right=0.99, top=0.66, bottom=0.1)
    for j, (col, lab, q) in enumerate((("POSTN_COL3A1", "POSTN–COL3A1", 0.003), ("POSTN_COL1A1", "POSTN–COL1A1", 0.02))):
        ax = fig.add_subplot(gs[0, j])
        h = E.loc[E.group == "healthy", col].values
        ax.scatter(np.linspace(-0.14, 0.14, len(h)), h, s=18, color=BLUE, edgecolor="white", lw=0.5, zorder=3)
        ax.plot([-0.25, 0.25], [h.mean()] * 2, color=INK, lw=1.3)
        w, md, ci, p = paired(col)
        for _, r in w.iterrows():
            ax.plot([1, 2], [r["less fibrotic"], r["more fibrotic"]], color=PAIR, lw=0.8, zorder=2)
        ax.scatter(np.ones(len(w)), w["less fibrotic"], s=18, color=LORANGE, edgecolor="white", lw=0.5, zorder=3)
        ax.scatter(np.full(len(w), 2), w["more fibrotic"], s=18, color=ORANGE, edgecolor="white", lw=0.5, zorder=3)
        for xx, g in ((1, "less fibrotic"), (2, "more fibrotic")):
            ax.plot([xx - 0.25, xx + 0.25], [w[g].mean()] * 2, color=INK, lw=1.3)
        ax.axhline(0, color=DARK, lw=0.7)
        ax.set_xticks(range(3), ["H", "LF", "MF"]); ax.set_xlim(-0.5, 2.5)
        ax.set_ylim(-0.12, 0.36); ax.grid(axis="y", color=GRID); ax.set_axisbelow(True); ax.tick_params(axis="x", length=0)
        ax.set_title(f"{lab}, q = {q}\nMF − LF {md:+.2f}, p = {p:.2f}\n(95% CI {ci[0]:+.2f} to {ci[1]:+.2f})",
                     fontsize=7.5, loc="left")
        print(col, len(w), round(md, 3), np.round(ci, 3), round(p, 3))
        if j == 0:
            ax.set_ylabel("Correlation per donor\n(alveolar fibroblasts)")
            ax.text(0, 1.5, "C  Edges passing donor-level FDR; lines join each patient's two cores", transform=ax.transAxes,
                    fontsize=8.5, fontweight="bold")
        else:
            ax.set_yticklabels([])
    ax = fig.add_subplot(gs[0, 2]); ax.axis("off")
    ax.text(0.05, 0.5, "H: healthy (6 donors)\nLF: less-fibrotic core\nMF: more-fibrotic core\n(8 patients, paired)\nBlack bar: group mean",
            fontsize=7.5, va="center")
    return fig


def main(fin, fout):
    top = Image.open(fin).convert("RGB")
    W = top.size[0]
    fig = panel_c(7.0)
    tmp = fout + ".panelC.png"
    fig.savefig(tmp, dpi=W / 7.0, bbox_inches=None)
    plt.close(fig)
    c = Image.open(tmp).convert("RGB")
    c = c.resize((W, round(c.size[1] * W / c.size[0])))
    GAP = 60   # white space between panel B and the new panel C
    out = Image.new("RGB", (W, CUT_Y + GAP + c.size[1]), "white")
    out.paste(top.crop((0, 0, W, CUT_Y)), (0, 0)); out.paste(c, (0, CUT_Y + GAP))
    out.save(fout)
    os.remove(tmp)
    print("wrote", fout, out.size)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
