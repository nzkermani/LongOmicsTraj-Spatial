"""Shared journal style: figures drawn at final print size (Bioinformatics double column = 7.0 in),
dark text, 7.5-9 pt fonts, 300 dpi. Import and call apply() before plotting."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, DARK, GRID, BG = "#1a1a1a", "#3a3a3a", "#e3e3e3", "#ffffff"
WIDTH = 7.0          # inches, double column
OUTDIR = "/home/claude/figures_v3"


def apply(base=8):
    plt.rcParams.update({
        "font.size": base, "axes.titlesize": base + 0.5, "axes.labelsize": base,
        "xtick.labelsize": base - 0.5, "ytick.labelsize": base - 0.5, "legend.fontsize": base - 0.5,
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": DARK, "xtick.color": DARK,
        "ytick.color": DARK, "axes.titlecolor": INK, "axes.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": BG, "axes.facecolor": BG,
        "savefig.dpi": 300, "savefig.facecolor": BG, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    })
