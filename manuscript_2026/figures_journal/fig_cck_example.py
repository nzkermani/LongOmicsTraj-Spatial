"""Spatial example: CCK across the three DLPFC donors (manual-layer windows).
(a-c) CCK log-CP10k in one section per donor, each spot averaged with neighbours within two rings (display only),
with window boundaries; (d, e) upper-to-deep change of each donor's mean profile without and with relative centring,
with the hybrid threshold (k = 0.25); (f) probability of down->down per donor (moderated model) and for all donors
(joint bootstrap with centring re-estimated; lot_joint_agreement, LongOmicsTraj 0.99.5).
Inputs: data/dlpfc_mtx/<section>{.mtx,_genes.csv,_spots.csv}; dlpfc_out/lot (via dlpfc/topology_diagnostics.py);
results/dlpfc/dlpfc_probabilistic_agreement_model.csv, dlpfc_joint_agreement_package.csv.
Usage: python fig_cck_example.py OUT.png [GENE]"""
import os
import runpy
import sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
import matplotlib.pyplot as plt, matplotlib.tri as mtri, matplotlib.patheffects as pe
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(HERE, "..")
OUT = sys.argv[1] if len(sys.argv) > 1 else "cck_across_donors.png"; GENE = sys.argv[2] if len(sys.argv) > 2 else "CCK"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})
g = runpy.run_path(os.path.join(B, "dlpfc", "topology_diagnostics.py"), run_name="diag")
genes = list(g["genes"]); i = genes.index(GENE)
Dn, Dr = g["deltas"](g["M"], "none"), g["deltas"](g["M"], "relative")
Ln, Lr = g["labels"](Dn).loc[GENE], g["labels"](Dr).loc[GENE]
tn, tr = g["thr"](Dn)[i], g["thr"](Dr)[i]
mo = pd.read_csv(os.path.join(B, "results/dlpfc/dlpfc_probabilistic_agreement_model.csv")).set_index("object_id")
jt = pd.read_csv(os.path.join(B, "results/dlpfc/dlpfc_joint_agreement_package.csv")).set_index("object_id")
shared = jt.loc[GENE, "shared_label"]
sec = {"Donor1": "151507", "Donor2": "151669", "Donor3": "151673"}; donors = list(sec)
win = {"L1": 0, "L2": 0, "L3": 0, "L4": 1, "L5": 1, "L6": 1, "WM": 2}
S = {}
for d, s_ in sec.items():
    A = sp.csr_matrix(scipy.io.mmread(os.path.join(B, f"data/dlpfc_mtx/{s_}.mtx")))
    gl = pd.read_csv(os.path.join(B, f"data/dlpfc_mtx/{s_}_genes.csv")).gene.values
    s = pd.read_csv(os.path.join(B, f"data/dlpfc_mtx/{s_}_spots.csv"))
    if A.shape[0] != len(gl): A = A.T.tocsr()
    lib = np.asarray(A.sum(0)).ravel(); k = np.where(gl == GENE)[0][0]
    s["v"] = np.log1p(np.asarray(A[k].todense()).ravel() / lib * 1e4)
    s = s[s.layer.isin(win)].copy(); s["w"] = s.layer.map(win)
    s["x"], s["y"] = s.col.values * 0.5, -s.row.values * np.sqrt(3) / 2
    nb = cKDTree(s[["x", "y"]].values).query_ball_point(s[["x", "y"]].values, r=2.05)
    s["sm"] = [s.v.values[j].mean() for j in nb]; S[d] = s
allv = np.concatenate([S[d].sm.values for d in donors]); vmin, vmax = np.percentile(allv, [1, 99])
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1], hspace=0.45)
top = gs[0].subgridspec(1, 4, width_ratios=[1, 1, 1, 0.05], wspace=0.1); halo = [pe.withStroke(linewidth=2.2, foreground="white")]
letter = lambda ax, t, dx: ax.text(dx, 1.02, t, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
for k, d in enumerate(donors):
    s = S[d]; x, y = s.x.values, s.y.values; ax = fig.add_subplot(top[0, k])
    sc = ax.scatter(x, y, c=s.sm, s=2.4, cmap="viridis", vmin=vmin, vmax=vmax, linewidths=0, rasterized=True)
    tri = mtri.Triangulation(x, y); xy = np.c_[x, y]; tl = tri.triangles
    el = np.max([np.hypot(*(xy[tl[:, a]] - xy[tl[:, b]]).T) for a, b in ((0, 1), (1, 2), (0, 2))], axis=0); tri.set_mask(el > 1.6)
    ax.tricontour(tri, s.w.values.astype(float), levels=[0.5, 1.5], colors="white", linewidths=1.3)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(f"{d.replace('Donor', 'Donor ')}, section {sec[d]}"); letter(ax, "abc"[k], -0.06)
    for wv, nm in ((0, "upper"), (1, "deep"), (2, "WM")):
        q = s[s.w == wv]
        if len(q):
            i0 = np.argmin(np.hypot(q.x - q.x.median(), q.y - q.y.median()))
            ax.text(q.x.iloc[i0], q.y.iloc[i0], nm, fontsize=7, ha="center", va="center", path_effects=halo)
cb = fig.colorbar(sc, cax=fig.add_subplot(top[0, 3])); cb.set_label(f"${GENE}$, log(CP10k + 1),\nsmoothed")
bot = gs[1].subgridspec(1, 3, width_ratios=[1, 1, 1.1], wspace=0.72)
cols = {"Donor1": "#8a8a8a", "Donor2": "#d9541e", "Donor3": "#8a8a8a"}
for k, (D, th, lab, nm) in enumerate([(Dn, tn, Ln, "No centring"), (Dr, tr, Lr, "Relative centring")]):
    ax = fig.add_subplot(bot[0, k]); vals = [D[d][i][0] for d in donors]
    ax.bar(range(3), vals, color=[cols[d] for d in donors], width=0.6)
    ax.axhline(-th, color="k", ls="--", lw=0.8); ax.axhline(0, color="k", lw=0.6)
    ax.text(2.62, -th, f"$-${th:.2f}", fontsize=7, ha="left", va="center", clip_on=False)
    for j, (d, v) in enumerate(zip(donors, vals)):
        ax.text(j, v / 2, lab[d].replace("_", "→"), rotation=90, ha="center", va="center", fontsize=7, color="white")
    ax.set_xticks(range(3), ["1", "2", "3"]); ax.set_xlabel("Donor"); ax.set_xlim(-0.55, 2.55)
    lo = min(vals + [-th]) * 1.15; ax.set_ylim(lo, 0)
    if k == 0: ax.set_ylabel("Change, upper → deep\n(log scale)")
    else: ax.set_yticklabels([])
    ax.set_title(nm, loc="left"); letter(ax, "de"[k], -0.32 if k == 0 else -0.12)
ax = fig.add_subplot(bot[0, 2])
p = mo.loc[GENE]
probs = [p[f"p_top_{d}"] if p[f"top_{d}"] == shared else np.nan for d in donors] + [jt.loc[GENE, "p_shared"]]
ax.bar(range(4), np.nan_to_num(probs), color=["#1f5fb0"] * 3 + ["#0d366b"], width=0.6)
for j, v in enumerate(probs): ax.text(j, np.nan_to_num(v) + 0.02, "n.a." if np.isnan(v) else f"{v:.3f}", ha="center", fontsize=7)
ax.set_xticks(range(4), ["1", "2", "3", "All"]); ax.set_xlabel("Donor"); ax.set_ylim(0, 1.13); ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
ax.set_ylabel(f"Probability of {shared.replace('_', '→')}"); ax.set_title("Probabilistic OTS", loc="left"); letter(ax, "f", -0.42)
fig.savefig(OUT, dpi=250)
print(OUT, GENE, "none", [round(Dn[d][i][0], 3) for d in donors], list(Ln), "relative", [round(Dr[d][i][0], 3) for d in donors], list(Lr),
      "probs", [None if np.isnan(v) else round(v, 3) for v in probs])
