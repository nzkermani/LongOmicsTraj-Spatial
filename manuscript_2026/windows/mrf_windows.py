"""
Label-free, marker-anchored depth windows with a Potts Markov random field.

For each section:
  features  : z-scored marker scores for upper (L1-L3), deep (L4-L6) and white matter, plus optionally the
              consensus-GASTON depth (oriented pia -> WM by myelin genes, which uses no annotation);
  emission  : Gaussian per class with diagonal covariance, fitted by EM;
  prior     : Potts model on the Visium hexagonal neighbourhood (penalty BETA per disagreeing neighbour);
  inference : iterated conditional modes (ICM), initialised from argmax of the marker scores.
Classes are defined by markers, so 'deep' means the same thing in every section. Manual layers are NOT used;
they are read only afterwards, to report agreement (ARI) as an evaluation.

Markers were fixed before looking at labels (canonical cortical layer markers) and kept if detected in >= 10% of
spots: upper HPCAL1 CARTPT LAMP5 CALB1 CUX2; deep DIRAS2 PCP4 RORB TLE4; WM MBP PLP1 CNP MOBP MAG CLDN11.

Usage: python mrf_windows.py OUT_CSV BETA USE_DEPTH(0/1)
Output CSV columns: barcode, section, label (L1 = upper, L5 = deep, WM), for lot_prepare.py WINDOW_SOURCE=<csv>.
"""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score

OUT, BETA, USE_DEPTH = sys.argv[1], float(sys.argv[2]), sys.argv[3] == "1"
import os
POOLED = os.environ.get("POOLED", "0") == "1"
SHARED = os.environ.get("SHARED", "0") == "1"      # one emission model (class means/sds) fitted across all sections      # standardise marker scores across all sections, not per section
DROP = os.environ.get("DROP", "")                   # crop test: remove spots of this manual window (upper/deep/WM)
DATA, RG = "data/dlpfc", "dlpfc_out/results_gaston"
MARK = {"upper": ["HPCAL1", "CARTPT", "LAMP5", "CALB1", "CUX2"],
        "deep": ["DIRAS2", "PCP4", "RORB", "TLE4"],
        "WM": ["MBP", "PLP1", "CNP", "MOBP", "MAG", "CLDN11"]}
CLASSES = ["upper", "deep", "WM"]; CODE = {"upper": "L1", "deep": "L5", "WM": "WM"}
SECS = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
        "151673", "151674", "151675", "151676"]
HEX = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]


def neighbours(row, col):
    idx = {(r, c): i for i, (r, c) in enumerate(zip(row, col))}
    return [[idx[(r + dr, c + dc)] for dr, dc in HEX if (r + dr, c + dc) in idx] for r, c in zip(row, col)]


def icm(F, nb, beta, z, mu, sd):
    nll = 0.5 * (((F[:, None, :] - mu[None]) / sd[None]) ** 2).sum(2) + np.log(sd).sum(1)[None]
    new = z.copy()
    for i in np.random.default_rng(0).permutation(len(z)):
        pen = np.array([sum(new[j] != k for j in nb[i]) for k in range(3)])
        new[i] = np.argmin(nll[i] + beta * pen)
    return new


ABSENT = os.environ.get("ABSENT", "0") == "1"
ABSENT_CLASSES = os.environ.get("ABSENT_CLASSES", "upper,deep,WM").split(",")   # classes eligible for pruning   # drop a class from a section if its called spots lack that class's marker level


def prune_absent(F, nb, beta, z, mu, sd):
    """Keep class k in this section only if the median of its own marker score among the spots called k is
    closer to the shared class-k level than to the next class's level on that score; otherwise reassign."""
    allowed = np.ones(3, bool)
    for k in range(3):
        m = z == k
        if m.sum() == 0:
            allowed[k] = False; continue
        if CLASSES[k] not in ABSENT_CLASSES:
            continue
        own = np.median(F[m, k])
        others = [mu[j, k] for j in range(3) if j != k]
        if abs(own - mu[k, k]) > abs(own - max(others)):
            allowed[k] = False
    if allowed.all():
        return z
    nll = 0.5 * (((F[:, None, :] - mu[None]) / sd[None]) ** 2).sum(2) + np.log(sd).sum(1)[None]
    nll[:, ~allowed] = np.inf
    z = np.argmin(nll, 1)
    for _ in range(10):
        new = z.copy()
        for i in np.random.default_rng(0).permutation(len(z)):
            pen = np.array([sum(new[j] != k for j in nb[i]) for k in range(3)])
            new[i] = np.argmin(nll[i] + beta * pen)
        if (new == z).all():
            break
        z = new
    return z


def fit_shared(Fs, nbs, beta, iters=15):
    zs = [np.argmax(F[:, :3], 1) for F in Fs]
    for _ in range(iters):
        allF, allz = np.vstack(Fs), np.concatenate(zs)
        mu = np.array([allF[allz == k].mean(0) for k in range(3)]); sd = np.array([allF[allz == k].std(0) + 1e-3 for k in range(3)])
        new = [icm(F, nb, beta, z, mu, sd) for F, nb, z in zip(Fs, nbs, zs)]
        if all((a == b).all() for a, b in zip(new, zs)):
            break
        zs = new
    if ABSENT:
        zs = [prune_absent(F, nb, beta, z, mu, sd) for F, nb, z in zip(Fs, nbs, zs)]
    return zs


def fit(F, nb, beta, iters=15):
    z = np.argmax(F[:, :3], 1)                                   # init: strongest marker score
    for _ in range(iters):
        mu = np.array([F[z == k].mean(0) if (z == k).sum() > 5 else F.mean(0) for k in range(3)])
        sd = np.array([F[z == k].std(0) + 1e-3 if (z == k).sum() > 5 else F.std(0) for k in range(3)])
        nll = 0.5 * (((F[:, None, :] - mu[None]) / sd[None]) ** 2).sum(2) + np.log(sd).sum(1)[None]
        new = z.copy()
        for i in np.random.default_rng(0).permutation(len(z)):   # ICM sweep
            pen = np.array([sum(new[j] != k for j in nb[i]) for k in range(3)])
            new[i] = np.argmin(nll[i] + beta * pen)
        if (new == z).all():
            break
        z = new
    return z


def load(s):
    a = ad.read_h5ad(f"{DATA}/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    man = np.array([{"Layer1": 0, "Layer2": 0, "Layer3": 0, "Layer4": 1, "Layer5": 1, "Layer6": 1, "WM": 2}.get(str(x), -1)
                    for x in a.obs["Region"].values[keep]])
    sel = np.ones(keep.sum(), bool)
    if DROP:
        sel = man != CLASSES.index(DROP)
    g = list(a.var_names)
    raw = {k: np.asarray(Xn[:, [g.index(x) for x in MARK[k]]].todense())[sel] for k in CLASSES}
    return a, keep, sel, man[sel], raw

DATASETS = {s: load(s) for s in SECS}
if POOLED:   # gene-wise mean/sd over all spots of all sections, then class-score mean/sd over all sections
    REF = {k: (np.vstack([DATASETS[s][4][k] for s in SECS]).mean(0), np.vstack([DATASETS[s][4][k] for s in SECS]).std(0) + 1e-6) for k in CLASSES}
    allsc = np.vstack([np.column_stack([((DATASETS[s][4][k] - REF[k][0]) / REF[k][1]).mean(1) for k in CLASSES]) for s in SECS])
    SC_MU, SC_SD = allsc.mean(0), allsc.std(0)

FEAT = {}
for s in SECS:
    a, keep, sel, man, raw = DATASETS[s]
    if POOLED:
        F = np.column_stack([((raw[k] - REF[k][0]) / REF[k][1]).mean(1) for k in CLASSES])
        F = (F - SC_MU) / SC_SD
    else:
        F = np.column_stack([((raw[k] - raw[k].mean(0)) / (raw[k].std(0) + 1e-6)).mean(1) for k in CLASSES])
        F = (F - F.mean(0)) / F.std(0)
    if USE_DEPTH:
        r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
        assert (r["barcodes"] == np.array(a.obs_names)[keep]).all()
        dd = r["depth"][sel]   # depth in [0, 1] from the full section; not re-standardised, so a cropped section keeps its scale
        F = np.column_stack([F, (dd - 0.5) / 0.29])
    nb = neighbours(a.obs["array_row"].values[keep][sel], a.obs["array_col"].values[keep][sel])
    FEAT[s] = (F, nb)
if SHARED:
    ZS = dict(zip(SECS, fit_shared([FEAT[s][0] for s in SECS], [FEAT[s][1] for s in SECS], BETA)))
else:
    ZS = {s: fit(FEAT[s][0], FEAT[s][1], BETA) for s in SECS}
rows, stats = [], []
for s in SECS:
    a, keep, sel, man, raw = DATASETS[s]; z = ZS[s]
    bcs = np.array(a.obs_names)[keep][sel]
    rows.append(pd.DataFrame({"barcode": bcs, "section": s, "label": [CODE[CLASSES[k]] for k in z]}))
    # evaluation only: agreement with manual layers grouped into the same three windows
    ok = man >= 0
    stats.append(dict(section=s, ari=round(adjusted_rand_score(man[ok], z[ok]), 3),
                      acc=round((man[ok] == z[ok]).mean(), 3),
                      frac=" ".join(f"{c}:{(z == i).mean():.2f}" for i, c in enumerate(CLASSES)),
                      **({f"called_{DROP}": round((z == CLASSES.index(DROP)).mean(), 3)} if DROP else {})))
    print(stats[-1], flush=True)
pd.concat(rows).to_csv(OUT, index=False)
S = pd.DataFrame(stats); S.to_csv(OUT.replace(".csv", "_eval.csv"), index=False)
extra = f", spots wrongly called {DROP}: median {S['called_' + DROP].median():.3f}, max {S['called_' + DROP].max():.3f}" if DROP else ""
print(f"BETA={BETA} depth={USE_DEPTH} pooled={POOLED} shared={SHARED} absent={ABSENT} drop={DROP or '-'}: median ARI {S.ari.median():.3f}, median accuracy {S.acc.median():.3f}{extra}")
