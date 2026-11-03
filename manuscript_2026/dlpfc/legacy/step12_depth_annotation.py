"""
DLPFC steps 1-2: unsupervised depth coordinate, then layer annotation by
segmenting along depth.

Step 1 (depth): a GASTON-style isodepth (tanh MLP, warm-started from the
most spatially structured smoothed PC; label-free), re-implemented here (NOT the official
GASTON package). A small network d(x, y) -> scalar is trained jointly with
h(d) -> top principal components, so d becomes a 1-D coordinate that best
explains expression. Differences from GASTON: PCA on log-normalised highly
variable genes instead of GLM-PCA; fewer random restarts (CPU-only).
Orientation (pia -> white matter) is set with myelin markers MOBP/MBP/PLP1,
not with the manual labels.

Step 2 (annotation): bin spots along d, then split the binned PC profile into
K piecewise-linear segments by dynamic programming (as in Belayer/GASTON).
K = number of annotated layers in that section (as Belayer/GASTON also do).
Evaluation only: ARI vs the manual layers, and vs a non-spatial baseline
(k-means on the same PCs).
"""
import sys, json
import numpy as np
import anndata as ad
import scipy.sparse as sp
import torch
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

DATA = "data/dlpfc"
OUT = "dlpfc_out/results"
N_HVG, N_BINS, EPOCHS, RESTARTS = 2000, 70, 6000, 3
torch.set_num_threads(2)


def load(sample):
    a = ad.read_h5ad(f"{DATA}/{sample}_filtered_feature_bc_matrix.h5ad")
    # manual layer labels from the h5ad 'Region' column (the separate
    # 151509_truth.txt on Zenodo is blank; Region matches truth.txt elsewhere)
    reg = [str(r) for r in a.obs["Region"].values]
    lab = np.array(["NA" if r in ("nan", "") else r.replace("Layer", "L") for r in reg])
    K = len(set(lab) - {"NA"})          # number of annotated layers
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel()
    keep = lib > 0
    X, lib, lab = X[keep], lib[keep], lab[keep]
    xy = np.asarray(a.obsm["spatial"], float)[keep]
    Xn = sp.diags(1e4 / lib) @ X
    Xn.data = np.log1p(Xn.data)
    return dict(sample=sample, genes=np.array(a.var_names), X=Xn.tocsr(),
                xy=xy, truth=lab, K=K, barcodes=np.array(a.obs_names)[keep])


def hvg_pcs(Xn, n_hvg, n_pc):
    mean = np.asarray(Xn.mean(0)).ravel()
    sq = np.asarray(Xn.multiply(Xn).mean(0)).ravel()
    var = sq - mean**2
    idx = np.argsort(var)[::-1][:n_hvg]
    M = Xn[:, idx].toarray()
    M = (M - M.mean(0)) / (M.std(0) + 1e-8)
    pcs = PCA(n_components=n_pc, random_state=0).fit_transform(M)
    return pcs / pcs.std(0)          # each PC on equal footing


def mlp(i, o):
    return torch.nn.Sequential(torch.nn.Linear(i, 20), torch.nn.Tanh(),
                               torch.nn.Linear(20, 20), torch.nn.Tanh(),
                               torch.nn.Linear(20, o))


def warm_target(xy, pcs, k=30):
    """Label-free warm start: the spatially smoothed PC with the most
    spatial structure (largest smoothed/raw variance ratio)."""
    from sklearn.neighbors import NearestNeighbors
    _, idx = NearestNeighbors(n_neighbors=k).fit(xy).kneighbors(xy)
    sm = pcs[idx].mean(1)
    w = sm[:, np.argmax(sm.var(0) / pcs.var(0))]
    return (w - w.mean()) / w.std()


def isodepth(xy, pcs, seed):
    torch.manual_seed(seed)
    S = torch.tensor((xy - xy.mean(0)) / xy.std(), dtype=torch.float32)
    A = torch.tensor(pcs, dtype=torch.float32)
    f_d, f_h = mlp(2, 1), mlp(1, A.shape[1])
    T = torch.tensor(warm_target(xy, pcs)[:, None], dtype=torch.float32)
    o = torch.optim.Adam(f_d.parameters(), lr=1e-2)
    for _ in range(800):                                  # warm start of d
        o.zero_grad(); l = ((f_d(S) - T) ** 2).mean(); l.backward(); o.step()
    opt = torch.optim.Adam(list(f_d.parameters()) + list(f_h.parameters()), lr=1e-3)
    for _ in range(EPOCHS):
        opt.zero_grad()
        loss = ((f_h(f_d(S)) - A) ** 2).mean()
        loss.backward(); opt.step()
    with torch.no_grad():
        return f_d(S).numpy().ravel(), float(loss)


def segment(d, Y, K, nb):
    """Piecewise-linear DP segmentation of multi-output Y along d (binned)."""
    edges = np.quantile(d, np.linspace(0, 1, nb + 1))
    which = np.clip(np.searchsorted(edges, d, side="right") - 1, 0, nb - 1)
    xb = np.array([d[which == k].mean() for k in range(nb)])
    Yb = np.array([Y[which == k].mean(0) for k in range(nb)])
    cost = np.full((nb + 1, nb + 1), np.inf)
    for a in range(nb):
        for b in range(a + 2, nb + 1):
            Xd = np.c_[np.ones(b - a), xb[a:b]]
            coef, *_ = np.linalg.lstsq(Xd, Yb[a:b], rcond=None)
            cost[a, b] = ((Yb[a:b] - Xd @ coef) ** 2).sum()
    best = np.full((K + 1, nb + 1), np.inf); arg = np.zeros((K + 1, nb + 1), int)
    best[0, 0] = 0
    for k in range(1, K + 1):
        for b in range(2 * k, nb + 1):
            v = best[k - 1, :b] + cost[:b, b]
            arg[k, b] = int(np.argmin(v)); best[k, b] = v[arg[k, b]]
    cuts, b = [], nb
    for k in range(K, 0, -1):
        b = arg[k, b]; cuts.append(b)
    cuts = sorted(cuts)[1:]
    thr = edges[cuts]
    return thr, np.searchsorted(thr, d, side="right")


def run(sample):
    s = load(sample)
    pcs = hvg_pcs(s["X"], N_HVG, 2 * s["K"])
    fits = [isodepth(s["xy"], pcs, seed) for seed in range(RESTARTS)]
    d, loss = min(fits, key=lambda t: t[1])
    gi = [np.where(s["genes"] == g)[0][0] for g in ("MOBP", "MBP", "PLP1")
          if g in s["genes"]]
    myelin = np.asarray(s["X"][:, gi].mean(1)).ravel()
    if np.corrcoef(d, myelin)[0, 1] < 0:
        d = -d                                           # pia low, WM high
    d = (d - d.min()) / (d.max() - d.min())
    thr, dom = segment(d, pcs, s["K"], N_BINS)

    ok = s["truth"] != "NA"
    ari = adjusted_rand_score(s["truth"][ok], dom[ok])
    km = KMeans(s["K"], n_init=10, random_state=0).fit_predict(pcs)
    ari_km = adjusted_rand_score(s["truth"][ok], km[ok])

    # name each inferred domain by majority manual label (naming only)
    names = []
    for k in range(s["K"]):
        labs = s["truth"][(dom == k) & ok]
        names.append(max(set(labs), key=list(labs).count) if len(labs) else "NA")
    # common coordinate: domain index + position within domain
    t = np.r_[0.0, thr, 1.0 + 1e-9]
    frac = (d - t[dom]) / (t[dom + 1] - t[dom])

    np.savez_compressed(f"{OUT}/{sample}_depth.npz", depth=d, domain=dom, frac=frac,
                        truth=s["truth"], xy=s["xy"], barcodes=s["barcodes"],
                        names=np.array(names), thr=thr)
    from scipy.stats import spearmanr
    order = {"L1": 1, "L2": 2, "L3": 3, "L4": 4, "L5": 5, "L6": 6, "WM": 7}
    rho = spearmanr(d[ok], [order[x] for x in s["truth"][ok]])[0]
    res = dict(sample=sample, spearman_depth_vs_layer=round(float(rho), 3), K=s["K"], n_spots=int(len(d)), ari_depth=round(ari, 3),
               ari_kmeans=round(ari_km, 3), loss=round(loss, 4), domain_names=names,
               corr_depth_myelin=round(float(np.corrcoef(d, myelin)[0, 1]), 3))
    print(json.dumps(res))
    return res


if __name__ == "__main__":
    for smp in sys.argv[1:]:
        run(smp)
