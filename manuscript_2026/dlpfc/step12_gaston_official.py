"""
DLPFC steps 1-2 with the OFFICIAL GASTON package (raphael-group/GASTON,
commit 79577c4), following its Visium tutorial:
  - GLM-PCA (Poisson, penalty 100, 30 iterations, eps 1e-4) on the 5000 genes
    with the highest total counts; 2K components (K = number of layers),
  - isodepth and expression networks with two hidden layers of 20,
    10000 epochs, Adam, N_RESTARTS seeds. Two label-free ways to pick the
    restart are both reported:
      min_loss: lowest training loss (GASTON's default),
      min_fold: among restarts within 5% of the lowest loss, the one with the
        fewest interior spots where |grad isodepth| < 10% of its median
        (a folded isodepth has a flat ridge inside the tissue).
      consensus: the restart whose isodepth has the highest mean |Spearman|
        agreement with all other restarts (medoid; majority solution).
    Per-restart loss, fold score, agreement and (diagnostic only) depth-vs-
    layer correlation are saved to <sample>_restarts.json; all restart
    isodepths to <sample>_isodepths.npy.
  - domains from GASTON's own DP segmentation (dp_related.get_isodepth_labels)
    with K domains.
Then, as before: orientation (pia -> WM) from myelin genes, ARI vs the manual
layers, domain naming by majority label (naming only), and the per-domain
relative position used for the common coordinate.
Usage: python step12_gaston_official.py N_RESTARTS sample [sample ...]
"""
import sys, json, os, time
import numpy as np
import anndata as ad
import scipy.sparse as sp
import torch
from glmpca import glmpca
from gaston import neural_net, dp_related
from sklearn.metrics import adjusted_rand_score
from scipy.stats import spearmanr

DATA = "data/dlpfc"
OUT = "dlpfc_out/results_gaston"
ORDER = {"L1": 1, "L2": 2, "L3": 3, "L4": 4, "L5": 5, "L6": 6, "WM": 7}
torch.set_num_threads(1)


def run(sample, n_restarts):
    t0 = time.time()
    a = ad.read_h5ad(f"{DATA}/{sample}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    keep = np.asarray(X.sum(1)).ravel() > 0
    X = X[keep]
    lab = np.array(["NA" if str(r) in ("nan", "") else str(r).replace("Layer", "L")
                    for r in a.obs["Region"].values])[keep]
    K = len(set(lab) - {"NA"})
    S = np.asarray(a.obsm["spatial"], float)[keep].copy(); S[:, 1] *= -1
    genes = np.array(a.var_names)

    top = np.argsort(np.asarray(X.sum(0)).ravel())[-5000:]
    C = X[:, top].toarray()
    gp = os.path.join(OUT, f"{sample}_glmpca.npy")
    if os.path.exists(gp):
        A = np.load(gp)
    else:
        res = glmpca.glmpca(C.T, 2 * K, fam="poi", penalty=100, verbose=False,
                            ctl={"maxIter": 30, "eps": 1e-4, "optimizeTheta": True})
        A = np.asarray(res["factors"]); np.save(gp, A)
    t1 = time.time()

    S_t, A_t = neural_net.load_rescale_input_data(S, A)
    S_np = S_t.detach().numpy(); A_np = A_t.detach().numpy()
    # boundary spots: fewer than 6 neighbours within 1.2x the spot spacing
    from sklearn.neighbors import NearestNeighbors
    dist, _ = NearestNeighbors(n_neighbors=7).fit(S_np).kneighbors(S_np)
    spacing = np.median(dist[:, 1])
    interior = (dist[:, 1:] < 1.2 * spacing).sum(1) == 6

    models, diag, isos = [], [], []
    for seed in range(n_restarts):
        sd = os.path.join(OUT, f"{sample}_rep{seed}"); os.makedirs(sd, exist_ok=True)
        mod, losses = neural_net.train(S_t, A_t, S_hidden_list=[20, 20], A_hidden_list=[20, 20],
                                       epochs=10000, checkpoint=10000, device="cpu",
                                       save_dir=sd, optim="adam", seed=seed, save_final=False)
        Sg = S_t.clone().requires_grad_(True)
        iso_s = mod.spatial_embedding(Sg)
        g = torch.autograd.grad(iso_s.sum(), Sg)[0].norm(dim=1).detach().numpy()
        iso_s = iso_s.detach().numpy().ravel()
        # label-free fold score: interior spots where the isodepth is ~flat
        fold = float((g[interior] < 0.1 * np.median(g[interior])).mean())
        o = lab != "NA"
        rho_s = abs(spearmanr(iso_s[o], [ORDER[x] for x in lab[o]])[0])   # diagnostic only
        models.append(mod); isos.append(iso_s)
        diag.append(dict(seed=seed, loss=float(losses[-1]), fold=fold, rho=float(rho_s)))
    t2 = time.time()

    # consensus (label-free): restart whose isodepth agrees most with the others
    I = np.array(isos)
    R = np.abs(np.corrcoef(np.argsort(np.argsort(I, 1), 1)))           # |Spearman| matrix
    np.fill_diagonal(R, np.nan)
    agree = np.nanmean(R, 1)
    for x, ag in zip(diag, agree):
        x["agreement"] = float(ag)
    json.dump(diag, open(f"{OUT}/{sample}_restarts.json", "w"), indent=1)
    np.save(f"{OUT}/{sample}_isodepths.npy", I.astype(np.float32))

    losses_all = np.array([x["loss"] for x in diag])
    folds_all = np.array([x["fold"] for x in diag])
    pick_loss = int(np.argmin(losses_all))                              # GASTON default
    cand = np.where(losses_all <= losses_all.min() * 1.05)[0]          # near-best loss
    pick_fold = int(cand[np.argmin(folds_all[cand])])                  # then fewest flat spots
    pick_cons = int(np.argmax(agree))                                   # consensus medoid
    picks = {"min_loss": pick_loss, "min_fold": pick_fold, "consensus": pick_cons}
    for rule, idx in picks.items():
        evaluate(sample, rule, models[idx], diag[idx], A_np, S_np, K, X, genes, lab, S, a, keep,
                 n_restarts, t1 - t0, t2 - t1)


def evaluate(sample, rule, best, dg, A_np, S_np, K, X, genes, lab, S, a, keep,
             n_restarts, sec_glm, sec_nn):
    best_loss = dg["loss"]
    iso, dom = dp_related.get_isodepth_labels(best, A_np, S_np, K)
    dom = dom.astype(int)
    gi = [np.where(genes == g)[0][0] for g in ("MOBP", "MBP", "PLP1")]
    Xn = sp.diags(1e4 / np.asarray(X.sum(1)).ravel()) @ X
    myelin = np.log1p(np.asarray(Xn[:, gi].todense())).mean(1)
    if np.corrcoef(iso, myelin)[0, 1] < 0:        # orient pia -> WM
        iso = -iso
        dom = dom.max() - dom                       # GASTON labels follow isodepth order
    d = (iso - iso.min()) / (iso.max() - iso.min())

    ok = lab != "NA"
    ari = adjusted_rand_score(lab[ok], dom[ok])
    rho = spearmanr(d[ok], [ORDER[x] for x in lab[ok]])[0]
    names = []
    for k in range(K):
        l = lab[(dom == k) & ok]
        names.append(max(set(l), key=list(l).count) if len(l) else "NA")
    # relative position within each domain (for the common coordinate)
    frac = np.zeros_like(d)
    for k in range(K):
        m = dom == k
        if m.sum():
            lo, hi = d[m].min(), d[m].max()
            frac[m] = (d[m] - lo) / (hi - lo + 1e-12)
    np.savez_compressed(f"{OUT}/{sample}_{rule}_depth.npz", depth=d, domain=dom, frac=frac,
                        truth=lab, xy=S * [1, -1], barcodes=np.array(a.obs_names)[keep],
                        names=np.array(names))
    res = dict(sample=sample, rule=rule, seed=dg["seed"], fold=round(dg["fold"], 4),
               agreement=round(dg["agreement"], 3),
               method="GASTON official", restarts=n_restarts, K=K,
               ari=round(float(ari), 3), spearman_depth_vs_layer=round(float(rho), 3),
               loss=round(best_loss, 4), domain_names=names,
               minutes_glmpca=round(sec_glm / 60, 1), minutes_nn=round(sec_nn / 60, 1))
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    n = int(sys.argv[1])
    for s in sys.argv[2:]:
        run(s, n)
