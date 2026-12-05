"""
Name per-slide clusters by their signatures so they match across slides, without annotation.

Clusters: GASTON consensus domains or BANKSY clusters (any segmentation works).
  marker   : each cluster gets the region (upper / deep / WM) whose marker set it expresses most strongly
             (mean within-section z-score of the marker genes over the cluster's spots).
  matching : each cluster's mean profile over the 1,929 shared variable genes (centred within its slide) is pooled
             across slides; profiles are grouped into 3 sets by average-linkage clustering on correlation distance,
             so clusters with the same signature match across slides; each set is then named once by markers.
Manual layers are used only afterwards to evaluate (ARI against the same three windows).
Usage: python name_clusters.py {gaston,banksy,graphst,graphst_refined,spatialpca} {marker,matching} OUT_CSV
"""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score
from scipy.cluster.hierarchy import linkage, fcluster

SRC, MODE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
DATA, RG = "data/dlpfc", "dlpfc_out/results_gaston"
MARK = {"upper": ["HPCAL1", "CARTPT", "LAMP5", "CALB1", "CUX2"], "deep": ["DIRAS2", "PCP4", "RORB", "TLE4"],
        "WM": ["MBP", "PLP1", "CNP", "MOBP", "MAG", "CLDN11"]}
CLASSES = ["upper", "deep", "WM"]; CODE = {"upper": "L1", "deep": "L5", "WM": "WM"}
SECS = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
        "151673", "151674", "151675", "151676"]
HV = pd.read_csv("dlpfc_out/lot/lot_expression.csv", index_col=0).index
WIN = {"Layer1": 0, "Layer2": 0, "Layer3": 0, "Layer4": 1, "Layer5": 1, "Layer6": 1, "WM": 2}
import os
banksy = pd.read_csv(os.environ.get("BANKSY_LABELS", "benchmark_out/banksy_labels.csv"), dtype=str) if SRC == "banksy" else None

per = {}
cents, owners = [], []
for s in SECS:
    a = ad.read_h5ad(f"{DATA}/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    g = list(a.var_names); bcs = np.array(a.obs_names)[keep]
    if SRC == "gaston":
        r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True); cl = r["domain"].astype(str)
    elif SRC == "graphst":
        cl = pd.read_csv(f"dlpfc_out/graphst/{s}_clusters.csv", dtype=str).set_index("barcode")["cluster"].reindex(bcs).fillna("NA").to_numpy()
    elif SRC == "graphst_refined":   # GraphST clusters after its own label refinement (windows/graphst_refine.py)
        cl = pd.read_csv(f"dlpfc_out/graphst_refined/{s}_clusters.csv", dtype=str).set_index("barcode")["cluster"].reindex(bcs).fillna("NA").to_numpy()
    elif SRC == "spatialpca":   # refined walktrap clusters from windows/spatialpca_domains.R
        cl = pd.read_csv(f"dlpfc_out/spatialpca/{s}_clusters.csv", dtype=str).set_index("barcode")["cluster"].reindex(bcs).fillna("NA").to_numpy()
    else:
        cl = banksy[banksy.section == s].set_index("barcode")["cluster"].reindex(bcs).fillna("NA").to_numpy()
    msc = np.column_stack([((lambda M: (M - M.mean(0)) / (M.std(0) + 1e-6))(np.asarray(Xn[:, [g.index(x) for x in MARK[k]]].todense()))).mean(1)
                           for k in CLASSES])
    gi = [g.index(x) for x in HV if x in g]
    E = np.asarray(Xn[:, gi].todense()); E = E - E.mean(0)
    man = np.array([WIN.get(str(x), -1) for x in a.obs["Region"].values[keep]])
    per[s] = dict(cl=cl, msc=msc, man=man, bcs=bcs)
    for c in np.unique(cl):
        m = cl == c
        if m.sum() < 20:
            continue
        cents.append(E[m].mean(0)); owners.append((s, c, msc[m].mean(0)))

if MODE == "matching":
    C = np.array(cents)
    Z = linkage(C, method="average", metric="correlation")
    grp = fcluster(Z, 3, criterion="maxclust")
    gscore = {k: np.mean([owners[i][2] for i in range(len(owners)) if grp[i] == k], 0) for k in np.unique(grp)}
    # name the three signature groups by markers, one region per group (best one-to-one assignment)
    from itertools import permutations
    keys = sorted(gscore)
    best = max(permutations(range(3), len(keys)), key=lambda p: sum(gscore[k][p[i]] for i, k in enumerate(keys)))
    gname = {k: CLASSES[best[i]] for i, k in enumerate(keys)}
    name = {(owners[i][0], owners[i][1]): gname[grp[i]] for i in range(len(owners))}
else:
    name = {(o[0], o[1]): CLASSES[int(np.argmax(o[2]))] for o in owners}

rows, stats = [], []
for s in SECS:
    d = per[s]; lab = np.array([name.get((s, c), "NA") for c in d["cl"]])
    rows.append(pd.DataFrame({"barcode": d["bcs"], "section": s, "label": [CODE.get(x, "NA") for x in lab]}))
    z = np.array([CLASSES.index(x) if x in CLASSES else -1 for x in lab]); ok = (d["man"] >= 0) & (z >= 0)
    stats.append(dict(section=s, ari=round(adjusted_rand_score(d["man"][ok], z[ok]), 3), acc=round((d["man"][ok] == z[ok]).mean(), 3),
                      frac=" ".join(f"{c}:{(lab == c).mean():.2f}" for c in CLASSES)))
pd.concat(rows).to_csv(OUT, index=False)
S = pd.DataFrame(stats); S.to_csv(OUT.replace(".csv", "_eval.csv"), index=False)
print(f"{SRC} {MODE}: median ARI {S.ari.median():.3f}, median accuracy {S.acc.median():.3f}, min ARI {S.ari.min():.3f}")
