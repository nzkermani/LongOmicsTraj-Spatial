"""
Sub-state labels within each authors' cell type (k-means, k = K, on 15 PCs of all panel
genes, pooled cells of that type across the 22 cores, log CP10k, z-scored). Writes a label
table (full_cell_id, CT_sub = "<cell type>|s<k>") for celltype_networks.py, so networks can
be compared healthy vs fibrosis WITHIN a sub-state (rewiring beyond composition).
Usage: python substate_labels.py K OUT_CSV
"""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans

K, OUTF = int(sys.argv[1]), sys.argv[2]
SAMP = "data/fibrosis/samples"
ANN = "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv"
SAMPLES = ["VUHD069", "VUHD095", "VUHD113", "VUHD116A", "VUHD116B", "THD0008", "THD0011"] + \
          [f"{d}{c}" for d in ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78",
                               "VUILD91", "VUILD96"] for c in ("LF", "MF")]
TYPES = ["Interstitial Macrophages", "Alveolar FBs", "SMCs/Pericytes", "Capillary", "AT2",
         "Monocytes/MDMs", "CD4+ T-cells", "Venous"]
lab = pd.read_csv(ANN, usecols=["full_cell_id", "final_CT"]).drop_duplicates("full_cell_id") \
        .set_index("full_cell_id")["final_CT"]
blocks, cid, genes = [], [], None
for s in SAMPLES:
    z = np.load(f"{SAMP}/{s}.npz", allow_pickle=True)
    M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).astype(np.float32)
    gl = list(z["genes"])
    if genes is None:
        genes = sorted(gl)
    cols = [gl.index(x) if x in gl else -1 for x in genes]
    M = M[:, [c if c >= 0 else 0 for c in cols]].tolil()
    for j, c in enumerate(cols):
        if c < 0:
            M[:, j] = 0
    blocks.append(M.tocsr()); cid += list(z["cells"])
X = sp.vstack(blocks).tocsr(); cid = np.array(cid)
lib = np.asarray(X.sum(1)).ravel()
keep = (lib > 0) & ~pd.Series(cid).duplicated().to_numpy()
X, cid, lib = X[keep], cid[keep], lib[keep]
X = sp.diags(1e4 / lib) @ X; X.data = np.log1p(X.data); X = X.tocsr()
ct = lab.reindex(cid).to_numpy()
out = []
import os
DISJOINT = os.environ.get("DISJOINT", "0") == "1"   # 1: cluster only on genes NOT used for that type's network
for t in TYPES:
    m = ct == t
    Xt = X[m]
    if DISJOINT:   # same network-gene selection as celltype_networks.py: detected in >= 10%, top 80 by mean
        det = np.asarray((Xt > 0).mean(0)).ravel(); mean = np.asarray(Xt.mean(0)).ravel()
        cand = np.where(det >= 0.10)[0]; net = set(cand[np.argsort(mean[cand])[::-1][:80]])
        cols = np.array([j for j in range(Xt.shape[1]) if j not in net and det[j] > 0])
        Xt = Xt[:, cols]
        print(t, "clustering genes:", len(cols), "(network genes excluded: 80)", flush=True)
    Z = Xt.toarray(); Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-6)
    P = PCA(n_components=15, random_state=0).fit_transform(Z)
    s = KMeans(K, n_init=10, random_state=0).fit_predict(P)
    out.append(pd.DataFrame({"full_cell_id": cid[m], "CT_sub": [f"{t}|s{k}" for k in s]}))
    print(t, np.bincount(s), flush=True)
pd.concat(out).to_csv(OUTF, index=False)
