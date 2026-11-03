"""
Export matrices for the DGCA comparison, using exactly the genes/spots/cells of our tests.

DLPFC: per section x consensus window (L3, L5, L6, WM core 10-90%), the 150 shared
HVGs used in step34 (consensus_step34_pairs.json), log CP10k, up to 400 random spots.
Fibrosis: per unit x cell type, the 80 genes selected by celltype_networks.py logic
(detected >= 10% of the type's cells, top by mean), log CP10k, up to 600 random cells.
Output: one CSV per matrix (rows = genes, cols = spots/cells) + an index CSV.
"""
import os, json, glob
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

OUT = "dgca_out/inputs"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(0)
idx = []

# ---------------- DLPFC ----------------
RG = "dlpfc_out/results_gaston"
genes = json.load(open(f"{RG}/consensus_step34_pairs.json"))["genes"]
for s in ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
          "151673", "151674", "151675", "151676"]:
    a = ad.read_h5ad(f"data/dlpfc/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    g = list(a.var_names); gi = [g.index(x) for x in genes]
    r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
    names = r["names"][r["domain"]]; core = (r["frac"] > 0.1) & (r["frac"] < 0.9)
    for w in ["L3", "L5", "L6", "WM"]:
        m = np.where((names == w) & core)[0]
        if len(m) < 200:
            continue
        m = rng.choice(m, size=min(400, len(m)), replace=False)
        M = Xn[m][:, gi].toarray().T
        f = f"{OUT}/dlpfc_{s}_{w}.csv"
        pd.DataFrame(M, index=genes).to_csv(f)
        idx.append(dict(dataset="dlpfc", unit=s, stratum=w, file=f, n=M.shape[1]))
    print(s, flush=True)

# ---------------- Fibrosis ----------------
SAMP = "data/fibrosis/samples"
ANN = "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv"
UNITS = {"VUHD069": ["VUHD069"], "VUHD095": ["VUHD095"], "VUHD113": ["VUHD113"],
         "VUHD116": ["VUHD116A", "VUHD116B"], "THD0008": ["THD0008"], "THD0011": ["THD0011"]}
for d in ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78", "VUILD91", "VUILD96"]:
    UNITS[f"{d}_MF"] = [f"{d}MF"]
TYPES = ["Interstitial Macrophages", "Alveolar FBs", "SMCs/Pericytes", "Capillary", "AT2",
         "Monocytes/MDMs", "CD4+ T-cells", "Venous"]
lab = pd.read_csv(ANN, usecols=["full_cell_id", "final_CT"]).drop_duplicates("full_cell_id") \
        .set_index("full_cell_id")["final_CT"]
blocks, unit_of, cid, genes_f = [], [], [], None
for u, ss in UNITS.items():
    for s in ss:
        z = np.load(f"{SAMP}/{s}.npz", allow_pickle=True)
        M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).astype(np.float32)
        gl = list(z["genes"])
        if genes_f is None:
            genes_f = sorted(gl)
        cols = [gl.index(x) if x in gl else -1 for x in genes_f]
        M = M[:, [c if c >= 0 else 0 for c in cols]].tolil()
        for j, c in enumerate(cols):
            if c < 0:
                M[:, j] = 0
        blocks.append(M.tocsr()); unit_of += [u] * M.shape[0]; cid += list(z["cells"])
X = sp.vstack(blocks).tocsr(); unit_of = np.array(unit_of); cid = np.array(cid)
lib = np.asarray(X.sum(1)).ravel()
keep = (lib > 0) & ~pd.Series(cid).duplicated().to_numpy()
X, unit_of, cid, lib = X[keep], unit_of[keep], cid[keep], lib[keep]
X = sp.diags(1e4 / lib) @ X; X.data = np.log1p(X.data); X = X.tocsr()
ct = lab.reindex(cid).to_numpy(); genes_f = np.array(genes_f)
for t in TYPES:
    mt = ct == t; Xt = X[mt]
    det = np.asarray((Xt > 0).mean(0)).ravel(); mean = np.asarray(Xt.mean(0)).ravel()
    cand = np.where(det >= 0.10)[0]; gsel = cand[np.argsort(mean[cand])[::-1][:80]]
    for u in UNITS:
        m = np.where(unit_of[mt] == u)[0]
        if len(m) < 150:
            continue
        m = rng.choice(m, size=min(600, len(m)), replace=False)
        M = Xt[m][:, gsel].toarray().T
        f = f"{OUT}/fib_{t.replace('/', '_').replace(' ', '_').replace('+', '')}_{u}.csv"
        pd.DataFrame(M, index=genes_f[gsel]).to_csv(f)
        idx.append(dict(dataset="fibrosis", unit=u, stratum=t, file=f, n=M.shape[1]))
    print(t, flush=True)
pd.DataFrame(idx).to_csv(f"{OUT}/index.csv", index=False)
print(len(idx), "matrices written")
