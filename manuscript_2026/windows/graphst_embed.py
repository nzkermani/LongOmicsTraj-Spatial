"""
GraphST (v1.1.1, PyPI) on each DLPFC section with package defaults (600 epochs, 3,000 HVGs, 10X datatype, seed 41).
Clustering then follows GraphST's own clustering(): PCA(20) of the 'emb' representation, mclust 'EEE'
(run in R by graphst_cluster.R), here with K = 7 for every section (no annotation used), no refinement.
Writes graphst/<section>_pca.csv (barcode + 20 PCs).
Usage: python graphst_embed.py SECTION [SECTION ...]
"""
import sys, os, numpy as np, pandas as pd, anndata as ad, torch
from sklearn.decomposition import PCA
from GraphST import GraphST

DATA, OUT = "data/dlpfc", "dlpfc_out/graphst"
os.makedirs(OUT, exist_ok=True); torch.set_num_threads(2)   # this workspace has 2 cores; more threads oversubscribe
for s in sys.argv[1:]:
    a = ad.read_h5ad(f"{DATA}/{s}_filtered_feature_bc_matrix.h5ad"); a.var_names_make_unique()
    lib = np.asarray(a.X.sum(1)).ravel(); a = a[lib > 0].copy()
    a.obsm["spatial"] = np.asarray(a.obsm["spatial"], dtype=float)
    m = GraphST.GraphST(a, device=torch.device("cpu")); a = m.train()
    pcs = PCA(n_components=20, random_state=42).fit_transform(a.obsm["emb"].copy())
    pd.DataFrame(pcs, index=a.obs_names).rename_axis("barcode").to_csv(f"{OUT}/{s}_pca.csv")
    print(s, "done", pcs.shape, flush=True)
