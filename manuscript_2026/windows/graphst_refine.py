"""
GraphST's own spatial label refinement (GraphST.utils.refine_label, radius = 50 as in its DLPFC tutorial):
each spot takes the most common label among its 50 nearest spots (Euclidean distance on obsm['spatial']).
Reads dlpfc_out/graphst/<section>_clusters.csv, writes dlpfc_out/graphst_refined/<section>_clusters.csv.
Usage: python graphst_refine.py SECTION [SECTION ...]
"""
import sys, os, numpy as np, pandas as pd, anndata as ad
from scipy.spatial import cKDTree
IN, OUT, R = "dlpfc_out/graphst", "dlpfc_out/graphst_refined", 50
os.makedirs(OUT, exist_ok=True)
for s in sys.argv[1:]:
    a = ad.read_h5ad(f"data/dlpfc/{s}_filtered_feature_bc_matrix.h5ad")
    c = pd.read_csv(f"{IN}/{s}_clusters.csv", dtype=str).set_index("barcode")
    xy = pd.DataFrame(np.asarray(a.obsm["spatial"], float), index=a.obs_names).loc[c.index].to_numpy()
    _, idx = cKDTree(xy).query(xy, k=R + 1)              # column 0 is the spot itself, as in refine_label
    old = c.cluster.to_numpy()
    new = [pd.Series(old[i[1:]]).value_counts().index[0] for i in idx]
    pd.DataFrame({"barcode": c.index, "cluster": new}).to_csv(f"{OUT}/{s}_clusters.csv", index=False)
    print(s, "refined", flush=True)
