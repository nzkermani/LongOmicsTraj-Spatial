# Export each DLPFC h5ad to Matrix Market counts (genes x spots) + spot locations for SpatialPCA in R
import anndata as ad, scipy.io, scipy.sparse as sp, pandas as pd, glob, os
OUT = "dlpfc_out/spatialpca/input"; import os; os.makedirs(OUT, exist_ok=True)
for f in sorted(glob.glob("data/dlpfc/*_filtered_feature_bc_matrix.h5ad")):
    s = os.path.basename(f).split("_")[0]
    a = ad.read_h5ad(f)
    a.var_names_make_unique()
    scipy.io.mmwrite(f"{OUT}/{s}_counts.mtx", sp.csr_matrix(a.X).T.tocoo())
    pd.Series(a.var_names).to_csv(f"{OUT}/{s}_genes.csv", index=False, header=False)
    loc = pd.DataFrame(a.obsm["spatial"], index=a.obs_names, columns=["x", "y"])
    loc.to_csv(f"{OUT}/{s}_location.csv")
    print(s, a.shape, flush=True)
