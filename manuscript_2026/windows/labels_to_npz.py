"""
Convert a 3-window label CSV (barcode, section, label in {L1 = upper, L5 = deep, WM}) into the per-section
npz files read by step34_networks_calibration.py (same format as results_banksy: whole windows, frac = 0.5,
so no core trimming). 'upper' is written as L3 because step34 analyses windows L3-WM.
Usage: python labels_to_npz.py LABELS_CSV OUT_DIR TAG
"""
import sys, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
CSV, OUT, TAG = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
L = pd.read_csv(CSV, dtype=str); MAP = {"L1": "L3", "L5": "L5", "WM": "WM"}
for s, d in L.groupby("section"):
    a = ad.read_h5ad(f"data/dlpfc/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    bcs = np.array(a.obs_names)[np.asarray(X.sum(1)).ravel() > 0]
    lab = d.set_index("barcode")["label"].reindex(bcs).map(MAP).fillna("NA").to_numpy()
    names = np.array(sorted(set(lab))); dom = np.searchsorted(names, lab)
    np.savez(f"{OUT}/{s}_{TAG}depth.npz", barcodes=bcs.astype(object), names=names, domain=dom, frac=np.full(len(bcs), 0.5))
print("wrote", L.section.nunique(), "sections to", OUT)
