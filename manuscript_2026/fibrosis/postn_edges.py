"""Per-donor correlations for the two significant alveolar-fibroblast edges (POSTN-COL3A1, POSTN-COL1A1),
same loading, normalisation and library-size residualisation as celltype_networks.py (RESID=1)."""
import sys, numpy as np, pandas as pd
sys.argv = ["x", "data/fibrosis/samples",
            "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv",
            "data/fibrosis/tmp_postn"]
src = open("fibrosis/celltype_networks.py").read().split("def corr(M):")[0]
exec(src)
m = ct == "Alveolar FBs"; gi = {g: i for i, g in enumerate(genes)}
rows = []
for u in UNITS:
    idx = np.where(m & (unit_of == u))[0]
    if len(idx) < MIN_CELLS:
        continue
    idx = rng.permutation(idx)[:CAP]
    A = X[idx][:, [gi["POSTN"], gi["COL3A1"], gi["COL1A1"]]].toarray()
    L = loglib_all[idx]; D = np.c_[np.ones_like(L), L - L.mean()]
    A = A - D @ np.linalg.lstsq(D, A, rcond=None)[0]
    C = np.corrcoef(A.T)
    grp = "healthy" if u in HEALTHY else ("less fibrotic" if u.endswith("_LF") else "more fibrotic")
    rows.append(dict(unit=u, group=grp, n=len(idx), POSTN_COL3A1=C[0, 1], POSTN_COL1A1=C[0, 2]))
d = pd.DataFrame(rows); d.to_csv("data/fibrosis/networks_authorCT_resid/postn_edges_per_donor.csv", index=False)
print(d.round(3).to_string()); print(d.groupby("group")[["POSTN_COL3A1", "POSTN_COL1A1"]].mean().round(3))
