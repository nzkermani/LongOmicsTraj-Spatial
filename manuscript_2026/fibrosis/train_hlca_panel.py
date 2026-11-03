"""
Panel-aware HLCA label transfer for Xenium.

Reference: HLCA-derived core subsample (Zenodo 11210015, 110,000 cells; raw
counts in layers/counts; labels ann_level_4, mapped to coarse classes by L4MAP;
note this third-party file's label names differ slightly from the official HLCA release). Only the genes on the Xenium panel are
used, and BOTH datasets are normalised the same way: counts restricted to the
panel, scaled to 1e4 per cell, log1p. Classes = coarse lung classes shared with
the authors' labels (AUTH2C from map_hlca.py).

Two variants, to measure the platform shift:
  plain:  features standardised with REFERENCE means/SDs (what a scRNA-trained
          model would normally do);
  zscore: each dataset standardised with its OWN per-gene means/SDs.
Classifier: multinomial logistic regression (scikit-learn), class-balanced
training subsample (<= 3,000 cells per class), held-out reference accuracy
reported, then Xenium agreement with the authors' coarse labels.
Usage: python train_hlca_panel.py SAMPLES_DIR OUT_DIR
"""
import sys, os, glob, json
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split

SAMP, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
H5 = "data/hlca/HLCA_core_label3.h5ad"
ANN = "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv"
src = open("fibrosis/map_hlca.py").read()
ns = {}; exec(src[src.index("HLCA2C = {"):src.index("# authors' disease")], ns)
HLCA2C, AUTH2C = ns["HLCA2C"], ns["AUTH2C"]
rng = np.random.default_rng(0)
# crosswalk for this file's ann_level_4 labels (HLCA-derived naming; "3_X" = unresolved below level 3)
L4MAP = {}
for c, labs in {
    "AT1": ["3_AT1"], "AT2": ["3_AT2", "AT2", "AT2 activated", "Signaling alveolar AT2", "Transitional AT2"],
    "Basal": ["Suprabasal", "Basal resting", "3_Basal", "KRT8 high basal", "Basal proliferating",
              "Proteasomal basal", "Basal TP63", "Hillock", "Basal activated", "Basal KRT13 cornified",
              "SMG basal A", "SMG basal B"],
    "Multiciliated": ["Ciliated", "3_Ciliated", "Mucous ciliated", "Deuterosomal"],
    "Secretory": ["Club", "3_Secretory", "SMG Serous", "SMG Duct", "SMG MUC5Blow DEFB1"],
    "Goblet": ["Goblet", "SMG Mucous"],
    "Fibroblast": ["Alveolar fibroblast", "Adventitial fibroblast", "3_Fibroblasts", "Fibroblast PLIN2+",
                   "Subpleural fibroblasts HAS1+", "Fibroblast WIF1+ CHRM2+", "Lipofibroblast",
                   "3_Myofibroblasts", "Activated myofibroblasts", "2_Fibroblast lineage"],
    "SMC/Pericyte": ["Pericytes", "3_Airway smooth muscle", "3_Vascular smooth muscle", "2_Smooth muscle",
                     "3_Fibromyocyte"],
    "Capillary": ["Capillary Aerocyte", "3_Capillary EC", "Capillary Intermediate 1", "Capillary Intermediate 2"],
    "Venous": ["3_Venous EC", "Bronchial venous", "3_Bronchial Vessel 1", "3_Bronchial Vessel 2"],
    "Arterial": ["3_Arterial EC"], "Lymphatic": ["2_Lymphatic EC"],
    "Alveolar Mph": ["Alveolar macrophages"],
    "Interstitial Mph/Mono": ["Macrophages MARCO-", "Not alveolar macrophages", "3_Monocytes",
                              "Classical monocytes", "Non-classical monocytes", "Intermediate monocytes"],
    "T cells": ["3_T cell lineage", "CD4 T cells", "CD8 T cells", "Regulatory T cells", "T cells proliferating"],
    "NK": ["NK cells", "NKT cells", "NKT cells proliferating"],
    "B cells": ["B cells", "3_B cell lineage"], "Plasma": ["Plasma cells"], "Mast": ["3_Mast cells"],
    "DCs": ["DC2", "DC1", "3_Dendritic cells", "plasmacytoid DC", "DC activated", "DC monocyte",
            "TREM2+ Dendritic", "EREG+ Dendritic"],
}.items():
    for l in labs:
        L4MAP[l] = c


def read_obs_col(f, col):
    g = f["obs"][col]
    if isinstance(g, h5py.Group):                      # categorical
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]])
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "nan")
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


# panel genes from the Xenium matrices
z0 = np.load(sorted(glob.glob(f"{SAMP}/*.npz"))[0], allow_pickle=True)
panel = list(z0["genes"])

with h5py.File(H5, "r") as f:
    sym = read_obs_col(f, "ann_highest_res") if False else None
    gs = f["var"]["gene_symbols"]
    gsym = (np.array([c.decode() for c in gs["categories"][:]])[gs["codes"][:]]
            if isinstance(gs, h5py.Group) else np.array([x.decode() if isinstance(x, bytes) else x for x in gs[:]]))
    labels = read_obs_col(f, "ann_level_4")
    col_of = {g: i for i, g in enumerate(gsym)}
    genes = [g for g in panel if g in col_of]
    cols = np.array([col_of[g] for g in genes])
    C = f["layers"]["counts"]
    indptr = C["indptr"][:]; n = len(indptr) - 1
    colmap = -np.ones(len(gsym), int); colmap[cols] = np.arange(len(cols))
    rows_out, cols_out, vals_out = [], [], []
    step = 10000
    for s in range(0, n, step):
        e = min(n, s + step); a, b = indptr[s], indptr[e]
        idx = C["indices"][a:b]; dat = C["data"][a:b]
        rr = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
        keep = colmap[idx] >= 0
        rows_out.append(rr[keep]); cols_out.append(colmap[idx[keep]]); vals_out.append(dat[keep])
    R = sp.csr_matrix((np.concatenate(vals_out), (np.concatenate(rows_out), np.concatenate(cols_out))),
                      shape=(n, len(genes)), dtype=np.float32)
print(f"reference: {R.shape[0]} cells, {len(genes)}/{len(panel)} panel genes found", flush=True)


def lognorm(M):
    lib = np.asarray(M.sum(1)).ravel(); ok = lib > 0
    M = sp.diags(1e4 / np.where(ok, lib, 1)) @ M; M = M.tocsr(); M.data = np.log1p(M.data)
    return M.toarray(), ok


Xr, okr = lognorm(R)
yr = pd.Series(labels).map(L4MAP).to_numpy()
use = okr & pd.notna(yr)
Xr, yr = Xr[use], yr[use]
print("reference classes:", pd.Series(yr).value_counts().to_dict(), flush=True)

# class-balanced subsample
sel = np.concatenate([rng.permutation(np.where(yr == c)[0])[:3000] for c in np.unique(yr)])
Xtr, Xte, ytr, yte = train_test_split(Xr[sel], yr[sel], test_size=0.2, random_state=0, stratify=yr[sel])

# query
ann = pd.read_csv(ANN, usecols=["full_cell_id", "final_CT"]).drop_duplicates("full_cell_id").set_index("full_cell_id")
Q, qcells = [], []
for f_ in sorted(glob.glob(f"{SAMP}/*.npz")):
    z = np.load(f_, allow_pickle=True)
    M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).astype(np.float32)
    gl = list(z["genes"]); ix = [gl.index(g) if g in gl else -1 for g in genes]
    M = M[:, [i if i >= 0 else 0 for i in ix]].tolil()
    for j, i in enumerate(ix):
        if i < 0:
            M[:, j] = 0
    Xq, okq = lognorm(M.tocsr())
    Q.append(Xq[okq]); qcells += list(z["cells"][okq])
Xq = np.vstack(Q); qcells = np.array(qcells)
truth = ann.reindex(qcells)["final_CT"].map(AUTH2C).to_numpy()
print(f"query: {Xq.shape[0]} cells", flush=True)

summary = {}
for variant in ("plain", "zscore"):
    mu_r, sd_r = Xtr.mean(0), Xtr.std(0) + 1e-6
    if variant == "plain":
        f_tr = (Xtr - mu_r) / sd_r; f_te = (Xte - mu_r) / sd_r; f_q = (Xq - mu_r) / sd_r
    else:
        mu_q, sd_q = Xq.mean(0), Xq.std(0) + 1e-6
        f_tr = (Xtr - mu_r) / sd_r; f_te = (Xte - mu_r) / sd_r; f_q = (Xq - mu_q) / sd_q
    clf = LogisticRegression(max_iter=2000, C=0.5)
    clf.fit(f_tr, ytr)
    ref_acc = float((clf.predict(f_te) == yte).mean())
    pq = clf.predict(f_q); prob = clf.predict_proba(f_q).max(1)
    k = pd.notna(truth)
    acc = float((pq[k] == truth[k]).mean())
    per = {}
    for c in sorted(pd.unique(truth[k])):
        t = truth[k] == c; p_ = pq[k] == c
        rec = (t & p_).sum() / t.sum(); prec = (t & p_).sum() / max(p_.sum(), 1)
        per[c] = dict(n=int(t.sum()), recall=round(float(rec), 3), precision=round(float(prec), 3))
    hi = prob >= 0.7
    acc_hi = float((pq[k & hi] == truth[k & hi]).mean()); frac_hi = float(hi[k].mean())
    summary[variant] = dict(reference_heldout_accuracy=round(ref_acc, 3), xenium_accuracy=round(acc, 3),
                            xenium_accuracy_prob_ge_0_7=round(acc_hi, 3), fraction_prob_ge_0_7=round(frac_hi, 3),
                            per_class=per)
    pd.DataFrame({"cell": qcells, "hlca_panel": pq, "prob": prob, "author_coarse": truth}) \
        .to_csv(f"{OUT}/hlca_panel_{variant}.csv.gz", index=False)
    print(f"[{variant}] reference held-out {ref_acc:.3f} | Xenium vs authors {acc:.3f} | "
          f"prob>=0.7: {acc_hi:.3f} on {frac_hi:.0%} of cells", flush=True)
json.dump(dict(genes_used=len(genes), **summary), open(f"{OUT}/hlca_panel_validation.json", "w"), indent=1)
