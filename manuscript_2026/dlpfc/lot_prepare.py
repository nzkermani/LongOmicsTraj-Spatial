"""
Prepare DLPFC pseudobulk input for LongOmicsTraj (depth windows as ordered "visits").

Windows come from the consensus-GASTON domains (results_gaston/*_consensus_depth.npz).
Each domain carries a name (majority manual label; used for naming only):
  L1-L3 -> "upper", L4-L6 -> "deep", WM -> "WM".
Three windows match LongOmicsTraj's two-transition OTS design and exist in all
12 sections (donor 2 lacks L1-L2).
Pseudobulk: mean log1p(CP10k) over spots of each section x window.
Genes: highly variable (top 2,000 by variance) in >= 8 of 12 sections.
CENTER=1: each section x window profile is centred on its median across genes, removing
window-wide shifts (donor 2 showed a global upper->deep rise in 95% of genes).
MATCHED=1: upper window = L3 only in all donors.
Outputs: lot_expression.csv (genes x samples), lot_metadata.csv.
"""
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

DATA = "data/dlpfc"; RG = "dlpfc_out/results_gaston"
import os
OUT = os.environ.get("LOT_OUT", "dlpfc_out/lot"); os.makedirs(OUT, exist_ok=True)
DONOR = {**{s: "Donor1" for s in ["151507", "151508", "151509", "151510"]},
         **{s: "Donor2" for s in ["151669", "151670", "151671", "151672"]},
         **{s: "Donor3" for s in ["151673", "151674", "151675", "151676"]}}
MATCHED = os.environ.get("MATCHED", "0") == "1"
SOURCE = os.environ.get("WINDOW_SOURCE", "gaston")   # gaston | manual | <csv of barcode,section,label>
GENES_FROM = os.environ.get("GENES_FROM")            # optional lot_expression.csv whose genes to reuse   # 1: upper = L3 only, identical coverage in all donors
WIN = {"L3": "upper", "L4": "deep", "L5": "deep", "L6": "deep", "WM": "WM"}
if not MATCHED:
    WIN.update({"L1": "upper", "L2": "upper"})

pb, meta, ranks = {}, [], {}
for s in DONOR:
    a = ad.read_h5ad(f"{DATA}/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    bcs = np.array(a.obs_names)[keep]; genes = np.array(a.var_names)
    if SOURCE == "gaston":
        r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
        assert (r["barcodes"] == bcs).all()
        names = r["names"][r["domain"]]
    elif SOURCE == "isodepth":   # label-free: consensus GASTON depth (oriented by myelin genes) cut into 3 equal bands
        r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
        assert (r["barcodes"] == bcs).all()
        names = np.array(["L1", "L5", "WM"])[np.digitize(r["depth"], [1/3, 2/3])]   # band codes -> upper/deep/WM
    elif SOURCE == "anchored":   # label-free, marker-anchored: WM = high myelin score (Otsu threshold per section);
        # grey matter split into upper/deep at the median consensus-GASTON depth of grey-matter spots
        r = np.load(f"{RG}/{s}_consensus_depth.npz", allow_pickle=True)
        assert (r["barcodes"] == bcs).all()
        gi = [list(genes).index(g) for g in ("MOBP", "MBP", "PLP1")]
        my = np.asarray(Xn[:, gi].todense()).mean(1)
        h, e = np.histogram(my, 64); c = (e[:-1] + e[1:]) / 2; w0 = np.cumsum(h); w1 = w0[-1] - w0
        m0 = np.cumsum(h * c) / np.maximum(w0, 1); m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
        thr = c[np.argmax(w0 * w1 * (m0 - m1) ** 2)]                      # Otsu
        wm = my > thr; d = r["depth"]; mid = np.median(d[~wm])
        names = np.where(wm, "WM", np.where(d < mid, "L1", "L5"))
    elif SOURCE == "manual":
        names = np.array([str(x).replace("Layer", "L") for x in a.obs["Region"].values[keep]])
    else:   # external domain labels, already named L1..L6/WM by majority manual label
        lab = pd.read_csv(SOURCE, dtype=str); lab = lab[lab.section == s].set_index("barcode")["label"]
        names = lab.reindex(bcs).fillna("NA").to_numpy()
    win = np.array([WIN.get(n, "NA") for n in names])
    mean = np.asarray(Xn.mean(0)).ravel(); var = np.asarray(Xn.multiply(Xn).mean(0)).ravel() - mean ** 2
    rk = np.empty(len(var)); rk[np.argsort(var)[::-1]] = np.arange(len(var))
    ranks[s] = pd.Series(rk, index=genes)
    for w in ("upper", "deep", "WM"):
        m = win == w
        if m.sum() < int(os.environ.get("MIN_SPOTS", "1")):
            print(s, w, "skipped:", int(m.sum()), "spots", flush=True); continue
        sid = f"{s}_{w}"
        pb[sid] = pd.Series(np.asarray(Xn[m].mean(0)).ravel(), index=genes)
        meta.append(dict(sample_id=sid, subject_id=s, visit=w, group=DONOR[s], n_spots=int(m.sum())))
    print(s, {w: int((win == w).sum()) for w in ("upper", "deep", "WM")}, flush=True)

R = pd.DataFrame(ranks)
R = R[~R.index.duplicated()]
hv = R.index[(R < 2000).sum(1) >= 8]
if GENES_FROM:
    hv = pd.read_csv(GENES_FROM, index_col=0).index
E = pd.DataFrame(pb)
E = E[~E.index.duplicated()].loc[hv]
if os.environ.get("CENTER", "0") == "1":
    # remove window-wide offsets: centre each section x window profile on its median across genes
    E = E - E.median(axis=0)
E.to_csv(f"{OUT}/lot_expression.csv")
pd.DataFrame(meta).to_csv(f"{OUT}/lot_metadata.csv", index=False)
print(f"{E.shape[0]} genes x {E.shape[1]} samples; min spots per window "
      f"{pd.DataFrame(meta)['n_spots'].min()}")
