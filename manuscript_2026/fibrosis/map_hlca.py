"""
Map HLCA cell types onto Vannan et al. Xenium cells with CellTypist
(model Human_Lung_Atlas.pkl, trained on the healthy HLCA core), and validate
against the authors' own annotation (final_CT).

Input: per-sample count matrices from build_counts.py (343-gene panel; 274
genes overlap the model's 5,017 features). Counts are normalised to 10,000
per cell and log1p-transformed, as CellTypist expects. Per-cell prediction
(no majority voting), so no clustering choices enter.

Validation: both label sets are mapped to shared coarse classes (crosswalk
below). Disease/transitional states in the authors' labels that have no HLCA
counterpart are reported separately (how the healthy reference assigns them).
Usage: python map_hlca.py SAMPLES_DIR OUT_DIR
"""
import sys, os, glob, json
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import celltypist

SAMP, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
ANN = "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv"
MODEL = "data/fibrosis/models/Human_Lung_Atlas.pkl"

HLCA2C = {
    "AT1": "AT1", "AT2": "AT2", "AT2 proliferating": "AT2", "AT0": "AT2",
    "Basal resting": "Basal", "Suprabasal": "Basal", "Hillock-like": "Basal",
    "Multiciliated (non-nasal)": "Multiciliated", "Multiciliated (nasal)": "Multiciliated",
    "Deuterosomal": "Multiciliated",
    "Club (non-nasal)": "Secretory", "Club (nasal)": "Secretory", "pre-TB secretory": "Secretory",
    "Goblet (bronchial)": "Goblet", "Goblet (subsegmental)": "Goblet", "Goblet (nasal)": "Goblet",
    "SMG mucous": "Goblet", "SMG serous (bronchial)": "Secretory", "SMG serous (nasal)": "Secretory",
    "SMG duct": "Secretory",
    "Alveolar fibroblasts": "Fibroblast", "Adventitial fibroblasts": "Fibroblast",
    "Peribronchial fibroblasts": "Fibroblast", "Subpleural fibroblasts": "Fibroblast",
    "Myofibroblasts": "Fibroblast",
    "Smooth muscle": "SMC/Pericyte", "Smooth muscle FAM83D+": "SMC/Pericyte",
    "SM activated stress response": "SMC/Pericyte", "Pericytes": "SMC/Pericyte",
    "EC aerocyte capillary": "Capillary", "EC general capillary": "Capillary",
    "EC venous pulmonary": "Venous", "EC venous systemic": "Venous", "EC arterial": "Arterial",
    "Lymphatic EC mature": "Lymphatic", "Lymphatic EC differentiating": "Lymphatic",
    "Lymphatic EC proliferating": "Lymphatic",
    "Alveolar macrophages": "Alveolar Mph", "Alveolar Mph CCL3+": "Alveolar Mph",
    "Alveolar Mph MT-positive": "Alveolar Mph", "Alveolar Mph proliferating": "Alveolar Mph",
    "Interstitial Mph perivascular": "Interstitial Mph/Mono", "Monocyte-derived Mph": "Interstitial Mph/Mono",
    "Classical monocytes": "Interstitial Mph/Mono", "Non-classical monocytes": "Interstitial Mph/Mono",
    "CD4 T cells": "T cells", "CD8 T cells": "T cells", "T cells proliferating": "T cells",
    "NK cells": "NK", "B cells": "B cells", "Plasma cells": "Plasma", "Mast cells": "Mast",
    "DC1": "DCs", "DC2": "DCs", "Migratory DCs": "DCs", "Plasmacytoid DCs": "DCs",
}
AUTH2C = {
    "AT1": "AT1", "AT2": "AT2", "Proliferating AT2": "AT2", "Basal": "Basal",
    "Multiciliated": "Multiciliated", "Secretory": "Secretory", "Goblet": "Goblet",
    "Alveolar FBs": "Fibroblast", "Adventitial FBs": "Fibroblast", "Subpleural FBs": "Fibroblast",
    "Myofibroblasts": "Fibroblast", "SMCs/Pericytes": "SMC/Pericyte",
    "Capillary": "Capillary", "Venous": "Venous", "Arteriole": "Arterial", "Lymphatic": "Lymphatic",
    "Alveolar Macrophages": "Alveolar Mph", "Interstitial Macrophages": "Interstitial Mph/Mono",
    "Monocytes/MDMs": "Interstitial Mph/Mono", "CD4+ T-cells": "T cells", "CD8+ T-cells": "T cells",
    "Tregs": "T cells", "Proliferating T-cells": "T cells", "NK/NKT": "NK", "B cells": "B cells",
    "Plasma": "Plasma", "Mast": "Mast", "cDCs": "DCs", "pDCs": "DCs", "Migratory DCs": "DCs",
}
# authors' disease/transitional states with no healthy-HLCA counterpart
DISEASE_STATES = ["Activated Fibrotic FBs", "Inflammatory FBs", "Proliferating FBs", "Transitional AT2",
                  "KRT5-/KRT17+", "RASC", "SPP1+ Macrophages", "Macrophages - IFN-activated",
                  "Proliferating Myeloid", "Neutrophils"]

ann = pd.read_csv(ANN, usecols=["full_cell_id", "sample", "final_CT", "annotation_type", "CNiche",
                                "x_centroid", "y_centroid", "tma"]).set_index("full_cell_id")
model = celltypist.models.Model.load(MODEL)
frames = []
for f in sorted(glob.glob(f"{SAMP}/*.npz")):
    z = np.load(f, allow_pickle=True)
    M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).astype(np.float32)
    lib = np.asarray(M.sum(1)).ravel(); ok = lib > 0
    M = sp.diags(1e4 / lib[ok]) @ M[ok]; M.data = np.log1p(M.data)
    a = ad.AnnData(X=M.tocsr(), obs=pd.DataFrame(index=z["cells"][ok]),
                   var=pd.DataFrame(index=z["genes"]))
    pred = celltypist.annotate(a, model=model, majority_voting=False)
    lab = pred.predicted_labels["predicted_labels"].astype(str)
    conf = pred.probability_matrix.max(1)
    df = pd.DataFrame({"hlca": lab, "hlca_prob": conf.values}, index=a.obs_names)
    frames.append(df)
    print(os.path.basename(f), len(df), "cells", flush=True)
P = pd.concat(frames).join(ann, how="left")
P["hlca_coarse"] = P["hlca"].map(HLCA2C)
P["auth_coarse"] = P["final_CT"].map(AUTH2C)
P.to_csv(f"{OUT}/hlca_predictions.csv.gz")

m = P.dropna(subset=["auth_coarse", "hlca_coarse"])
acc = float((m["auth_coarse"] == m["hlca_coarse"]).mean())
per = {}
for c in sorted(m["auth_coarse"].unique()):
    t = m["auth_coarse"] == c; p = m["hlca_coarse"] == c
    rec = float((t & p).sum() / t.sum()); prec = float((t & p).sum() / max(p.sum(), 1))
    per[c] = dict(n=int(t.sum()), recall=round(rec, 3), precision=round(prec, 3),
                  f1=round(2 * rec * prec / (rec + prec + 1e-12), 3))
dis = {}
for s in DISEASE_STATES:
    x = P[P["final_CT"] == s]
    if len(x):
        dis[s] = dict(n=len(x), assigned_to=x["hlca_coarse"].fillna(x["hlca"]).value_counts(normalize=True)
                      .round(3).head(3).to_dict())
summary = dict(cells_total=len(P), cells_comparable=len(m), coarse_accuracy=round(acc, 3),
               per_class=per, disease_states=dis)
json.dump(summary, open(f"{OUT}/hlca_validation.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
