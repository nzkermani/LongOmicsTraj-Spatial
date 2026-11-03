"""
Build cell x gene count matrices for selected Vannan et al. (GSE250346) Xenium
samples from their per-sample transcripts.csv.gz, keeping only cells that the
authors annotated (cells_partitioned_by_annotation.csv: final cell types,
niches, pathology region, centroids).

Filters follow the GEO README: qv >= 20; drop NegControlProbe/NegControlCodeword/
UnassignedCodeword features and UNASSIGNED cells.

GEO file names use the OLD sample names (e.g. VUILD104MA1) while the annotation
table uses the corrected ones (e.g. VUILD104MF), and cell_ids in TMA1-4 files
are not prefixed. Each file is therefore matched to the annotation sample (same
donor ID) whose annotated centroids best agree with per-cell mean transcript
positions (median distance reported).
Usage: python build_counts.py OUTDIR GSM_FILE_NAME [GSM_FILE_NAME ...]
"""
import sys, os, re, subprocess
import numpy as np
import pandas as pd
import scipy.sparse as sp

ANN = "data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/samples"
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
ann = pd.read_csv(ANN, usecols=["sample", "cell_id", "x_centroid", "y_centroid"])
BAD = ("NegControlProbe", "NegControlCodeword", "UnassignedCodeword", "BLANK", "Deprecated")

for fname in sys.argv[2:]:
    gsm = fname.split("_")[0]
    old = re.search(r"(THD\d+|VUHD\d+[AB]?|TILD\d+|VUILD\d+)", fname).group(1)
    donor = re.match(r"(THD\d+|VUHD\d+|TILD\d+|VUILD\d+)", old).group(1)
    url = f"{BASE}/{gsm[:-3]}nnn/{gsm}/suppl/{fname}"
    local = os.path.join(out, fname)
    subprocess.run(["curl", "-s", "-L", "--retry", "3", "--max-time", "3600", "-o", local, url], check=True)
    parts, pos = [], []
    for ch in pd.read_csv(local, chunksize=2_000_000,
                          usecols=["cell_id", "feature_name", "qv", "x_location", "y_location"],
                          dtype={"cell_id": str, "feature_name": str}):
        ch = ch[(ch["qv"] >= 20) & (ch["cell_id"] != "UNASSIGNED")]
        ch = ch[~ch["feature_name"].str.startswith(BAD)]
        ch["cell_id"] = ch["cell_id"].str.split("_").str[-1]          # strip any prefix
        parts.append(ch.groupby(["cell_id", "feature_name"]).size())
        pos.append(ch.groupby("cell_id")[["x_location", "y_location"]].agg(["sum", "count"]))
    os.remove(local)
    cnt = pd.concat(parts).groupby(level=[0, 1]).sum()
    P = pd.concat(pos).groupby(level=0).sum()
    cx = P[("x_location", "sum")] / P[("x_location", "count")]
    cy = P[("y_location", "sum")] / P[("y_location", "count")]

    # match to the corrected sample name via centroid agreement
    best = None
    for cand in sorted(ann.loc[ann["sample"].str.startswith(donor), "sample"].unique()):
        a = ann[ann["sample"] == cand].set_index("cell_id")
        common = a.index.intersection(cx.index)
        if len(common) < 50:
            continue
        d = np.hypot(a.loc[common, "x_centroid"] - cx[common], a.loc[common, "y_centroid"] - cy[common])
        score = (float(np.median(d)), -len(common))
        if best is None or score < best[0]:
            best = (score, cand, a.loc[common])
    if best is None:
        print(f"{fname}: no matching annotated sample for donor {donor}", flush=True); continue
    (med, negn), sample, a = best
    cells = a.index.to_numpy()
    sub = cnt[cnt.index.get_level_values(0).isin(cells)]
    genes = np.array(sorted(sub.index.get_level_values(1).unique()))
    ci = {c: i for i, c in enumerate(cells)}; gi = {g: j for j, g in enumerate(genes)}
    r = [ci[c] for c in sub.index.get_level_values(0)]; c_ = [gi[g] for g in sub.index.get_level_values(1)]
    M = sp.csr_matrix((sub.values, (r, c_)), shape=(len(cells), len(genes)))
    np.savez_compressed(os.path.join(out, f"{sample}.npz"), data=M.data, indices=M.indices,
                        indptr=M.indptr, shape=M.shape, cells=np.array([f"{sample}_{c}" for c in cells]),
                        genes=genes)
    print(f"{old} -> {sample}: matched cells={len(cells)} median centroid offset={med:.2f} um "
          f"genes={len(genes)} total counts={int(M.sum())}", flush=True)
