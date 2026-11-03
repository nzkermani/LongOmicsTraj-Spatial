"""
DLPFC steps 3-4: per-window gene networks and calibrated cross-sample query.

Windows: the core (10-90% of the way through) of each inferred depth domain,
named by its majority manual label (naming only; boundaries come from step 2).
Domains given the same name are pooled.

Genes: a shared set of highly variable genes (HVG in at least 8 of 12
sections, top N_GENES by mean variance rank).

Query: for every pair of sections and every window present in both,
compare the gene-gene correlation networks with
  (a) naive differential-edge rate: fraction of gene pairs whose Fisher-z
      difference has BH q < 0.05 (assumes spots are independent), and
  (b) network similarity: Pearson r between the two correlation matrices.
Each section's window is split into two random halves (size h, matched
between the two sections, capped at CAP/2). Similarity between sections is
divided by each section's own split-half similarity (disattenuation), so it
is comparable across windows of different size: 1 = as similar as the
section is to itself. Edge-wise differences use Fisher z; their threshold is
set empirically from adjacent-section pairs (99.9th percentile), and the
naive BH rate (which assumes independent spots) is reported for contrast.

Pair types (spatialLIBD design, Maynard et al. 2021): adjacent sections,
sections ~300 um apart within a donor, and sections from different donors.
Adjacent pairs act as the empirical null.
"""
import json, itertools
import numpy as np
import anndata as ad
import scipy.sparse as sp
from scipy.stats import norm

DATA = "data/dlpfc"
import sys
RES = sys.argv[1] if len(sys.argv) > 1 else "dlpfc_out/results"
TAG = sys.argv[2] if len(sys.argv) > 2 else ""          # e.g. "min_fold_" for GASTON outputs
N_GENES, CAP, N_REP, MIN_SPOTS = 150, 800, 10, 200
rng = np.random.default_rng(0)

DONORS = {1: ["151507", "151508", "151509", "151510"],
          2: ["151669", "151670", "151671", "151672"],
          3: ["151673", "151674", "151675", "151676"]}
ADJ = {("151507", "151508"), ("151509", "151510"), ("151669", "151670"),
       ("151671", "151672"), ("151673", "151674"), ("151675", "151676")}
SAMPLES = [s for v in DONORS.values() for s in v]
DONOR_OF = {s: d for d, v in DONORS.items() for s in v}
WINDOWS = ["L3", "L4", "L5", "L6", "WM"]


def pair_type(a, b):
    if DONOR_OF[a] != DONOR_OF[b]:
        return "between donors"
    return "adjacent" if (a, b) in ADJ or (b, a) in ADJ else "~300 um apart"


def lognorm(sample):
    a = ad.read_h5ad(f"{DATA}/{sample}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel()
    keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]
    Xn.data = np.log1p(Xn.data)
    return Xn.tocsr(), np.array(a.var_names), np.array(a.obs_names)[keep]


def main():
    data, hv_rank = {}, {}
    for s in SAMPLES:
        Xn, genes, bcs = lognorm(s)
        r = np.load(f"{RES}/{s}_{TAG}depth.npz", allow_pickle=True)
        assert (r["barcodes"] == bcs).all()
        mean = np.asarray(Xn.mean(0)).ravel()
        var = np.asarray(Xn.multiply(Xn).mean(0)).ravel() - mean**2
        order = np.argsort(var)[::-1]
        rank = np.empty(len(var)); rank[order] = np.arange(len(var))
        hv_rank[s] = dict(zip(genes, rank))
        names = r["names"][r["domain"]]
        core = (r["frac"] > 0.1) & (r["frac"] < 0.9)
        data[s] = dict(X=Xn, genes=genes, win=np.where(core, names, "edge"))

    common = set.intersection(*[set(v) for v in hv_rank.values()])
    cand = [g for g in common if sum(hv_rank[s][g] < 2000 for s in SAMPLES) >= 8]
    cand.sort(key=lambda g: np.mean([hv_rank[s][g] for s in SAMPLES]))
    gset = np.array(cand[:N_GENES])
    print(f"{len(cand)} genes pass the HVG filter; using {len(gset)}")

    mats = {}
    for s in SAMPLES:
        gi = [np.where(data[s]["genes"] == g)[0][0] for g in gset]
        M = data[s]["X"][:, gi].toarray()
        for w in WINDOWS:
            m = data[s]["win"] == w
            if m.sum() >= MIN_SPOTS:
                mats[(s, w)] = M[m]
    print("windows per section:", {s: [w for w in WINDOWS if (s, w) in mats] for s in SAMPLES})

    iu = np.triu_indices(len(gset), 1)

    def corr(M):
        sd = M.std(0); ok = sd > 0
        C = np.full((M.shape[1], M.shape[1]), np.nan)
        C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok].T)
        return C

    def sim(r1, r2):
        ok = ~np.isnan(r1) & ~np.isnan(r2)
        return np.corrcoef(r1[ok], r2[ok])[0, 1]

    def fz(r):
        return np.arctanh(np.clip(r, -0.999, 0.999))

    rows, zstore = [], {}
    for a, b in itertools.combinations(SAMPLES, 2):
        for w in WINDOWS:
            if (a, w) not in mats or (b, w) not in mats:
                continue
            A, B = mats[(a, w)], mats[(b, w)]
            n = min(len(A), len(B), CAP); h = n // 2
            raw, dis, zs = [], [], []
            for _ in range(N_REP):
                ia, ib = rng.permutation(len(A))[:2 * h], rng.permutation(len(B))[:2 * h]
                A1, A2 = corr(A[ia[:h]])[iu], corr(A[ia[h:]])[iu]
                B1, B2 = corr(B[ib[:h]])[iu], corr(B[ib[h:]])[iu]
                cross = np.mean([sim(x, y) for x in (A1, A2) for y in (B1, B2)])
                rel = np.sqrt(max(sim(A1, A2), 1e-6) * max(sim(B1, B2), 1e-6))
                raw.append(cross); dis.append(cross / rel)
                zs.append((fz(A1) - fz(B1)) / np.sqrt(2 / (h - 3)))   # edge-wise z
            rows.append(dict(a=a, b=b, window=w, type=pair_type(a, b), n_half=int(h),
                             similarity_raw=float(np.mean(raw)),
                             similarity_disattenuated=float(np.mean(dis))))
            zstore[(a, b, w)] = np.nanmean(np.abs(np.array(zs)), 0)

    # naive BH (assumes independent spots) and empirical null from adjacent pairs
    null = np.concatenate([zstore[(r["a"], r["b"], r["window"])] for r in rows
                           if r["type"] == "adjacent"])
    thr = np.nanquantile(null, 0.999)
    for r in rows:
        z = zstore[(r["a"], r["b"], r["window"])]; z = z[~np.isnan(z)]
        p = np.sort(2 * norm.sf(z)); m = len(p)
        crit = p <= 0.05 * np.arange(1, m + 1) / m
        r["naive_bh_rate"] = float((crit.nonzero()[0].max() + 1) / m if crit.any() else 0.0)
        r["empirical_rate"] = float((z > thr).mean())
    json.dump(dict(genes=list(gset), empirical_threshold=float(thr), rows=rows),
              open(f"{RES}/{TAG}step34_pairs.json", "w"), indent=1)

    print(f"empirical |z| threshold (99.9% of adjacent pairs): {thr:.2f}")
    for t in ["adjacent", "~300 um apart", "between donors"]:
        sub = [r for r in rows if r["type"] == t]
        med = lambda k: np.median([r[k] for r in sub])
        print(f"{t:15s} n={len(sub):3d}  sim raw {med('similarity_raw'):.3f}  "
              f"sim disattenuated {med('similarity_disattenuated'):.3f}  "
              f"naive BH rate {med('naive_bh_rate'):.4f}  empirical rate {med('empirical_rate'):.4f}")


if __name__ == "__main__":
    main()
