"""
Per-cell-type gene networks: healthy vs pulmonary fibrosis (Vannan et al. 2025,
GSE250346 Xenium, 343-gene panel), with donor-level statistics.

Units: DONORS. Healthy: VUHD069, VUHD095, VUHD113, VUHD116 (cores A+B pooled),
THD0008, THD0011. PF: TILD117, VUILD102, VUILD104, VUILD105, VUILD48, VUILD78,
VUILD91, VUILD96, each with a less-fibrotic (LF) and more-fibrotic (MF) core.

For each cell type (label column chosen on the command line, default the
authors' final_CT) present with >= MIN_CELLS cells in enough donors:
  genes: detected in >= 10% of that type's cells (pooled), top N_GENES by mean;
  expression: counts renormalised within the panel to 1e4, log1p;
  network: gene-gene Pearson correlation across that donor's cells of the type,
    cells subsampled to n = min(available, CAP) per network;
  similarity between two networks: correlation of their edge weights,
    disattenuated by each network's split-half reliability (1 = self).

Tests (exact, donor-level):
  A. Healthy vs PF (PF represented by its MF core):
     T = mean sim(H,H) - mean sim(H,PF); all C(14,6) = 3,003 relabellings.
  B. Progression within PF (paired, LF vs MF):
     per donor, d = mean sim(MF, healthy) - mean sim(LF, healthy);
     exact sign-flip over 2^k donors. Negative = MF further from healthy.
  C. Edges: per edge, Fisher-z across donors, Welch t healthy vs PF-MF,
     BH-adjusted (donor = unit), reported as exploratory.
Usage: python celltype_networks.py SAMPLES_DIR LABELS_CSV OUT_DIR [label_column]
"""
import sys, os, json, itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import ttest_ind

SAMP, LABELS, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
LABCOL = sys.argv[4] if len(sys.argv) > 4 else "final_CT"
os.makedirs(OUT, exist_ok=True)
MIN_CELLS, CAP, N_GENES, N_REP = int(os.environ.get("MIN_CELLS", "150")), 800, 80, 10
RESID = os.environ.get("RESID", "0") == "1"   # regress each gene on log library size within each network
SUBSTATE_K = int(os.environ.get("SUBSTATE_K", "0"))   # >0: match sub-state composition across units
comp_out = {}
TMA = {"VUHD116": "TMA1", "VUHD069": "TMA2", "VUHD095": "TMA2", "VUHD113": "TMA2", "THD0008": "TMA3",
       "THD0011": "TMA4", "VUILD102": "TMA1", "VUILD96": "TMA1", "VUILD104": "TMA2", "VUILD105": "TMA2",
       "VUILD48": "TMA2", "TILD117": "TMA4", "VUILD78": "TMA4", "VUILD91": "TMA4"}
rng = np.random.default_rng(0)

HEALTHY = {"VUHD069": ["VUHD069"], "VUHD095": ["VUHD095"], "VUHD113": ["VUHD113"],
           "VUHD116": ["VUHD116A", "VUHD116B"], "THD0008": ["THD0008"], "THD0011": ["THD0011"]}
PF = ["TILD117", "VUILD102", "VUILD104", "VUILD105", "VUILD48", "VUILD78", "VUILD91", "VUILD96"]
UNITS = {**{d: s for d, s in HEALTHY.items()},
         **{f"{d}_LF": [f"{d}LF"] for d in PF}, **{f"{d}_MF": [f"{d}MF"] for d in PF}}

lab = pd.read_csv(LABELS, index_col=0, usecols=lambda c: c in ("full_cell_id", "Unnamed: 0", LABCOL))
lab = lab[LABCOL].dropna().astype(str)
lab = lab[~lab.index.duplicated()]          # cells in overlapping pathology regions appear twice

# ---- load all samples into one log-normalised matrix -----------------------
X, cells, genes = [], [], None
for unit, samples in UNITS.items():
    for s in samples:
        z = np.load(f"{SAMP}/{s}.npz", allow_pickle=True)
        M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).astype(np.float32)
        g = list(z["genes"])
        if genes is None:
            genes = sorted(set(g))
        idx = [g.index(x) if x in g else -1 for x in genes]
        cols = np.array([i if i >= 0 else 0 for i in idx]); miss = np.array([i < 0 for i in idx])
        M = M[:, cols].tolil(); M[:, np.where(miss)[0]] = 0; M = M.tocsr()
        X.append(M); cells += [(unit, c) for c in z["cells"]]
X = sp.vstack(X).tocsr()
lib = np.asarray(X.sum(1)).ravel()
cid_all = np.array([c for _, c in cells])
keep = (lib > 0) & ~pd.Series(cid_all).duplicated().to_numpy()   # drop empty duplicate rows
X, lib = X[keep], lib[keep]; cells = [c for c, k in zip(cells, keep) if k]
loglib_all = np.log(lib)
X = sp.diags(1e4 / lib) @ X; X.data = np.log1p(X.data); X = X.tocsr()
unit_of = np.array([u for u, _ in cells]); cid = np.array([c for _, c in cells])
ct = lab.reindex(cid).to_numpy()
genes = np.array(genes)
print(f"{X.shape[0]} cells, {len(genes)} genes, {len(UNITS)} units; label column {LABCOL}", flush=True)

H_units = list(HEALTHY); LF_units = [f"{d}_LF" for d in PF]; MF_units = [f"{d}_MF" for d in PF]
iu = None


def corr(M):
    sd = M.std(0); ok = sd > 0
    C = np.full((M.shape[1], M.shape[1]), np.nan)
    C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok].T)
    return C[iu]


def sim(a, b):
    k = ~np.isnan(a) & ~np.isnan(b)
    return np.corrcoef(a[k], b[k])[0, 1] if k.sum() > 10 else np.nan


results, edges_out = {}, []
for t in sorted(pd.Series(ct).dropna().unique()):
    m_t = ct == t
    n_by = pd.Series(unit_of[m_t]).value_counts()
    okH = [u for u in H_units if n_by.get(u, 0) >= MIN_CELLS]
    okP = [d for d in PF if n_by.get(f"{d}_LF", 0) >= MIN_CELLS and n_by.get(f"{d}_MF", 0) >= MIN_CELLS]
    okMF = [d for d in PF if n_by.get(f"{d}_MF", 0) >= MIN_CELLS]
    if len(okH) < 4 or len(okMF) < 4:
        continue
    Xt = X[m_t]
    if os.environ.get("PARENT_GENES", "0") == "1" and "|" in t:
        # sub-state labels: pick network genes from ALL cells of the parent type, so they match the
        # genes excluded from sub-state clustering (substate_labels.py DISJOINT=1)
        par = t.split("|")[0]
        Xp = X[pd.Series(ct).astype(str).str.startswith(par + "|").to_numpy()]
        det = np.asarray((Xp > 0).mean(0)).ravel(); mean = np.asarray(Xp.mean(0)).ravel()
    else:
        det = np.asarray((Xt > 0).mean(0)).ravel(); mean = np.asarray(Xt.mean(0)).ravel()
    cand = np.where(det >= 0.10)[0]
    gsel = cand[np.argsort(mean[cand])[::-1][:N_GENES]]
    if len(gsel) < 20:
        continue
    iu = np.triu_indices(len(gsel), 1)
    units = okH + [f"{d}_LF" for d in okP] + [f"{d}_MF" for d in okMF]
    units = list(dict.fromkeys(units))
    # optional sub-state matching: k-means sub-states on all panel genes (pooled cells of
    # this type), then each unit is resampled to the same pooled sub-state composition
    sub = None
    if SUBSTATE_K > 0:
        from sklearn.decomposition import PCA
        from sklearn.cluster import KMeans
        Z = Xt.toarray(); Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-6)
        P = PCA(n_components=15, random_state=0).fit_transform(Z)
        sub = KMeans(SUBSTATE_K, n_init=10, random_state=0).fit_predict(P)
        target = np.bincount(sub, minlength=SUBSTATE_K) / len(sub)
        u_of = unit_of[m_t]
        comp = {u: np.bincount(sub[u_of == u], minlength=SUBSTATE_K) for u in units}
        cap_n = min(int(np.floor(min(comp[u][s] / target[s] for s in range(SUBSTATE_K) if target[s] > 0)))
                    for u in units)
        cap_n = min(cap_n, CAP)
        comp_out[t] = dict(target=np.round(target, 3).tolist(),
                           healthy=np.round(np.mean([comp[u] / comp[u].sum() for u in units if u in okH], 0), 3).tolist(),
                           pf_mf=np.round(np.mean([comp[u] / comp[u].sum() for u in units if u.endswith("_MF")], 0), 3).tolist(),
                           matched_cells_per_network=int(cap_n))
        if cap_n < 100:
            print(f"{t}: too few cells after sub-state matching ({cap_n}); skipped", flush=True)
            continue
    mats = {}
    for u in units:
        idx_u = np.where(unit_of[m_t] == u)[0]
        if sub is not None:
            want = np.floor(target * cap_n).astype(int)
            pick = []
            for s in range(SUBSTATE_K):
                pool = idx_u[sub[idx_u] == s]
                pick.append(rng.choice(pool, size=min(want[s], len(pool)), replace=False))
            idx_u = np.concatenate(pick)
        A = Xt[idx_u][:, gsel].toarray()
        if RESID:
            L = loglib_all[m_t][idx_u]
            D = np.c_[np.ones_like(L), L - L.mean()]
            A = A - D @ np.linalg.lstsq(D, A, rcond=None)[0]
        mats[u] = A
    n_use = min(CAP, min(len(v) for v in mats.values())) // 2 * 2
    # split-half networks per unit, repeated
    halves = {u: [] for u in units}; full = {}
    for u in units:
        A = mats[u]
        for _ in range(N_REP):
            i = rng.permutation(len(A))[:n_use]
            halves[u].append((corr(A[i[: n_use // 2]]), corr(A[i[n_use // 2:]])))
        full[u] = corr(A[rng.permutation(len(A))[:n_use]])
    rel = {u: np.nanmean([sim(a, b) for a, b in halves[u]]) for u in units}
    S = pd.DataFrame(np.nan, index=units, columns=units)
    for a_, b_ in itertools.combinations(units, 2):
        v = np.nanmean([np.mean([sim(x, y) for x in ha for y in hb])
                        for ha, hb in zip(halves[a_], halves[b_])])
        S.loc[a_, b_] = S.loc[b_, a_] = v / np.sqrt(max(rel[a_], 1e-6) * max(rel[b_], 1e-6))

    # A. healthy vs PF(MF), exact donor relabelling
    pool = okH + [f"{d}_MF" for d in okMF]

    def stat(hset):
        hh = [S.loc[a, b] for a, b in itertools.combinations(hset, 2)]
        hp = [S.loc[a, b] for a in hset for b in pool if b not in hset]
        return np.nanmean(hh) - np.nanmean(hp)
    obs = stat(okH)
    null = np.array([stat(list(c)) for c in itertools.combinations(pool, len(okH))])
    pA = float((null >= obs - 1e-12).mean())
    # stratified: permute disease labels only within TMA1, TMA2, TMA4 (TMA3 has no PF here)
    don = lambda u: u.split("_")[0]
    strata = {}
    for u in pool:
        if TMA[don(u)] != "TMA3":
            strata.setdefault(TMA[don(u)], []).append(u)
    hS = [u for u in okH if TMA[don(u)] != "TMA3"]
    if all(any(u in hS for u in v) and any(u not in hS for u in v) for v in strata.values()):
        per_stratum = [list(itertools.combinations(v, sum(u in hS for u in v))) for v in strata.values()]
        pool_bak = pool
        pool = [u for v in strata.values() for u in v]
        obsS = stat(hS)
        nullS = np.array([stat([u for grp in combo for u in grp]) for combo in itertools.product(*per_stratum)])
        pA_strat = float((nullS >= obsS - 1e-12).mean()); n_strat = len(nullS)
        pool = pool_bak
    else:
        pA_strat, n_strat = float("nan"), 0

    # B. paired LF vs MF distance to healthy
    dvals = []
    for d in okP:
        sMF = np.nanmean([S.loc[f"{d}_MF", h] for h in okH])
        sLF = np.nanmean([S.loc[f"{d}_LF", h] for h in okH])
        dvals.append(sMF - sLF)
    dvals = np.array(dvals)
    if len(dvals) >= 3:
        flips = np.array(list(itertools.product([1, -1], repeat=len(dvals))))
        nullB = (flips * dvals).mean(1)
        pB = float((nullB <= dvals.mean() + 1e-12).mean())     # one-sided: MF further from healthy
    else:
        pB = np.nan

    # C. edge-level, donors as units (Fisher z of full networks)
    Zh = np.array([np.arctanh(np.clip(full[u], -0.999, 0.999)) for u in okH])
    Zp = np.array([np.arctanh(np.clip(full[f"{d}_MF"], -0.999, 0.999)) for d in okMF])
    tt = ttest_ind(Zp, Zh, axis=0, equal_var=False, nan_policy="omit")
    p = np.asarray(tt.pvalue, float); ok = ~np.isnan(p)
    q = np.full_like(p, np.nan)
    if ok.any():
        ps = p[ok]; o = np.argsort(ps); n = len(ps)
        qq = ps[o] * n / np.arange(1, n + 1); qq = np.minimum.accumulate(qq[::-1])[::-1]
        tmp = np.empty(n); tmp[o] = np.minimum(qq, 1); q[ok] = tmp
    g1, g2 = gsel[iu[0]], gsel[iu[1]]
    for k in np.argsort(np.nan_to_num(p, nan=1))[:15]:
        edges_out.append(dict(cell_type=t, gene1=genes[g1[k]], gene2=genes[g2[k]],
                              r_healthy=float(np.tanh(np.nanmean(Zh[:, k]))),
                              r_pf_mf=float(np.tanh(np.nanmean(Zp[:, k]))),
                              t=float(tt.statistic[k]), p=float(p[k]), q=float(q[k])))
    n_sig = int(np.nansum(q < 0.05))

    hh = np.nanmean([S.loc[a, b] for a, b in itertools.combinations(okH, 2)])
    hp = np.nanmean([S.loc[a, f"{d}_MF"] for a in okH for d in okMF])
    pp = np.nanmean([S.loc[f"{a}_MF", f"{b}_MF"] for a, b in itertools.combinations(okMF, 2)])
    results[t] = dict(n_genes=int(len(gsel)), cells_per_network=int(n_use),
                      donors_healthy=len(okH), donors_pf_mf=len(okMF), donors_paired=len(okP),
                      sim_HH=round(float(hh), 3), sim_H_PF=round(float(hp), 3), sim_PF_PF=round(float(pp), 3),
                      p_healthy_vs_pf=pA, n_relabellings=len(null),
                      p_healthy_vs_pf_TMA_stratified=pA_strat, n_stratified=n_strat,
                      mean_MF_minus_LF_sim_to_healthy=round(float(dvals.mean()), 4) if len(dvals) else None,
                      p_MF_further_than_LF=pB, n_edges=int(len(p)), edges_q05=n_sig)
    S.to_csv(f"{OUT}/similarity_{t.replace('/', '_').replace(' ', '_')}.csv")
    print(f"{t:28s} genes={len(gsel):3d} n={n_use:4d} H={len(okH)} PF={len(okMF)} paired={len(okP)} | "
          f"HH={hh:.3f} H-PF={hp:.3f} PF-PF={pp:.3f} pA={pA:.4f} pA_TMA={pA_strat:.3f}({n_strat}) | MF-LF={dvals.mean() if len(dvals) else float('nan'):+.3f} "
          f"pB={pB:.3f} | edges q<0.05: {n_sig}/{len(p)}", flush=True)

json.dump(results, open(f"{OUT}/celltype_network_tests.json", "w"), indent=1)
if comp_out:
    json.dump(comp_out, open(f"{OUT}/substate_composition.json", "w"), indent=1)
pd.DataFrame(edges_out).to_csv(f"{OUT}/top_edges.csv", index=False)
