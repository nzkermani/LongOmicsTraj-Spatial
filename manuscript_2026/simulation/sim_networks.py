"""
Simulation with known rewiring: calibration and power of
  (A) the donor-level network test (split-half disattenuated similarity, donor relabelling;
      identical statistic to celltype_networks.py),
  (C) the donor-level edge test (Welch t on Fisher-z of per-donor networks, BH),
  (P) a pooled-cell differential-correlation test (Fisher z on pooled correlations, BH; the
      test DGCA ddcorAll applies for Pearson correlations; checked against DGCA in check_dgca.R).

Generative model (per cell, G genes, factor model with donor heterogeneity):
  x = L_d f + e,  f ~ N(0, I_F),  e ~ N(0, I);  L_d = L_group + tau * N(0, 1) (donor-specific)
  counts ~ Poisson(lib * exp(mu_g + 0.5 * x)), analysed as log1p(CP10k).
Rewiring: in disease, module 1 loadings of half its genes are multiplied by (1 - 2*delta)
(delta = 0 null; delta = 1 sign flip), so those gene pairs change correlation; other pairs do not.
Usage: python sim_networks.py OUT.csv [NREP]
"""
import sys, itertools
import numpy as np, pandas as pd
from scipy.stats import ttest_ind, norm
from statsmodels.stats.multitest import multipletests

OUT = sys.argv[1]; NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 50
G, F, MOD = 60, 4, 15                    # 4 modules of 15 genes
N_HALF_REP = 3
rng0 = np.random.default_rng(2026)
L0 = np.zeros((G, F))
for m in range(F):
    L0[m * MOD:(m + 1) * MOD, m] = rng0.uniform(0.6, 1.0, MOD)
mu = rng0.normal(0.0, 0.7, G)
rewired = np.zeros(G, bool); rewired[:MOD // 2] = True      # genes 0..6 of module 1
iu = np.triu_indices(G, 1)


def pop_corr(L):
    S = L @ L.T + np.eye(G); d = np.sqrt(np.diag(S))
    return (S / np.outer(d, d))[iu]


def true_edges(delta):
    LD = L0.copy(); LD[rewired, 0] *= (1 - 2 * delta)
    return np.abs(pop_corr(LD) - pop_corr(L0)) > 0.02      # pairs whose latent correlation changes


def simulate_unit(L, n, rng):
    f = rng.normal(size=(n, F)); x = f @ L.T + rng.normal(size=(n, G))
    lib = rng.lognormal(np.log(200), 0.4, n)[:, None]
    y = rng.poisson(lib / G * np.exp(mu + 0.5 * x))
    s = y.sum(1, keepdims=True); s[s == 0] = 1
    return np.log1p(y / s * 1e4)


def corr(M):
    sd = M.std(0); ok = sd > 0
    C = np.full((G, G), np.nan); C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok].T)
    return C[iu]


def sim(a, b):
    k = ~np.isnan(a) & ~np.isnan(b)
    return np.corrcoef(a[k], b[k])[0, 1]


def one(nH, nD, ncell, tau, delta, rng, max_perm=3000):
    LH = L0
    LD = L0.copy(); LD[rewired, 0] *= (1 - 2 * delta)
    units = [("H", simulate_unit(LH + tau * rng.normal(size=L0.shape), ncell, rng)) for _ in range(nH)] + \
            [("D", simulate_unit(LD + tau * rng.normal(size=L0.shape), ncell, rng)) for _ in range(nD)]
    n_use = ncell // 2 * 2
    halves, full = [], []
    for _, A in units:
        hs = []
        for _ in range(N_HALF_REP):
            i = rng.permutation(len(A))[:n_use]
            hs.append((corr(A[i[:n_use // 2]]), corr(A[i[n_use // 2:]])))
        halves.append(hs); full.append(corr(A))
    U = len(units)
    rel = [np.mean([sim(a, b) for a, b in h]) for h in halves]
    S = np.full((U, U), np.nan)
    for a, b in itertools.combinations(range(U), 2):
        v = np.mean([np.mean([sim(x, y) for x in ha for y in hb]) for ha, hb in zip(halves[a], halves[b])])
        S[a, b] = S[b, a] = v / np.sqrt(max(rel[a], 1e-6) * max(rel[b], 1e-6))

    def stat(h):
        h = set(h); o = [u for u in range(U) if u not in h]
        hh = [S[a, b] for a, b in itertools.combinations(sorted(h), 2)]
        hp = [S[a, b] for a in h for b in o]
        return np.mean(hh) - np.mean(hp)
    obs = stat(range(nH))
    combos = list(itertools.combinations(range(U), nH)) if _ncomb(U, nH) <= max_perm else \
        [tuple(rng.choice(U, nH, replace=False)) for _ in range(max_perm)]
    null = np.array([stat(c) for c in combos])
    pA = (np.sum(null >= obs - 1e-12) + (0 if _ncomb(U, nH) <= max_perm else 1)) / \
         (len(null) + (0 if _ncomb(U, nH) <= max_perm else 1))
    # C. donor-level edges
    Z = np.arctanh(np.clip(np.array(full), -0.999, 0.999))
    pe = ttest_ind(Z[nH:], Z[:nH], axis=0, equal_var=False).pvalue
    qe = multipletests(np.nan_to_num(pe, nan=1.0), method="fdr_bh")[1]
    # P. pooled-cell Fisher z (DGCA-style)
    XH = np.vstack([A for g, A in units if g == "H"]); XD = np.vstack([A for g, A in units if g == "D"])
    n = min(len(XH), len(XD))
    XH = XH[rng.permutation(len(XH))[:n]]; XD = XD[rng.permutation(len(XD))[:n]]
    zH = np.arctanh(np.clip(corr(XH), -0.999, 0.999)); zD = np.arctanh(np.clip(corr(XD), -0.999, 0.999))
    zz = (zD - zH) / np.sqrt(2 / (n - 3))
    pp = 2 * norm.sf(np.abs(np.nan_to_num(zz)))
    qp = multipletests(pp, method="fdr_bh")[1]
    true_edge = true_edges(delta); tot_true = true_edge.sum()

    def summ(q):
        call = q < 0.05
        return dict(any=float(call.any()), frac_called=call.mean(),
                    fp_frac=(call & ~true_edge).sum() / (~true_edge).sum(),
                    recall=(call & true_edge).sum() / tot_true if tot_true else np.nan,
                    n_true=int(tot_true),
                    fdp=(call & ~true_edge).sum() / max(call.sum(), 1))
    return dict(pA=pA, **{f"edge_{k}": v for k, v in summ(qe).items()},
                **{f"pooled_{k}": v for k, v in summ(qp).items()})


def _ncomb(n, k):
    from math import comb
    return comb(n, k)


if __name__ == "__main__":
    grid = []
    for tau in (0.1, 0.25):                                   # donor heterogeneity
        for (nH, nD) in ((3, 3), (6, 8), (10, 10)):
            for ncell in (150, 600):
                for delta in (0.0, 0.25, 0.5, 1.0):
                    grid.append((tau, nH, nD, ncell, delta))
    rows = []
    for gi, (tau, nH, nD, ncell, delta) in enumerate(grid):
        rng = np.random.default_rng(1000 + gi)
        for r in range(NREP):
            rows.append(dict(tau=tau, nH=nH, nD=nD, ncell=ncell, delta=delta, rep=r,
                             **one(nH, nD, ncell, tau, delta, rng)))
        d = pd.DataFrame([x for x in rows if (x["tau"], x["nH"], x["ncell"], x["delta"]) == (tau, nH, ncell, delta)])
        print(f"tau={tau} {nH}v{nD} cells={ncell} delta={delta}: rejectA={np.mean(d.pA < 0.05):.2f} "
              f"edge_any={d.edge_any.mean():.2f} edge_recall={d.edge_recall.mean():.2f} "
              f"pooled_fp={d.pooled_fp_frac.mean():.3f} pooled_recall={d.pooled_recall.mean():.2f}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
