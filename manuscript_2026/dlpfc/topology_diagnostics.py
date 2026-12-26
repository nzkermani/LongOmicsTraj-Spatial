"""
Why is cross-donor topology agreement 46-48%? Diagnostics requested in review (Dec 2026).

Input: manual-layer pseudobulk (dlpfc_out/lot/lot_expression.csv, lot_metadata.csv; 12 sections x
3 windows, 1,929 genes) and the saved consensus-GASTON donor labels (results/dlpfc/ots_relative_hybrid.csv).
Workflow: donor-by-window means of the section profiles, consecutive changes, relative centring,
hybrid threshold (k = 0.25), up/flat/down per transition (identical to LongOmicsTraj and to
lot_threshold_fast.R; checked against the saved labels).
Outputs (OUT folder): topology_decomposition.csv, topology_diagnostics.csv, boot_ots_probs.npz.
"""
import itertools
import os
import sys

import numpy as np
import pandas as pd

B = os.environ.get("BASE", "/home/claude/longomicstraj-spatial/manuscript_2026")
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
E = pd.read_csv(f"{B}/dlpfc_out/lot/lot_expression.csv", index_col=0)
M = pd.read_csv(f"{B}/dlpfc_out/lot/lot_metadata.csv")
E = E[M.sample_id]
X = E.values
genes = E.index.values
V = ["upper", "deep", "WM"]
G = sorted(M.group.unique())
M["sec"] = M.subject_id.astype(str)
CATS = [f"{a}_{b}" for a in ("up", "flat", "down") for b in ("up", "flat", "down")]


def mad(a):
    med = np.median(a, axis=1, keepdims=True)
    return 1.4826 * np.median(np.abs(a - med), axis=1)


def deltas(meta, center="relative", unitcol="group"):
    units = sorted(meta[unitcol].unique())
    D = {}
    for u in units:
        mu = np.column_stack([X[:, ((meta[unitcol] == u) & (meta.visit == v)).values].mean(1) for v in V])
        D[u] = mu[:, 1:] - mu[:, :2]
    if center == "relative":
        off = np.array([np.median(D[u], 0) for u in units])
        ref = np.median(off, 0)
        D = {u: D[u] - (off[i] - ref) for i, u in enumerate(units)}
    return D


def thr(D, k=0.25):
    dm = np.column_stack([D[u] for u in D])
    tau = mad(dm)
    tb = np.median(tau[np.isfinite(tau) & (tau > 0)])
    return np.maximum(np.median(np.abs(dm)), k * np.maximum(tau, tb))


def labels(D, k=0.25, dg=None):
    dg = thr(D, k) if dg is None else dg
    out = {}
    for u, d in D.items():
        s = np.where(d > dg[:, None], "up", np.where(d < -dg[:, None], "down", "flat"))
        out[u] = np.char.add(np.char.add(s[:, 0], "_"), s[:, 1])
    return pd.DataFrame(out, index=genes)


def agree(L):
    return (L.nunique(axis=1) == 1).mean()


def decompose(L):
    a = L.values
    same = (L.nunique(axis=1) == 1).values
    ns = ~same
    t1 = np.vectorize(lambda s: s.split("_")[0])(a)
    t2 = np.vectorize(lambda s: s.split("_")[1])(a)
    s1 = (pd.DataFrame(t1).nunique(axis=1) == 1).values
    s2 = (pd.DataFrame(t2).nunique(axis=1) == 1).values
    opp = lambda t: (t == "up").any(1) & (t == "down").any(1)
    r = {"same in all 3 donors": same.mean(),
         "same in 2 of 3 donors": (L.nunique(axis=1) == 2).mean(),
         "all 3 donors differ": (L.nunique(axis=1) == 3).mean(),
         "of non-identical: one transition shared by all donors": (ns & (s1 | s2))[ns].mean(),
         "of non-identical: opposite directions in a transition": (opp(t1) | opp(t2))[ns].mean(),
         "upper-to-deep state same in all donors": s1.mean(),
         "deep-to-WM state same in all donors": s2.mean()}
    cols = list(L.columns)
    for i, j in itertools.combinations(range(3), 2):
        r[f"pairwise {cols[i]} vs {cols[j]}"] = (a[:, i] == a[:, j]).mean()
    odd = []
    for row in a[(L.nunique(axis=1) == 2).values]:
        for i in range(3):
            if row[i] != row[(i + 1) % 3] and row[i] != row[(i + 2) % 3]:
                odd.append(cols[i])
    for c in cols:
        r[f"of 2-of-3 genes: odd donor is {c}"] = odd.count(c) / max(1, len(odd))
    return pd.Series(r)


def main():
    D0 = deltas(M)
    L0 = labels(D0)
    ref = pd.read_csv(f"{B}/dlpfc_out/lot/ots_relative_hybrid.csv", index_col=0)
    assert (L0.values == ref.loc[L0.index].values).all(), "labels differ from the saved LongOmicsTraj labels"
    Lg = pd.read_csv(f"{B}/results/dlpfc/ots_relative_hybrid.csv", index_col=0)
    pd.DataFrame({"manual layers": decompose(L0), "consensus GASTON": decompose(Lg)}).round(4) \
        .to_csv(f"{OUT}/topology_decomposition.csv")
    obs = agree(L0)
    same0 = (L0.nunique(axis=1) == 1).values
    ns = ~same0
    r = {"agreement, manual layers (k=0.25)": obs}
    # threshold sensitivity
    for k in (0.2, 0.3):
        Lk = labels(D0, k)
        r[f"agreement, k={k}"] = agree(Lk)
    dg0 = thr(D0)
    near = np.zeros(len(genes), bool)
    for f in np.linspace(0.75, 1.25, 21):
        near |= (labels(D0, dg=dg0 * f).nunique(axis=1) == 1).values
    r["of non-identical: identical if the gene's threshold moved by up to 25%"] = near[ns].mean()
    dm = np.stack([D0[u] for u in G], 2)
    sgn = np.sign(dm)
    samesign = np.all(sgn == sgn[:, :, [0]], axis=(1, 2))
    r["of non-identical: same sign of both changes in all donors"] = samesign[ns].mean()
    for t, nm in enumerate(["upper-to-deep", "deep-to-WM"]):
        c = np.corrcoef(dm[:, t, :].T)[np.triu_indices(3, 1)]
        r[f"between-donor Pearson r of changes, {nm}, min"] = c.min()
        r[f"between-donor Pearson r of changes, {nm}, max"] = c.max()
    # section-level labels
    secs = sorted(M.sec.unique())
    sec_donor = M.drop_duplicates("sec").set_index("sec").group.to_dict()
    Ls = labels(deltas(M, unitcol="sec"))
    adj = {("151507", "151508"), ("151509", "151510"), ("151669", "151670"),
           ("151671", "151672"), ("151673", "151674"), ("151675", "151676")}
    pairs = {"adjacent sections": [], "same donor, ~300 um apart": [], "different donors": []}
    for a, b in itertools.combinations(secs, 2):
        v = (Ls[a] == Ls[b]).mean()
        key = "adjacent sections" if (a, b) in adj else \
            "same donor, ~300 um apart" if sec_donor[a] == sec_donor[b] else "different donors"
        pairs[key].append(v)
    for kk, v in pairs.items():
        r[f"section-pair label agreement, {kk}, median"] = np.median(v)
        r[f"section-pair label agreement, {kk}, min"] = min(v)
        r[f"section-pair label agreement, {kk}, max"] = max(v)
    # majority vote of section labels
    mv = {}
    for d in G:
        ss = [s for s in secs if sec_donor[s] == d]
        parts = []
        for t in (0, 1):
            st = np.array([[x.split("_")[t] for x in Ls[s]] for s in ss]).T
            m = []
            for row in st:
                c = pd.Series(row).value_counts()
                top = c[c == c.max()].index
                m.append(top[0] if len(top) == 1 else "flat")
            parts.append(np.array(m))
        mv[d] = np.char.add(np.char.add(parts[0], "_"), parts[1])
    Lmv = pd.DataFrame(mv, index=genes)
    r["agreement, majority vote of section labels"] = agree(Lmv)
    r["donor labels identical under averaging and majority vote"] = (Lmv.values == L0.values).mean()
    # bootstrap topology probabilities (sections resampled within donor)
    rng = np.random.default_rng(1)
    cidx = {c: i for i, c in enumerate(CATS)}
    col = {(s, v): np.where((M.sec == s) & (M.visit == v))[0][0] for s in secs for v in V}
    by = {d: [s for s in secs if sec_donor[s] == d] for d in G}
    P = {d: np.zeros((len(genes), 9)) for d in G}
    NB = 1000
    for _ in range(NB):
        D = {}
        for d in G:
            pick = rng.choice(by[d], 4, replace=True)
            mu = np.column_stack([X[:, [col[(s, v)] for s in pick]].mean(1) for v in V])
            D[d] = mu[:, 1:] - mu[:, :2]
        off = np.array([np.median(D[u], 0) for u in G])
        ref_ = np.median(off, 0)
        D = {u: D[u] - (off[i] - ref_) for i, u in enumerate(G)}
        Lb = labels(D)
        for d in G:
            P[d][np.arange(len(genes)), np.vectorize(cidx.get)(Lb[d].values)] += 1
    P = {d: P[d] / NB for d in G}
    pag = (P[G[0]] * P[G[1]] * P[G[2]]).sum(1)
    r["bootstrap: mean probability that all donors share a topology"] = pag.mean()
    r["bootstrap: same, genes identical in observed data"] = pag[same0].mean()
    r["bootstrap: same, non-identical genes"] = pag[ns].mean()
    r["bootstrap: donor labels whose most likely topology has P>=0.8"] = (np.stack([P[d].max(1) for d in G], 1) >= 0.8).mean()
    np.savez(f"{OUT}/boot_ots_probs.npz", genes=genes, categories=np.array(CATS), **{d: P[d] for d in G})
    # nulls
    orders = list(itertools.permutations(range(3)))
    vals, shared = [], []
    for combo in itertools.product(orders, repeat=3):
        Mb = M.copy()
        for d, o in zip(G, combo):
            i = np.where(Mb.group == d)[0]
            mp = dict(zip(V, [V[j] for j in o]))
            Mb.loc[Mb.index[i], "visit"] = Mb.visit.iloc[i].map(mp).values
        vals.append(agree(labels(deltas(Mb))))
        shared.append(combo[0] == combo[1] == combo[2])
    vals = np.array(vals)
    r["donor-blocked null: exact p over 216 orderings"] = (vals >= obs - 1e-12).mean()
    r["donor-blocked null: mean agreement"] = vals.mean()
    f = {d: L0[d].value_counts(normalize=True) for d in G}
    r["frequency-preserving null: expected agreement"] = sum(np.prod([f[d].get(c, 0) for d in G]) for c in CATS)
    nul = np.array([agree(pd.DataFrame({d: rng.permutation(L0[d].values) for d in G})) for _ in range(1000)])
    r["frequency-preserving null: max of 1,000 permutations"] = nul.max()
    r["frequency-preserving null: p"] = (np.sum(nul >= obs) + 1) / 1001
    # leave-one-donor-out centring
    Dr = deltas(M, center="none")
    offr = np.array([np.median(Dr[u], 0) for u in G])
    Dl = {u: Dr[u] - (offr[i] - offr[[j for j in range(3) if j != i]].mean(0)) for i, u in enumerate(G)}
    Ll = labels(Dl)
    r["agreement, leave-one-donor-out centring"] = agree(Ll)
    r["donor labels identical to relative centring"] = (Ll.values == L0.values).mean()
    pd.Series(r).round(4).to_csv(f"{OUT}/topology_diagnostics.csv", header=["value"])
    print(pd.Series(r).round(3).to_string())


if __name__ == "__main__":
    main()
