"""
Error rates of the network tests in the simulation of simulation/sim_networks.py (Supplementary Table S7).
Input: results/simulation/sim_networks.csv (100 replicates per setting).
Complete null (delta = 0): fraction of replicates in which the whole-network test rejected (p < 0.05) and in
which the donor-level edge test or the pooled-cell test called any edge (BH 5%), with Wilson 95% CIs.
Partial alternatives (delta > 0): mean false-discovery proportion across replicates (empirical FDR) and
mean recall, with normal 95% CIs (lower bound truncated at 0), for the edge test and the pooled-cell test.
Output: results/benchmark/network_error_rates.csv
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.join(HERE, "..", "results", "simulation", "sim_networks.csv")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "results", "benchmark", "network_error_rates.csv")


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def mean_ci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    m = x.mean()
    se = x.std(ddof=1) / np.sqrt(len(x))
    return m, max(m - 1.96 * se, 0), m + 1.96 * se


def main():
    S = pd.read_csv(IN)
    rows = []
    for (tau, nH, nD, nc, de), d in S.groupby(["tau", "nH", "nD", "ncell", "delta"]):
        r = dict(tau=tau, design=f"{nH}v{nD}", cells=nc, delta=de, reps=len(d))
        k = int((d.pA < 0.05).sum())
        lo, hi = wilson(k, len(d))
        r.update(net_rej=k / len(d), net_lo=lo, net_hi=hi)
        if de == 0:
            for col, name in (("edge_any", "edge_any"), ("pooled_any", "pooled_any")):
                k = int(d[col].sum())
                lo, hi = wilson(k, len(d))
                r.update({name: k / len(d), f"{name}_lo": lo, f"{name}_hi": hi})
        else:
            for col, name in (("edge_fdp", "edge_fdr"), ("edge_recall", "edge_recall"), ("pooled_fdp", "pooled_fdr")):
                m, lo, hi = mean_ci(d[col])
                r.update({name: m, f"{name}_lo": lo, f"{name}_hi": hi})
        rows.append(r)
    pd.DataFrame(rows).round(3).to_csv(OUT, index=False)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
