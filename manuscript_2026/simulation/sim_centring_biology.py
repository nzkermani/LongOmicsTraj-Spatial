"""
Does relative centring remove donor-specific biology along with technical offsets?
Extends sim_centring.py. Truth: G genes, 3 windows, 3 donors x 4 sections, shared topologies for a
fraction PI of genes (symmetric up/down). Donor 2 can carry:
  technical  - a global offset OFF added to every gene in the deep and WM windows (artefact);
  bio_genes  - a donor-specific topology for a fraction Q of genes (true biology, gene-specific);
  bio_global - a true global shift: every gene in donor 2 rises by OFF from upper to deep (biology
               indistinguishable from the technical offset in this design);
  mixture    - technical offset plus gene-specific biology.
Pipeline as in sim_centring.py (group means, consecutive deltas, centring, hybrid threshold k=0.25).
Metrics: accuracy of donor-2 labels against donor 2's own truth; recall of the donor-specific genes
(donor-2 label equal to its own altered truth); false 'donor-specific' calls (donor-2 label differs
from the shared truth at genes with no donor-specific change); cross-donor agreement.
"""
import itertools
import sys

import numpy as np
import pandas as pd

G, B, NOISE, PI = 2000, 0.5, 0.15, 0.4
TOPS = [t for t in itertools.product([1, 0, -1], repeat=2) if t != (0, 0)]


def random_top(rng):
    while True:
        t = np.array([rng.choice([1, -1]) if rng.random() < 0.7 else 0 for _ in range(2)])
        if t.any():
            return t


def run(scenario, off, q, centre, rng):
    truth = np.zeros((G, 2), int)
    for g in np.where(rng.random(G) < PI)[0]:
        truth[g] = random_top(rng)
    truth2 = truth.copy()
    bio = np.zeros(G, bool)
    if scenario in ("bio_genes", "mixture"):
        bio = rng.random(G) < q
        for g in np.where(bio)[0]:
            while True:
                t = np.array(TOPS[rng.integers(len(TOPS))]) if rng.random() < 0.8 else np.zeros(2, int)
                if not np.array_equal(t, truth[g]):
                    truth2[g] = t
                    break
    base = rng.normal(2, 1, G)
    prof = lambda tr: np.c_[base, base + B * tr[:, 0], base + B * tr[:, 0] + B * tr[:, 1]]
    D = []
    for d in range(3):
        secs = prof(truth2 if d == 1 else truth)[None] + rng.normal(0, NOISE, (4, G, 3)) \
            + rng.normal(0, NOISE / 2, (4, 1, 3))
        if d == 1 and scenario in ("technical", "mixture", "bio_global"):
            secs[:, :, 1:] += off
        mu = secs.mean(0)
        if centre == "median":
            mu = mu - np.median(mu, 0)
        D.append(mu[:, 1:] - mu[:, :2])
    if centre == "relative":
        off_d = np.array([np.median(Dd, 0) for Dd in D])
        D = [Dd - (off_d[i] - np.median(off_d, 0)) for i, Dd in enumerate(D)]
    diff = np.hstack(D); a = np.abs(diff)
    tau = 1.4826 * np.median(np.abs(diff - np.median(diff, 1, keepdims=True)), 1)
    tb = np.median(tau[tau > 0]); dg = np.maximum(np.median(a), 0.25 * np.maximum(tau, tb))
    est = [np.where(Dd > dg[:, None], 1, np.where(Dd < -dg[:, None], -1, 0)) for Dd in D]
    # in bio_global the shift is real biology: donor 2's true change is B * truth + off in the first
    # transition, labelled up or down when it exceeds half a step
    if scenario == "bio_global":
        sh = B * truth + np.array([off, 0.0])
        true2 = np.where(np.abs(sh) > B / 2, np.sign(sh), 0).astype(int)
    else:
        true2 = truth2
    e2 = est[1]
    acc2 = np.all(e2 == true2, 1).mean()
    rec_bio = np.all(e2[bio] == truth2[bio], 1).mean() if bio.any() else np.nan
    false_bio = (~np.all(e2[~bio] == truth[~bio], 1)).mean()
    lab = [e[:, 0] * 3 + e[:, 1] for e in est]
    agree = np.mean((lab[0] == lab[1]) & (lab[1] == lab[2]))
    return acc2, rec_bio, false_bio, agree


rows = []
rng = np.random.default_rng(11)
grid = [("technical", 0.25, 0.0), ("technical", 0.5, 0.0),
        ("bio_genes", 0.0, 0.05), ("bio_genes", 0.0, 0.15),
        ("mixture", 0.25, 0.05), ("mixture", 0.5, 0.15),
        ("bio_global", 0.25, 0.0), ("bio_global", 0.5, 0.0)]
for scenario, off, q in grid:
    for centre in ("none", "median", "relative"):
        r = np.array([run(scenario, off, q, centre, rng) for _ in range(20)])
        rows.append(dict(scenario=scenario, donor2_offset=off, frac_donor_specific=q, centring=centre,
                         donor2_accuracy=r[:, 0].mean().round(3),
                         donor_specific_recall=np.round(np.nanmean(r[:, 1]), 3) if q > 0 else np.nan,
                         donor2_false_specific=r[:, 2].mean().round(3),
                         cross_donor_agreement=r[:, 3].mean().round(3)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1] if len(sys.argv) > 1 else "sim_centring_biology.csv", index=False)
