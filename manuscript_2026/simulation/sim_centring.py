"""
Does between-window median centring recover true depth topologies, and when does it fail?
Truth: G genes, 3 windows, 3 donors x 4 sections. A fraction PI of genes change; each changing gene
gets a random non-flat topology (two transitions in {up, flat, down}, not both flat), step size B.
DIRECTIONAL: fraction of changing transitions that are 'up' (0.5 = symmetric; 0.9 = almost all up,
which violates the 'most genes do not shift' assumption behind median centring).
Artefact: donor 2 has a global offset OFF added to every gene in the deep and WM windows.
Pipeline = LongOmicsTraj path (group means, consecutive deltas, optional median centring per
group x window, hybrid threshold k = 0.25 with delta_min = median |delta|, up/down/flat).
Metric: fraction of donor x gene topologies equal to truth; cross-donor agreement.
"""
import numpy as np, pandas as pd, itertools, sys

G, B, NOISE = 2000, 0.5, 0.15
TOPS = [t for t in itertools.product([1, 0, -1], repeat=2) if t != (0, 0)]


def run(pi, directional, off, centre, rng):
    truth = np.zeros((G, 2), int)
    ch = rng.random(G) < pi
    for g in np.where(ch)[0]:
        while True:
            t = np.array([rng.choice([1, -1], p=[directional, 1 - directional]) if rng.random() < 0.7 else 0
                          for _ in range(2)])
            if t.any():
                break
        truth[g] = t
    base = rng.normal(2, 1, G)
    prof = np.c_[base, base + B * truth[:, 0], base + B * truth[:, 0] + B * truth[:, 1]]
    D = []
    for d in range(3):
        secs = prof[None] + rng.normal(0, NOISE, (4, G, 3)) + rng.normal(0, NOISE / 2, (4, 1, 3))
        if d == 1:
            secs[:, :, 1:] += off
        mu = secs.mean(0)
        if centre == "median":
            mu = mu - np.median(mu, 0)
        D.append(mu[:, 1:] - mu[:, :2])
    if centre == "relative":       # remove each donor's offset relative to the across-donor median offset
        off_d = np.array([np.median(Dd, 0) for Dd in D])          # donors x transitions
        D = [Dd - (off_d[i] - np.median(off_d, 0)) for i, Dd in enumerate(D)]
    diff = np.hstack(D); a = np.abs(diff)
    tau = 1.4826 * np.median(np.abs(diff - np.median(diff, 1, keepdims=True)), 1)
    tb = np.median(tau[tau > 0]); dg = np.maximum(np.median(a), 0.25 * np.maximum(tau, tb))
    est = [np.where(Dd > dg[:, None], 1, np.where(Dd < -dg[:, None], -1, 0)) for Dd in D]
    acc = np.mean([np.all(e == truth, 1).mean() for e in est])
    acc_d2 = np.all(est[1] == truth, 1).mean()
    lab = [e[:, 0] * 3 + e[:, 1] for e in est]
    agree = np.mean((lab[0] == lab[1]) & (lab[1] == lab[2]))
    return acc, acc_d2, agree


rows = []
rng = np.random.default_rng(7)
for pi in (0.2, 0.4, 0.6, 0.8):
    for directional in (0.5, 0.75, 0.9):
        for off in (0.0, 0.25, 0.5):
            for centre in ("none", "median", "relative"):
                r = np.array([run(pi, directional, off, centre, rng) for _ in range(20)])
                rows.append(dict(pi_changing=pi, frac_up=directional, donor2_offset=off, centred=centre,
                                 accuracy=r[:, 0].mean().round(3), accuracy_donor2=r[:, 1].mean().round(3),
                                 cross_donor_agreement=r[:, 2].mean().round(3)))
                print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1] if len(sys.argv) > 1 else "sim_centring.csv", index=False)
