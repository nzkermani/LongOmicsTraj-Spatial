"""
Donor-level permutation tests for the cross-sample calibration.

The section-pair points in the calibration plot are not independent (each
section enters many pairs), so pair-level Mann-Whitney p-values are
optimistic. Here the unit of permutation is the section:

Test 1 (within- vs between-donor). Statistic T = mean disattenuated
similarity of within-donor pairs minus between-donor pairs. Null: every way
of splitting the 12 sections into three groups of four (5,775 partitions),
re-labelling each pair as within/between under that split. Exact p =
fraction of partitions with T >= observed.

Test 2 (adjacent vs ~300 um, within donors). Statistic = mean similarity of
adjacent pairs minus ~300 um pairs. Null: within each donor the four
sections can be paired in 3 ways; all 3^3 = 27 pairings are enumerated
(minimum attainable p = 1/27).

Both tests are also run per depth window where enough pairs exist.
Usage: python step5_permutation.py RESULTS_DIR
"""
import sys, json, itertools
import numpy as np

RES = sys.argv[1]
TAG = sys.argv[2] if len(sys.argv) > 2 else ""
rows = json.load(open(f"{RES}/{TAG}step34_pairs.json"))["rows"]
DONORS = [["151507", "151508", "151509", "151510"],
          ["151669", "151670", "151671", "151672"],
          ["151673", "151674", "151675", "151676"]]
TRUE_PAIRS = [[("151507", "151508"), ("151509", "151510")],
              [("151669", "151670"), ("151671", "151672")],
              [("151673", "151674"), ("151675", "151676")]]
SECTIONS = [s for d in DONORS for s in d]
KEY = "similarity_disattenuated"


def partitions(items):
    """All splits of 12 items into 3 unordered groups of 4."""
    first = items[0]
    rest = items[1:]
    for g1 in itertools.combinations(rest, 3):
        g1 = (first,) + g1
        rem = [x for x in rest if x not in g1]
        f2 = rem[0]
        for g2 in itertools.combinations(rem[1:], 3):
            g2 = (f2,) + g2
            g3 = tuple(x for x in rem if x not in g2)
            yield g1, g2, g3


def within_between(sub, donor_of):
    w = [r[KEY] for r in sub if donor_of[r["a"]] == donor_of[r["b"]]]
    b = [r[KEY] for r in sub if donor_of[r["a"]] != donor_of[r["b"]]]
    return (np.mean(w) - np.mean(b)) if w and b else np.nan


def test1(sub):
    true = {s: i for i, d in enumerate(DONORS) for s in d}
    obs = within_between(sub, true)
    null = []
    for parts in partitions(SECTIONS):
        don = {s: i for i, g in enumerate(parts) for s in g}
        null.append(within_between(sub, don))
    null = np.array(null); null = null[~np.isnan(null)]
    return obs, float((null >= obs - 1e-12).mean()), len(null)


def pairings(d):
    a, b, c, e = d
    return [[(a, b), (c, e)], [(a, c), (b, e)], [(a, e), (b, c)]]


def adj_vs_300(sub, adj_set):
    within = [r for r in sub if any(r["a"] in d and r["b"] in d for d in DONORS)]
    adj = [r[KEY] for r in within if frozenset((r["a"], r["b"])) in adj_set]
    far = [r[KEY] for r in within if frozenset((r["a"], r["b"])) not in adj_set]
    return (np.mean(adj) - np.mean(far)) if adj and far else np.nan


def test2(sub):
    true_set = {frozenset(p) for d in TRUE_PAIRS for p in d}
    obs = adj_vs_300(sub, true_set)
    null = []
    for combo in itertools.product(*[pairings(d) for d in DONORS]):
        s = {frozenset(p) for d in combo for p in d}
        null.append(adj_vs_300(sub, s))
    null = np.array(null); null = null[~np.isnan(null)]
    return obs, float((null >= obs - 1e-12).mean()), len(null)


out = {}
for label, sub in [("all windows", rows)] + [
        (w, [r for r in rows if r["window"] == w]) for w in ("L3", "L5", "L6", "WM")]:
    if len(sub) < 6:
        continue
    o1, p1, n1 = test1(sub)
    o2, p2, n2 = test2(sub)
    out[label] = dict(n_pairs=len(sub), within_minus_between=round(o1, 4), p_donor=p1,
                      n_partitions=n1, adjacent_minus_300um=round(o2, 4), p_adjacent=p2,
                      n_pairings=n2)
    print(f"{label:12s} pairs={len(sub):3d}  within-between={o1:+.3f} p={p1:.4f} ({n1} partitions)"
          f"  |  adjacent-300um={o2:+.3f} p={p2:.3f} ({n2} pairings)")
json.dump(out, open(f"{RES}/{TAG}step5_permutation.json", "w"), indent=1)
