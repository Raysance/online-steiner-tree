"""Diagnostic on prefixes of the same 144-request trajectories.
The prefix sets differ from those in the main experiment except at 144.
"""
import csv
from collections import Counter
from .report import K, NG, NR, export_csv
from .certificate import require


def read_prefixes(path, full):
    groups = {k: {} for k in K}
    with path.open(newline="", encoding="utf-8") as f:
        for raw in csv.DictReader(f):
            items = raw.pop("first_failure_histogram")
            r = {key:int(value) for key, value in raw.items()}
            i, k = r["id"], r["k"]
            msg = f"invalid matched record {i}, {k}"
            require(r["runs"] == NR and i in full[144] and i not in groups[k], msg)
            freq = Counter(dict(tuple(map(int,x.split(":"))) for x in items.split(";")))
            require(all(0 <= j <= k and f > 0 for j, f in freq.items()), msg)
            require(sum(freq.values()) == NR and freq[0]+r["positive"] == NR, msg)
            require(freq[1] == freq[2] == 0, msg)
            require(0 <= r["one_swap_suffices"] <= r["positive"], msg)
            require(r["sum_gaps"] == r["sum_alg"]-r["sum_mst"], msg)
            require(r["positive"] <= r["sum_best_swap"] <= r["sum_gaps"], msg)
            r["hist"] = freq
            groups[k][i] = r
    for k in K:
        require(len(groups[k]) == NG, "missing prefix row")
    for i, last in groups[144].items():
        old = full[144][i]
        for col in ("sum_alg", "sum_mst"):
            require(last[col] == old[col], f"endpoints differ {i}")
        require(last["positive"] == NR-old["alg_eq_mst"], "final MST count mismatch")
        for h, k in enumerate(K):
            r = groups[k][i]
            require(all(r["hist"][j] == last["hist"][j] for j in range(1,k+1)),
                    "inconsistent censoring of the first violation")
            if h:
                prev = groups[K[h-1]][i]
                for col in ("sum_gaps", "sum_best_swap", "positive"):
                    require(r[col] >= prev[col], "nonmonotone absolute loss or gain")
    return groups


def write_prefixes(path, full, out):
    groups = read_prefixes(path, full)
    rows, hist = [], Counter()
    for k in K:
        cols = Counter()
        for r in groups[k].values():
            cols.update({key:r[key] for key in ("runs","sum_gaps","sum_best_swap",
                                                 "positive","one_swap_suffices")})
            if k == 144:
                hist.update(r["hist"])
        n, g, b = cols["runs"], cols["sum_gaps"], cols["sum_best_swap"]
        p, s = cols["positive"], cols["one_swap_suffices"]
        rows.append(dict(k=k, runs=n, still_mst=n-p, positive=p, positive_pct=100*p/n,
                         sum_gap=g, sum_best_swap=b, mean_gap=g/n, mean_best_swap=b/n,
                         recovered_pct=100*b/g, one_swap_suffices=s,
                         sufficient_given_positive_pct=100*s/p))
    export_csv(out/"matched.csv", rows)
    curve = []
    cum = 0
    for j in range(1, 145):
        cum += hist[j]
        curve.append(dict(request=j, first_here=hist[j], cumulative=cum,
                          cumulative_pct=100*cum/n, no_violation_yet=n-cum))
    require(curve[-1]["no_violation_yet"] == hist[0], "survival mismatch")
    export_csv(out/"first_violation.csv", curve)
    median = next(x["request"] for x in curve if x["cumulative"]*2 >= n)
    print(f"Matched trajectories: {n:,}. Median first violation: request {median}.")
    return rows, curve
