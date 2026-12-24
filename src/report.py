"""Audit the stored records and regenerate every numerical table with the stdlib."""
import csv
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path
from statistics import mean, stdev
from .certificate import Model, require

K = (18, 36, 72, 144)
NG, NR = 500, 5000


def jsonlines(path):
    with Path(path).open(encoding="utf-8") as f:
        for line in f:
            yield json.loads(line)


def graphs_from(path, expected_n=176, expected_m=256, count=NG, offset=0):
    graphs = {}
    for g in jsonlines(path):
        n, edges = g["n"], g["edges"]
        require(g["id"] == offset+len(graphs)+1 and n == expected_n, "invalid ID or n")
        require(sorted(g["sites"]) == list(range(n)), "not a site permutation")
        require(len(edges) == len({(a, b) for a, b, _ in edges}) == expected_m, "wrong edges")
        adj = [[] for _ in range(n)]
        for a, b, w in edges:
            require(0 <= a < b < n and type(w) is int and 1 <= w <= 10, "bad edge")
            adj[a].append(b)
            adj[b].append(a)
        reached, q = {0}, [0]
        while q:
            for v in adj[q.pop()]:
                if v not in reached:
                    reached.add(v)
                    q.append(v)
        require(len(reached) == n, "disconnected graph")
        graphs[g["id"]] = g
    require(len(graphs) == count, "wrong number of graphs")
    return graphs


def optima(graphs, path):
    costs = {}
    for rec in jsonlines(path):
        i, k = rec["id"], rec["k"]
        require(i in graphs and k in K and (i, k) not in costs, "unexpected/duplicate key")
        costs[i, k] = Model(graphs[i], k).verify(rec)
    require(len(costs) == len(graphs)*len(K), "missing optimality certificates")
    return costs


def read_runs(path, costs, vertices=176, nr=NR):
    data = {k: {} for k in K}
    with Path(path).open(encoding="utf-8", newline="") as f:
        for raw in csv.DictReader(f):
            bins = [tuple(map(int, s.split(":"))) for s in raw.pop("cost_histogram").split(";")]
            r = {name: int(x) for name, x in raw.items()}
            g, k, o, n = r["id"], r["k"], r["opt"], r["runs"]
            msg = f"bad record for graph {g}, k={k}"
            require(costs[g, k] == o and g not in data[k] and n == nr, msg)
            hist = dict(bins)
            require(len(hist) == len(bins) and all(x >= o and f > 0 for x, f in bins), msg)
            require(sum(hist.values()) == n and sum(x*f for x, f in bins) == r["sum_alg"], msg)
            require(hist.get(o, 0) == r["alg_eq_opt"], msg)
            require(sum(f for x, f in bins if 10*x <= 11*o) == r["within_10"], msg)
            require(n*o <= r["sum_mst"] <= r["sum_alg"], msg)
            require(0 <= r["alg_eq_opt"] <= r["mst_eq_opt"] <= n, msg)
            require(r["alg_eq_opt"] <= r["alg_eq_mst"] <= n, msg)
            require(r["alg_eq_mst"]+r["mst_eq_opt"]-r["alg_eq_opt"] <= n, msg)
            require(r["sum_changes"] >= n-r["alg_eq_mst"], msg)
            require(k*n <= r["sum_vertices"] <= vertices*n, msg)
            require(0 <= r["sum_free"] < k*n and r["sum_surplus"] >= r["sum_changes"], msg)
            require(0 <= r["first_opt"] <= n and 0 <= r["first_mst_only"] <= n, msg)
            require(bool(r["first_opt"]) == bool(r["alg_eq_opt"]), msg)
            require(bool(r["first_mst_only"]) == (r["alg_eq_mst"] > r["alg_eq_opt"]), msg)
            if r["first_mst_only"]:
                require(r["cost_mst_only"] > o and r["cost_mst_only"] in hist, msg)
            r["hist"] = hist
            data[k][g] = r
    require(sum(len(rows) for rows in data.values()) == len(costs), "incomplete runs.csv")
    return data


def gaps(r):
    denom = r["runs"]*r["opt"]
    # Compute per graph before averaging. Never pool unequal denominators.
    return ((r["sum_alg"]-denom)/denom,
            (r["sum_mst"]-denom)/denom,
            (r["sum_alg"]-r["sum_mst"])/denom)


def summarize(k, rows):
    def total(col):
        return sum(r[col] for r in rows.values())
    n = total("runs")
    gap, vertex, edge = (mean(col) for col in zip(*(gaps(r) for r in rows.values())))
    distribution = Counter()
    for r in rows.values():
        for x, f in r["hist"].items():
            distribution[Fraction(x-r["opt"], r["opt"])] += f
    ordered = sorted(distribution.items())

    def percentile(p):
        count = 0
        for x, freq in ordered:
            count += freq
            if 100*count >= p*n:
                return float(x)*100
    sd = math.sqrt(math.fsum(freq*(float(x)-gap)**2 for x, freq in ordered)/n)
    opt = sum(r["opt"]*r["runs"] for r in rows.values())/n
    alg, mid = total("sum_alg")/n, total("sum_mst")/n
    require(abs(vertex+edge-gap) < 1e-12, "decomposition mismatch")
    return dict(k=k, graphs=len(rows), runs=n, mean_opt=opt, mean_alg=alg, mean_mst=mid,
                mean_abs_gap=alg-opt, mean_ratio=1+gap, mean_gap_pct=100*gap, sd_pp=100*sd,
                p10_pct=percentile(10), p50_pct=percentile(50), p90_pct=percentile(90),
                p99_pct=percentile(99), within_10=total("within_10"),
                within_10_pct=100*total("within_10")/n, exact=total("alg_eq_opt"),
                exact_pct=100*total("alg_eq_opt")/n, vertex_pp=100*vertex, edge_pp=100*edge,
                mean_abs_vertex=mid-opt, mean_abs_edge=alg-mid, alg_eq_mst=total("alg_eq_mst"),
                mst_eq_opt=total("mst_eq_opt"), mean_vertices=total("sum_vertices")/n,
                mean_surplus=total("sum_surplus")/n, mean_free=total("sum_free")/n,
                mean_changes=total("sum_changes")/n,
                saved_per_change=(total("sum_alg")-total("sum_mst"))/total("sum_changes"))


def paired(data):
    # Compare graph-level means. Each graph, not each permutation, is one block.
    pairs = list(zip(K, K[1:])) + [(K[0], K[-1])]
    for a, b in pairs:
        deltas = [[100*(u-v) for u, v in zip(gaps(data[b][i]), gaps(data[a][i]))]
                  for i in sorted(data[a])]
        for col, changes in zip(("total", "vertex", "edge"), zip(*deltas)):
            m = mean(changes)
            se = stdev(changes)/math.sqrt(len(changes))
            yield dict(k_from=a, k_to=b, metric=col, graphs=len(changes),
                       decrease=sum(x < 0 for x in changes), increase=sum(x > 0 for x in changes),
                       equal=sum(x == 0 for x in changes), mean_change_pp=m, se_pp=se,
                       lo95_pp=m-1.96*se, hi95_pp=m+1.96*se)


def export_csv(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: format(v, ".8f") if isinstance(v, float) else v
                             for k, v in r.items()})


def export(data, out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    stats = [summarize(k, data[k]) for k in K]
    export_csv(out/"summary.csv", stats)
    export_csv(out/"paired.csv", paired(data))
    by_graph = []
    for k in K:
        for g, r in sorted(data[k].items()):
            a, v, e = gaps(r)
            by_graph.append(dict(id=g, k=k, opt=r["opt"], mean_ratio=1+a,
                                 vertex_pp=100*v, edge_pp=100*e,
                                 within_10_pct=100*r["within_10"]/r["runs"],
                                 exact=r["alg_eq_opt"]))
    export_csv(out/"by_graph.csv", by_graph)
    examples = []
    for i, r in sorted(data[144].items()):
        if r["first_opt"]:
            examples.append(dict(id=i, k=144, run=r["first_opt"],
                                 alg=r["opt"], mst=r["opt"], opt=r["opt"]))
        if r["first_mst_only"]:
            examples.append(dict(id=i, k=144, run=r["first_mst_only"],
                                 alg=r["cost_mst_only"], mst=r["cost_mst_only"], opt=r["opt"]))
    require(len(examples) == stats[-1]["alg_eq_mst"], "example indices incomplete")
    export_csv(out/"examples.csv", examples)
    from .replicas import compare
    export_csv(out/"replicas.csv", compare())
    return stats


def print_table(stats):
    print("  k         runs  mean ALG/OPT   <=1.1 OPT   exact    vertex      edge")
    for r in stats:
        print(f"{r['k']:3}  {r['runs']:11,}      {r['mean_ratio']:.5f}"
              f"     {r['within_10_pct']:6.2f}% {r['exact']:7,}"
              f"   {r['vertex_pp']:6.3f}%   {r['edge_pp']:6.3f}%")
