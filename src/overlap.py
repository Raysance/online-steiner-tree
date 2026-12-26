"""Compare Greedy and one fixed optimal tree on each graph and terminal set.

An edge's frequency suffices for its contribution to the mean intersection.
We never use an offline tree or its costs in the online decisions.
"""
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import zip_longest
from statistics import mean
from typing import NamedTuple

from .certificate import Model, require
from .report import K, export_csv, jsonlines
from .robust import CONFIGS


class Case(NamedTuple):
    graph: dict
    k: int
    runs: int
    total: int
    opt: int
    tree: list
    freq: list


def cases(folder, counts):
    """Join counts to the original certified witness, even on solver rebuilds."""
    graphs = {g["id"]: g for g in jsonlines(folder/"graphs.jsonl")}
    opt = {(t["id"], t["k"]): t for t in jsonlines(folder/"opt.jsonl")}
    with (folder/"runs.csv").open(encoding="ascii", newline="") as f:
        runs = {(int(a["id"]), int(a["k"])): a for a in csv.DictReader(f)}
    m = len(next(iter(graphs.values()))["edges"])
    with counts.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        require(next(rows, []) == ["id", "k", "runs", "sum_alg"] + [f"e{i}" for i in range(m)],
                "bad edge count header")
        for row in rows:
            i, k, r, total, *freq = map(int, row)
            saved = runs.pop((i, k), None)
            label = f"edge counts for graph {i}, k={k}"
            require(saved is not None, "duplicate or unknown " + label)
            g, ref = graphs[i], opt[i, k]
            require((r, total, ref["opt"]) == tuple(int(saved[x]) for x in
                    ("runs", "sum_alg", "opt")), "mismatched totals in " + label)
            require(len(freq) == m and all(0 <= x <= r for x in freq), "invalid " + label)
            require(sum(freq) == int(saved["sum_vertices"]) - r, "wrong tree sizes in " + label)
            require(sum(e[2]*x for e, x in zip(g["edges"], freq)) == total,
                    "weighted purchases disagree in " + label)
            yield Case(g, k, r, total, ref["opt"], ref["edges"], freq)
    require(not runs, "missing edge counts")


def strict_minima(graph):
    """Mark once if strictly cheapest at either endpoint. Ignore tied minima."""
    incident = [[] for _ in range(graph["n"])]
    for j, (u, v, w) in enumerate(graph["edges"]):
        incident[u].append((w, j))
        incident[v].append((w, j))
    marked = set()
    for edges in incident:
        edges.sort()
        if len(edges) == 1 or (len(edges) > 1 and edges[0][0] < edges[1][0]):
            marked.add(edges[0][1])
    return marked


def reweight(case, sign):
    """Minimize the original cost first, then minimize (+) or maximize (-) overlap."""
    require(sign in (-1, 1), "invalid overlap objective")
    base = (case.opt + 1)*case.runs + 1
    edges = [(u, v, w*(base + sign*f)) for (u, v, w), f in
             zip(case.graph["edges"], case.freq)]
    return {**case.graph, "edges": edges}


def solve_pair(case):
    from .solve import solve
    return [solve((reweight(case, sign), case.k)) for sign in (1, -1)]


def rebuild_bounds(batch, target, jobs):
    print(f"Solving {2*len(batch):,} secondary objectives for optimal trees ...", flush=True)
    with gzip.GzipFile(target, "wb", compresslevel=6, mtime=0) as out, ProcessPoolExecutor(jobs) as pool:
        for pair in pool.map(solve_pair, batch, chunksize=2):
            out.write((json.dumps(pair, separators=(",", ":")) + "\n").encode("ascii"))


def measure(case, marked, proofs=None):
    """Return order means on one graph. All *_pct costs use the original OPT."""
    graph, k, r, total, opt, tree, freq = case
    edges = graph["edges"]
    terminals = set(graph["sites"][:k])
    selected = set(tree)
    forced = {e for e in marked if edges[e][0] in terminals and edges[e][1] in terminals}

    def cost(ids):
        return sum(edges[e][2] for e in ids)

    def shared(ids):
        return sum(edges[e][2]*freq[e] for e in ids)

    require(forced <= selected and cost(tree) == opt, "invalid optimal witness or missing forced edge")
    denom, common = r*opt, shared(selected)
    require(0 <= common <= denom <= total, "inconsistent shared cost")
    both = k*(k-1)/(graph["n"]*(graph["n"]-1))
    row = dict(id=graph["id"], k=k, runs=r, shared_pct=100*common/denom,
               opt_only_pct=100*(denom-common)/denom, greedy_only_pct=100*(total-common)/denom,
               excess_pct=100*(total-denom)/denom,
               marked_opt_pct=100*cost(selected & marked)/opt,
               marked_shared_pct=100*shared(selected & marked)/denom,
               both_requested_pct=100*both, forced_opt_pct=100*cost(forced)/opt,
               forced_shared_pct=100*shared(forced)/denom,
               forced_edges=len(forced), forced_bought=sum(freq[e] for e in forced)/r,
               forced_cost=cost(forced), forced_bought_cost=shared(forced)/r,
               expected_forced_cost=both*cost(marked))
    if proofs is not None:
        require(len(proofs) == 2, "expected a pair of overlap certificates")
        for sign, cert, col in zip((1, -1), proofs, ("min_shared_pct", "max_shared_pct")):
            require((cert["id"], cert["k"]) == (graph["id"], k), "misplaced overlap certificate")
            Model(reweight(case, sign), k).verify(cert)
            ids = cert["edges"]
            require(cost(ids) == opt and forced <= set(ids), "extreme tree is not optimal")
            row[col] = 100*shared(ids)/denom
        require(row["min_shared_pct"] <= row["shared_pct"] <= row["max_shared_pct"],
                "fixed comparator outside overlap range")
    return row


def summarize(rows):
    """Average normalized budgets, then form ratios. Leave 0/0 undefined."""
    def pct(x, y):
        return 100*x/y if y else None

    require(len({(a["k"], a["runs"]) for a in rows}) == 1,
            "unequal groups in overlap summary")
    result = dict(k=rows[0]["k"], graphs=len(rows), runs=sum(a["runs"] for a in rows))
    result.update({key: mean(a[key] for a in rows)
                   for key in rows[0] if key not in ("id", "k", "runs")})
    s, u, v = (result[key] for key in ("shared_pct", "opt_only_pct", "greedy_only_pct"))
    require(abs(s+u-100) < 1e-10 and abs(v-u-result["excess_pct"]) < 1e-10,
            "inconsistent decomposition of relative cost")
    result["premium_pct"] = pct(v-u, u)
    w, c = result["marked_opt_pct"], result["marked_shared_pct"]
    result["marked_coverage_pct"] = pct(c, w)
    result["other_coverage_pct"] = pct(s-c, 100-w)
    result["forced_edge_hit_pct"] = pct(result["forced_bought"], result["forced_edges"])
    result["forced_cost_hit_pct"] = pct(result["forced_bought_cost"], result["forced_cost"])
    return result


def endpoints(details):
    """Count joint directions of change in per-graph means, without pairing orders."""
    first = {a["id"]: a for a in details if a["k"] == K[0]}
    last = {a["id"]: a for a in details if a["k"] == K[-1]}
    require(first.keys() == last.keys(), "unmatched graphs")
    ds = [last[i]["shared_pct"]-a["shared_pct"] for i, a in first.items()]
    dg = [last[i]["excess_pct"]-a["excess_pct"] for i, a in first.items()]
    return dict(k_from=K[0], k_to=K[-1], graphs=len(first),
                shared_change_pp=mean(ds), excess_change_pp=mean(dg),
                shared_up=sum(s > 0 for s in ds), excess_down=sum(g < 0 for g in dg),
                shared_up_excess_down=sum(s > 0 and g < 0 for s, g in zip(ds, dg)),
                shared_up_excess_up=sum(s > 0 and g > 0 for s, g in zip(ds, dg)))


def study(mode, data, out, tmp, jobs):
    """Verify counts, optimize or check both overlap bounds, export all summaries."""
    alternatives, paired = [], []
    batches = [("main", data, tmp)] + [
        (f"{n}-{m}", data/"robust"/f"{n}-{m}", tmp/"robust"/f"{n}-{m}") for n, m, _ in CONFIGS]
    for name, archive, local in batches:
        counts = archive/"edge_counts.csv"
        if mode != "check":
            require(counts.read_text(encoding="ascii") == (local/counts.name).read_text(encoding="ascii"),
                    "purchase frequencies differ for " + name)
            counts = local/counts.name
        batch = list(cases(archive, counts))
        marks = {a.graph["id"]: strict_minima(a.graph) for a in batch if a.k == K[0]}
        if name == "main":
            bounds = archive/"overlap_bounds.jsonl.gz"
            if mode == "rebuild":
                bounds = local/bounds.name
                rebuild_bounds(batch, bounds, jobs)
            print("Checking 4,000 overlap certificates and all edge counts ...", flush=True)
            details = []
            with gzip.open(bounds, "rt", encoding="ascii") as f:
                for case, line in zip_longest(batch, f):
                    require(case is not None and line is not None, "wrong number of overlap certificates")
                    details.append(measure(case, marks[case.graph["id"]], json.loads(line)))
        else:
            details = [measure(a, marks[a.graph["id"]]) for a in batch]
        summary = [summarize([a for a in details if a["k"] == k]) for k in K]
        paired.append(dict(batch=name, **endpoints(details)))
        if name == "main":
            export_csv(out/"overlap_by_graph.csv", details)
            export_csv(out/"overlap.csv", summary)
            print("  k     shared     OPT only    Greedy only    premium    excess")
            for row in summary:
                premium = row["premium_pct"]
                label = "n/a" if premium is None else f"{premium:.2f}%"
                print(f"{row['k']:3} {row['shared_pct']:9.2f}% {row['opt_only_pct']:10.2f}% "
                      f"{row['greedy_only_pct']:12.2f}% {label:>10} {row['excess_pct']:8.2f}%")
        else:
            g = batch[0].graph
            alternatives.extend(dict(n=g["n"], m=len(g["edges"]), **a) for a in summary)
    export_csv(out/"overlap_robustness.csv", alternatives)
    export_csv(out/"overlap_paired.csv", paired)
