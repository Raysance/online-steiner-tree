"""A deterministic online rule for breaking equal-cost shortest-path ties."""
import csv
import heapq
import math
from statistics import mean, stdev
from .certificate import require
from .report import K, NR, NG, export_csv
from .steiner import adjacency


def dijkstra(adj, s):
    dist = [math.inf]*len(adj)
    pred = [None]*len(adj)
    dist[s] = 0
    q = [(0, s)]
    while q:
        d, u = heapq.heappop(q)
        if d != dist[u]:
            continue
        for v, w, i in adj[u]:
            if d+w < dist[v]:
                pred[v] = (u, i)
                dist[v] = d+w
                heapq.heappush(q, (d+w, v))
    return dist, pred


def coverage_greedy(n, edges, arrivals, cap=32):
    """Yield (cumulative cost, all vertices, all paid edge IDs, candidate count).

    Requires strictly positive weights, as in the experiment. A cap of one
    reproduces Dijkstra's original tie order. Inputs are consumed online.
    The recursive enumeration is intended for small examples and tests.
    """
    if any(w <= 0 for _, _, w in edges) or cap < 1:
        raise ValueError("positive weights and a positive path cap required")
    adj = adjacency(n, edges)
    table = [dijkstra(adj, s) for s in range(n)]
    used, paid, cost, to_tree = set(), set(), 0, None
    for s in arrivals:
        candidates = 0
        if not used:
            used.add(s)
            to_tree = table[s][0][:]
        elif s not in used:
            d, pred = table[s]
            charge = to_tree[s]
            require(math.isfinite(charge), "unreachable request")

            def enumerate_paths(u):
                if u == s:
                    yield (s,), ()
                    return
                options = [pred[u]]+[(v,i) for v,w,i in adj[u]
                                     if d[v]+w == d[u] and (v,i) != pred[u]]
                for v, j in options:
                    for pts, es in enumerate_paths(v):
                        yield pts+(u,), es+(j,)

            best = math.inf
            for target in sorted(x for x in used if d[x] == charge):
                for nodes, path in enumerate_paths(target):
                    candidates += 1
                    updated = to_tree[:]
                    for v in nodes[:-1]:
                        updated = list(map(min,updated,table[v][0]))
                    score = sum(updated)
                    if score < best:
                        best = score
                        chosen_nodes, chosen_path, new_dist = nodes, path, updated
                    if candidates >= cap:
                        break
                if candidates >= cap:
                    break
            used.update(chosen_nodes)
            paid.update(chosen_path)
            cost += charge
            to_tree = new_dist
        yield cost, frozenset(used), frozenset(paid), candidates


def summarize(path, archive, out=None, nr=NR, ng=NG):
    groups = {k:{} for k in K}
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            r = {key:int(val) for key, val in row.items()}
            i,k = r['id'],r['k']
            msg = f"invalid tie comparison {i}, {k}"
            base = archive[k][i]
            require(i not in groups[k] and r['runs']==nr and r['opt']==base['opt'], msg)
            require(base['sum_alg']==r['sum_base'] and base['within_10']==r['base_within'], msg)
            require(r['sum_alt'] >= nr*r['opt'] and 0 <= r['alt_within'] <= nr, msg)
            require(0 <= r['wins']+r['losses'] <= nr, msg)
            require(r['wins']+r['losses'] <= r['changed_steps'] <= r['tied_steps'], msg)
            require(0 <= r['truncated_steps'] <= r['tied_steps'] <= nr*(k-1), msg)
            groups[k][i]=r
    output = []
    for k in K:
        xs = list(groups[k].values())
        require(len(xs)==ng, "missing tie comparisons")
        def total(c):
            return sum(r[c] for r in xs)
        def ratios(c):
            return [r[c]/(nr*r['opt']) for r in xs]
        n = total('runs')
        a,b = ratios('sum_base'), ratios('sum_alt')
        changes = [100*(x-y) for x,y in zip(a,b)]
        delta = mean(changes)
        margin = 1.96*stdev(changes)/math.sqrt(ng)
        record = dict(k=k, graphs=ng, runs=n, mean_base=mean(a), mean_alt=mean(b),
                      saving_pp=delta, lower95_pp=delta-margin, upper95_pp=delta+margin,
                      excess_removed_pct=delta/(mean(a)-1), graphs_better=sum(x>0 for x in changes),
                      wins=total('wins'), losses=total('losses'),
                      draws=n-total('wins')-total('losses'), tied_steps=total('tied_steps'),
                      changed_steps=total('changed_steps'), truncated_steps=total('truncated_steps'),
                      within_base_pct=100*total('base_within')/n,
                      within_alt_pct=100*total('alt_within')/n)
        output.append(record)
    if out is None:
        return output
    export_csv(out/'ties.csv',output)
    print("Coverage tie rule: mean saving in percentage points",
          " ".join(f"k={r['k']}: {r['saving_pp']:.3f}" for r in output))
    return output
