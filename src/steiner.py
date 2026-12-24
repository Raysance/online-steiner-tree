"""Readable, small-instance algorithms used in the lecture.

Vertices and edge IDs start at zero. An edge is an undirected (u, v, weight).
The C++ batch engine caches the same heap order on a fixed graph.
"""
import heapq
from math import inf
from itertools import combinations
from typing import NamedTuple


class Step(NamedTuple):
    site: int
    new_edges: tuple      # from the new site to the first old vertex
    vertices: frozenset
    edges: frozenset
    cost: int


def adjacency(n, edges):
    adj = [[] for _ in range(n)]
    for e, (a, b, w) in enumerate(edges):
        if w < 0 or not (0 <= a < n and 0 <= b < n):
            raise ValueError("expected nonnegative weights and valid endpoints")
        adj[a].append((b, w, e))
        adj[b].append((a, w, e))
    return adj


def attach(adj, site, vertices):
    """Dijkstra from site. Return at the FIRST settled old vertex, not the first seen."""
    if not vertices or site in vertices:
        return (), {site}, 0
    q, d, parent = [(0, site)], {site: 0}, {}
    while q:
        dist, u = heapq.heappop(q)
        if d[u] != dist:
            continue
        if u in vertices:
            path, touched = [], set()
            while u != site:
                u, e = parent[u]
                path.append(e)
                touched.add(u)
            return tuple(reversed(path)), touched, dist
        for v, w, e in adj[u]:
            if dist + w < d.get(v, inf):
                d[v] = dist + w
                parent[v] = (u, e)
                heapq.heappush(q, (d[v], v))
    raise ValueError("site cannot reach the current tree")


def greedy(n, edges, arrivals):
    """Yield an immutable snapshot after each arrival. Does not read ahead."""
    adj = adjacency(n, edges)
    vertices, bought, cost = set(), set(), 0
    for s in arrivals:
        if not 0 <= s < n:
            raise ValueError("site out of range")
        path, touched, change = attach(adj, s, vertices)
        vertices.update(touched)
        bought.update(path)
        cost += change
        yield Step(s, path, frozenset(vertices), frozenset(bought), cost)


def mst(edges, vertices, prefer=()):
    """Kruskal on G[vertices]. Only same-weight ties prefer old edges."""
    parent = {v: v for v in vertices}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    order = sorted((w, j not in prefer, j, a, b)
                   for j, (a, b, w) in enumerate(edges) if a in parent and b in parent)
    chosen, cost = [], 0
    for w, _, j, a, b in order:
        a, b = root(a), root(b)
        if a != b:
            parent[b] = a
            cost += w
            chosen.append(j)
    if len(chosen) < len(parent)-1:
        return inf, ()
    return cost, tuple(chosen)


def enumerate_opt(n, edges, sites):
    """Enumerate optional vertices, not edges. For small n-k only."""
    required = set(sites)
    other = sorted(set(range(n)) - required)
    return min(mst(edges, required.union(extra))
               for size in range(len(other)+1) for extra in combinations(other, size))


def subset_opt(n, edges, sites):
    """Dreyfus-Wagner recurrence with one multi-source Dijkstra per subset.

    Returns the optimum COST only. Exponential in k, for small examples only.
    """
    terminals = sorted(set(sites))
    if len(terminals) < 2:
        return 0
    adj = adjacency(n, edges)
    dp = {}
    for mask in range(1, 1 << len(terminals)):
        d = [inf]*n
        if mask & (mask-1) == 0:
            d[terminals[mask.bit_length()-1]] = 0
        else:
            part = (mask-1) & mask
            while part:
                other = mask ^ part
                if part < other:  # only one order of each bipartition
                    x, y = dp[part], dp[other]
                    for v in range(n):
                        d[v] = min(d[v], x[v]+y[v])
                part = (part-1) & mask
        q = [(x, u) for u, x in enumerate(d) if x < inf]
        heapq.heapify(q)
        while q:
            length, u = heapq.heappop(q)
            if length != d[u]:
                continue
            for v, w, _ in adj[u]:
                if length + w < d[v]:
                    d[v] = length+w
                    heapq.heappush(q, (d[v], v))
        dp[mask] = d
    return min(dp[(1 << len(terminals))-1])


NAMES = "ABCDXYP"
VILLAGE = [(NAMES.index(a), NAMES.index(b), w)
           for a, b, w in [('A', 'B', 4), ('A', 'D', 4), ('B', 'C', 5),
                           ('A', 'P', 3), ('P', 'D', 4), ('A', 'X', 2),
                           ('D', 'X', 1), ('X', 'Y', 1), ('B', 'Y', 2),
                           ('C', 'Y', 2)]]


def village():
    """Recreate the costs in the worked example."""
    for k, t in enumerate(greedy(7, VILLAGE, range(4)), 1):
        opt, _ = enumerate_opt(7, VILLAGE, range(k))
        middle, _ = mst(VILLAGE, t.vertices)
        path = ["".join(NAMES[v] for v in VILLAGE[e][:2]) for e in t.new_edges]
        yield (NAMES[t.site], " ".join(path) or "-", t.cost, middle, opt,
               middle - opt, t.cost - middle)


def random_order(graph, k, run):
    """Independent Python implementation of the archived 1-based shuffle index."""
    if not (1 <= run <= 5000 and k in (18, 36, 72, 144)):
        raise ValueError("invalid run index or k")
    n = graph['n']
    state = (98200000 if k == 36 else 58200000) + n*10000 + k*101 + graph['id']
    mask = (1 << 32)-1

    def draw(m):
        nonlocal state
        while True:
            state = (state + 0x6D2B79F5) & mask
            y = ((state ^ (state >> 15)) * (state | 1)) & mask
            y ^= (y + (y ^ (y >> 7)) * (y | 61)) & mask
            value = y ^ (y >> 14)
            if value < (1 << 32) - (1 << 32) % m:
                return value % m
    order = graph['sites'][:k]
    for _ in range(run):
        for j in range(k, 1, -1):
            a = draw(j)
            order[j-1], order[a] = order[a], order[j-1]
    return order



def exchange_witness(n, edges, steps):
    """Independent, readable cycle audit of one trajectory.

    Return (first bad prefix, largest final gain, (entering ID, leaving ID)).
    None in the first/last position means the tree is already an MST.
    """
    times = {}
    for i, snapshot in enumerate(steps, 1):
        for u in snapshot.vertices:
            times.setdefault(u, i)
    if not times:
        return None, 0, None
    adj = [[] for _ in range(n)]
    for j in snapshot.edges:
        u, v, _ = edges[j]
        adj[u].append((v, j))
        adj[v].append((u, j))

    def path_max(a, b):
        stack = [(a, -1, (-1, -1))]
        while stack:
            u, parent, best = stack.pop()
            if u == b:
                return best
            for v, j in adj[u]:
                if v != parent:
                    stack.append((v, u, max(best, (edges[j][2], j))))
        raise ValueError("the supplied edge set does not connect these endpoints")
    first, gain, swap = None, 0, None
    for j, (u, v, w) in enumerate(edges):
        if j in snapshot.edges or u not in times or v not in times:
            continue
        top, drop = path_max(u, v)
        if top <= w:
            continue
        when = max(times[u], times[v])
        first = when if first is None else min(first, when)
        if top-w > gain:
            gain = top-w
            swap = (j, drop)
    return first, gain, swap
