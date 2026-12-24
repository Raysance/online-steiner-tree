"""An adaptive lower-bound demonstration on a *fixed* diamond graph.

The proof concerns every deterministic algorithm. This script chooses a
concrete lazy algorithm (Greedy) so each adversary decision can be inspected.
All primitive edge weights are scaled by 2**depth, so all checks are exact.
"""
from dataclasses import dataclass
from .steiner import adjacency, attach
from .certificate import require


@dataclass
class Segment:
    u: int
    v: int
    branches: tuple
    ids: frozenset


def build(depth):
    n, edges = 2, []

    def expand(u, v, d):
        nonlocal n
        if d == 0:
            edges.append((u, v, 1))
            return Segment(u, v, (), frozenset([len(edges)-1]))
        parts = []
        for _ in range(2):
            mid = n
            n += 1
            left, right = expand(u, mid, d-1), expand(mid, v, d-1)
            parts.append((mid, left, right))
        ids = frozenset().union(*(s.ids for _, a, b in parts for s in (a, b)))
        return Segment(u, v, tuple(parts), ids)

    top = expand(0, 1, depth)
    return n, edges, top


def play(depth=4):
    """Return per-level traces and an offline path for this request sequence."""
    if not 0 <= depth <= 8:
        raise ValueError("the visual demo supports depths 0 through 8")
    n, edges, top = build(depth)
    adj = adjacency(n, edges)
    requests, used, bought = [], set(), set()

    def buy(s):
        path, touched, step = attach(adj, s, used)
        require(set(path).isdisjoint(bought), "an old edge was bought twice")
        requests.append(s)
        used.update(touched)
        bought.update(path)
        return step

    buy(0)
    initial = buy(1)
    require(initial == 2**depth, "wrong endpoint distance")
    rows = [(0, 2, initial, initial, initial)]
    active = [top]
    choices = []
    for level in range(1, depth+1):
        new_segments, extra = [], 0
        for seg in active:
            # Consult only what was purchased before issuing this request.
            for mid, left, right in seg.branches:
                if left.ids.isdisjoint(bought) and right.ids.isdisjoint(bought):
                    require(mid not in used, "the selected branch was not empty")
                    step = buy(mid)
                    require(step == 2**(depth-level), "bad cost for reaching an endpoint")
                    choices.append((level, seg.u, seg.v, mid, step))
                    extra += step
                    new_segments.extend([left, right])
                    break
            else:
                raise ValueError("no empty branch found")
        active = new_segments
        require(extra*2 == initial, "the charge at this level is not 1/2")
        rows.append((level, len(requests), extra, len(bought), initial))
    # The last active segments are primitive edges on a single offline path.
    path = [0]
    for seg in active:
        require(seg.u == path[-1] and len(seg.ids) == 1, "broken witness path")
        path.append(seg.v)
    require(len(path) == initial+1 and path[-1] == 1 and set(path) == set(requests),
            "the offline route must cover the selected terminals")
    return rows, choices, path
