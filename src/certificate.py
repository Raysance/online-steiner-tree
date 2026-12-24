"""Exact, integer-only checks for the stored offline Steiner optima.

A feasible undirected tree gives the upper bound. For the lower bound we
orient any pruned optimum away from a terminal, then combine valid rows
using signed integer multipliers. See README and the lecture notes.
"""
from typing import NamedTuple

Q = 1_000_000  # common denominator for all multipliers


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


class Row(NamedTuple):
    plus: list
    minus: list
    lower: int
    upper: object  # None means no upper bound


class Model:
    def __init__(self, graph, k):
        self.n = graph["n"]
        self.edges = graph["edges"]
        self.sites = graph["sites"][:k]
        require(2 <= k <= self.n and len(set(self.sites)) == k, "bad terminal set")
        self.terminals = set(self.sites)
        self.arcs = []
        self.inc = [[] for _ in range(self.n)]
        self.out = [[] for _ in range(self.n)]
        for a, b, w in self.edges:
            for u, v in ((a, b), (b, a)):
                i = len(self.arcs)
                self.inc[v].append(i)
                self.out[u].append(i)
                self.arcs.append((u, v, w))
        self.root = max(self.sites, key=lambda v: len(self.inc[v]))
        self.rows = []
        for v in range(self.n):
            if v == self.root:
                self.rows.append(Row(self.inc[v], [], 0, 0))
                self.rows.append(Row(self.out[v], [], 1, None))
                continue
            # One parent per used non-root vertex; terminals must be used.
            self.rows.append(Row(self.inc[v], [], int(v in self.terminals), 1))
            # In a pruned optimum no nonterminal is a leaf.
            if v not in self.terminals:
                self.rows.append(Row(self.out[v], self.inc[v], 0, None))
            # A child arc needs a parent arc other than its own reverse.
            for a in self.out[v]:
                arrivals = [b for b in self.inc[v] if b != (a ^ 1)]
                self.rows.append(Row(arrivals, [a], 0, None))

    def cut(self, mask):
        """Arcs entering a set without the root and containing a terminal."""
        require(0 < mask < (1 << self.n), "bad cut")
        require(not (mask >> self.root) & 1, "the root is inside the cut")
        require(any((mask >> v) & 1 for v in self.sites), "cut without terminal")
        arcs = []
        x = mask
        while x:
            bit = x & -x
            v = bit.bit_length() - 1
            x -= bit
            arcs.extend(a for a in self.inc[v] if not (mask >> self.arcs[a][0]) & 1)
        return Row(arcs, [], 1, None)

    def tree_cost(self, indices):
        """Verify edge IDs, acyclicity, cost, and connectivity of the witness."""
        parent = list(range(self.n))
        nodes = set(self.sites)

        def find(v):
            while v != parent[v]:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v

        total = 0
        for i in indices:
            require(type(i) is int and 0 <= i < len(self.edges), "invalid tree edge ID")
            a, b, w = self.edges[i]
            u, v = find(a), find(b)
            require(u != v, "cycle or repeated edge")
            parent[u] = v
            nodes.update((a, b))
            total += w
        require(len({find(v) for v in nodes}) == 1, "tree does not connect all sites")
        return total

    def bound(self, proof, fixed):
        # y > 0 selects the lower bound, y < 0 selects the upper bound.
        # Keep all reduced costs. A negative reduced cost is charged in full.
        residual = [Q * w for _, _, w in self.arcs]
        rhs = 0
        for tag, y in proof:
            require(type(y) is int, "multiplier not integral")
            if type(tag) is int:
                require(0 <= tag < len(self.rows), "unknown local inequality")
                row = self.rows[tag]
            else:
                require(isinstance(tag, str), "invalid mask")
                row = self.cut(int(tag, 16))
            b = row.lower if y >= 0 else row.upper
            require(b is not None, "multiplier uses a missing bound")
            rhs += y * b
            for e in row.plus:
                residual[e] -= y
            for e in row.minus:
                residual[e] += y
        return rhs + sum(fixed[i]*r if i in fixed else min(0, r)
                         for i, r in enumerate(residual))

    def verify(self, result):
        cost = self.tree_cost(result["edges"])
        require(type(result["opt"]) is int and cost == result["opt"], "wrong cost")

        def visit(node, fixed):
            if "split" in node:
                a = node["split"]
                require(type(a) is int and 0 <= a < len(self.arcs) and a not in fixed,
                        "invalid branch")
                return min(visit(node[str(v)], {**fixed, a: v}) for v in (0, 1))
            return self.bound(node["rows"], fixed)

        lower = visit(result["proof"], {})
        # All original costs are integral, so this strict test suffices.
        require((cost-1)*Q < lower <= cost*Q, "lower bound does not certify the optimum")
        return cost
