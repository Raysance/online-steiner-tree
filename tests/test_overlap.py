"""Small independent checks for the cost comparison in Experiment 2."""
import copy
import gzip
import itertools
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from src.certificate import Model
from src.overlap import Case, cases, measure, reweight, strict_minima, summarize
from src.steiner import VILLAGE, enumerate_opt, greedy

DATA = Path(__file__).resolve().parent.parent / "data"


def small_case(edges, n, sites, orders):
    graph = dict(id=1, n=n, sites=sites, edges=edges)
    opt, ids = enumerate_opt(n, edges, sites)
    trees = [list(greedy(n, edges, order))[-1] for order in orders]
    freq = [sum(e in t.edges for t in trees) for e in range(len(edges))]
    return Case(graph, len(sites), len(trees), sum(t.cost for t in trees), opt, list(ids), freq)


class Overlap(unittest.TestCase):
    def test_opening_map(self):
        a = small_case(VILLAGE, 7, list(range(4)), [range(4)])
        result = summarize([measure(a, strict_minima(a.graph))])
        self.assertEqual([result[col] for col in ("shared_pct", "opt_only_pct", "greedy_only_pct",
                                                  "premium_pct", "excess_pct")], [75, 25, 50, 100, 25])

    def test_normalize_before_pooling_and_allow_identical_trees(self):
        orders = [[0, 1, 2]]
        equal = small_case([(0, 1, 8), (1, 2, 11)], 3, [0, 1, 2], orders)
        other = small_case([(0, 1, 3), (0, 2, 2), (1, 2, 2)], 3, [0, 1, 2], orders)
        a, b = [measure(c, strict_minima(c.graph)) for c in (equal, other)]
        self.assertIsNone(summarize([a])["premium_pct"])
        self.assertIsNone(summarize([a])["other_coverage_pct"])
        pair = summarize([a, b])
        self.assertEqual((pair["excess_pct"], pair["premium_pct"]), (12.5, 50))
        self.assertAlmostEqual(pair["opt_only_pct"]*pair["premium_pct"]/100, pair["excess_pct"])

    def test_strict_minimum_at_one_end_can_be_missed(self):
        tied = dict(n=3, edges=[(0, 1, 1), (0, 2, 1), (1, 2, 1)])
        self.assertEqual(strict_minima(tied), set())
        a = small_case([(0, 1, 3), (0, 2, 4), (1, 2, 2)], 3, [0, 1, 2], [[0, 2, 1]])
        marked = strict_minima(a.graph)
        self.assertEqual(marked, {0, 2})
        self.assertIn(0, a.tree)
        self.assertEqual(a.freq[0], 0)
        self.assertEqual(measure(a, marked)["forced_bought"], 1)

    def test_both_ends_and_arrival_as_a_junction(self):
        # 1--2 is uniquely cheapest at both ends. They can enter on the same
        # shortest path, or one can join as a junction before being requested.
        edges = [(0, 1, 4), (1, 2, 1), (2, 3, 3), (0, 3, 9), (0, 2, 6), (1, 3, 5)]
        for order in itertools.permutations(range(4)):
            for step in greedy(4, edges, order):
                if {1, 2} <= step.vertices:
                    self.assertIn(1, step.edges)

    def test_frequency_objectives_against_every_feasible_tree(self):
        edges = [(0, 1, 2), (1, 2, 2), (0, 2, 3), (0, 3, 1), (1, 3, 1), (2, 3, 2)]
        a = small_case(edges, 4, [0, 1, 2], itertools.permutations(range(3)))
        model = Model(a.graph, a.k)
        plans = []
        for size in range(2, 4):
            for ids in itertools.combinations(range(len(edges)), size):
                try:
                    cost = model.tree_cost(ids)
                except ValueError:
                    continue
                common = sum(edges[j][2]*a.freq[j] for j in ids)
                plans.append((cost, common, ids))
        optimum = [v for w, v, _ in plans if w == a.opt]
        self.assertLess(min(optimum), max(optimum))
        for sign, target in ((1, min(optimum)), (-1, max(optimum))):
            changed = Model(reweight(a, sign), a.k)
            _, cost, shared = min((changed.tree_cost(ids), x, y) for x, y, ids in plans)
            self.assertEqual((cost, shared), (a.opt, target))

    def test_archive_and_tampering(self):
        first = next(cases(DATA, DATA/"edge_counts.csv"))
        with gzip.open(DATA/"overlap_bounds.jsonl.gz", "rt") as f:
            pair = json.loads(next(f))
        marked = strict_minima(first.graph)
        row = measure(first, marked, pair)
        self.assertLessEqual(row["min_shared_pct"], row["shared_pct"])
        self.assertLessEqual(row["shared_pct"], row["max_shared_pct"])
        bad = copy.deepcopy(pair)
        bad[0]["opt"] += 1
        with self.assertRaisesRegex(ValueError, "wrong cost"):
            measure(first, marked, bad)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"damaged.csv"
            with (DATA/"edge_counts.csv").open() as f:
                header, line = next(f), next(f).strip().split(",")
            line[4] = str(first.runs+1)
            path.write_text(header + ",".join(line))
            with self.assertRaisesRegex(ValueError, "invalid edge counts"):
                next(cases(DATA, path))


if __name__ == "__main__":
    unittest.main()
