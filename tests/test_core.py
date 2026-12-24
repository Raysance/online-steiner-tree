"""Run at the top of the extracted package: python3 -m unittest discover -s tests -v"""
import copy
import random
import unittest
from itertools import permutations, combinations
from pathlib import Path
from src.certificate import Model
from src.steiner import (VILLAGE, greedy, enumerate_opt, mst, random_order, subset_opt, village)
from src.diamond import build, play
from src.report import jsonlines

DATA = Path(__file__).resolve().parent.parent / 'data'


class Theory(unittest.TestCase):
    def test_village(self):
        self.assertEqual([r[2:] for r in village()],
                         [(0, 0, 0, 0, 0), (4, 4, 4, 0, 0),
                          (8, 8, 7, 1, 0), (10, 8, 8, 0, 2)])
        self.assertEqual(mst(VILLAGE, range(7))[0], 11)
        self.assertEqual(enumerate_opt(7, VILLAGE, range(4))[0], 8)
        self.assertEqual(subset_opt(7, VILLAGE, range(4)), 8)
        self.assertEqual(sum(list(greedy(7, VILLAGE, p))[-1].cost < 8
                             for p in permutations(range(4))), 0)

    def test_one_at_a_time_and_free_arrival(self):
        # 0--1--2 is cheaper than 0--2. Site 1 is already in the tree.
        events = []
        def stream():
            for s in (0, 2, 1, 0):
                events.append(s)
                yield s
        gen = greedy(3, [(0, 2, 10), (0, 1, 1), (1, 2, 1)], stream())
        self.assertEqual(next(gen).cost, 0)
        self.assertEqual(events, [0])
        self.assertEqual(next(gen).new_edges, (2, 1))
        self.assertEqual(events, [0, 2])
        self.assertEqual([r.cost for r in gen], [2, 2])

    def test_no_monotone_ratio(self):
        e = [(0, 1, 3), (0, 2, 2), (1, 2, 2)]
        alg = list(greedy(3, e, range(3)))
        self.assertEqual([r.cost for r in alg], [0, 3, 5])
        self.assertEqual([subset_opt(3, e, range(k)) for k in (2, 3)], [3, 4])

    def test_diamonds(self):
        for d in range(7):
            n, edges, _ = build(d)
            rows, choices, path = play(d)
            self.assertEqual(len(edges), 4**d)
            self.assertEqual(n, 2+2*(4**d-1)//3)
            self.assertEqual(len(choices), 2**d-1)
            self.assertEqual(rows[-1][1], 2**d+1)
            self.assertEqual(rows[-1][3]/rows[-1][4], 1+d/2)
            self.assertEqual(len(path), 2**d+1)
            if d <= 3:
                self.assertEqual(subset_opt(n, edges, path), 2**d)

    def test_small_graphs(self):
        # Exhaustive choice of optional vertices vs an independent subset DP.
        # Check that the absolute rewiring gap never decreases, including zero edges.
        rng = random.Random(2223)
        for _ in range(45):
            n = rng.randint(3, 8)
            pairs = {(rng.randrange(v), v) for v in range(1, n)}
            pairs.update(p for p in combinations(range(n), 2) if rng.random() < .35)
            edges = [(u, v, rng.randint(0, 9)) for u, v in sorted(pairs)]
            sites = rng.sample(range(n), n)
            delta = max(sum(v in e for e in pairs) for v in range(n))
            mx = max(w for u, v, w in edges)
            old_gap = 0
            for k, s in enumerate(greedy(n, edges, sites), 1):
                opt, _ = enumerate_opt(n, edges, sites[:k])
                self.assertEqual(opt, subset_opt(n, edges, sites[:k]))
                self.assertEqual(s.cost, sum(edges[e][2] for e in s.edges))
                self.assertEqual(len(s.edges)+1, len(s.vertices))
                self.assertTrue(set(sites[:k]) <= s.vertices)
                m, chosen = mst(edges, s.vertices, s.edges)
                self.assertTrue(opt <= m <= s.cost)
                self.assertEqual(m == s.cost, set(chosen) == s.edges)
                self.assertGreaterEqual(s.cost-m, old_gap)
                old_gap = s.cost-m
                self.assertLessEqual(m-opt, mx*max(1, delta-1)*(n-k))
                if k == n:
                    self.assertEqual(m, opt)


class Archive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graphs = {g["id"]:g for g in jsonlines(DATA/"graphs.jsonl")}

    def test_certificates_and_corruption(self):
        rec = next(jsonlines(DATA/"opt.jsonl"))
        model = Model(self.graphs[rec["id"]], rec['k'])
        self.assertEqual(model.verify(rec), rec['opt'])
        bad = copy.deepcopy(rec)
        bad['edges'].append(bad['edges'][0])
        with self.assertRaises(ValueError):
            model.verify(bad)
        empty = dict(rec, proof={"rows":[]})
        with self.assertRaises(ValueError):
            model.verify(empty)
        branch = next(r for r in jsonlines(DATA/"opt.jsonl") if "split" in r["proof"])
        model = Model(self.graphs[branch['id']], branch['k'])
        self.assertEqual(model.verify(branch), branch["opt"])
        for v in ("0", "1"):
            bad = copy.deepcopy(branch)
            bad["proof"][v] = {"rows":[]}
            with self.assertRaises(ValueError):
                model.verify(bad)

    def test_two_orders(self):
        for g, run, cost in [(121, 2464, 626), (315, 3378, 700)]:
            graph = self.graphs[g]
            order = random_order(graph, 144, run)
            s = list(greedy(graph["n"], graph["edges"], order))[-1]
            self.assertEqual(s.cost, cost)
            self.assertEqual(mst(graph["edges"], s.vertices)[0], cost)


if __name__ == '__main__':
    unittest.main()
