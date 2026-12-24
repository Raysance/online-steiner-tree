"""Independent checks of the matched-order and cache-replication analyses."""
from itertools import permutations
from pathlib import Path
import random
import unittest
from src.report import jsonlines
from src.replicas import complete_racks, rack_opt, compare
from src.steiner import (enumerate_opt, greedy, exchange_witness, mst, random_order,
                         VILLAGE)

DATA = Path(__file__).resolve().parent.parent / "data"


class Cycles(unittest.TestCase):
    def test_timestamp_by_direct_inspection(self):
        for g in list(jsonlines(DATA/"graphs.jsonl"))[:5]:
            edges = g["edges"]
            for run in (1, 2, 19):
                order = random_order(g, 144, run)
                steps = list(greedy(g["n"], edges, order))
                first = None
                for k, cur in enumerate(steps, 1):
                    middle, _ = mst(edges, cur.vertices)
                    if middle < cur.cost and first is None:
                        first = k
                    if k in (18,36,72,144):
                        pred, gain, swap = exchange_witness(g["n"], edges, steps[:k])
                        self.assertEqual(pred, first)
                        self.assertLessEqual(gain, cur.cost-middle)
                        self.assertEqual(swap is None, middle == cur.cost)
                        if swap:
                            add, remove = swap
                            new_ids = (cur.edges-{remove}) | {add}
                            new_cost, _ = mst([edges[i] for i in new_ids], cur.vertices)
                            self.assertEqual(new_cost, cur.cost-gain)

    def test_exhaustive_single_swap(self):
        for order in permutations(range(4)):
            steps = list(greedy(7, VILLAGE, order))
            t = steps[-1]
            best = t.cost
            for drop in t.edges:
                for j in set(range(len(VILLAGE)))-t.edges:
                    changed = (t.edges-{drop}) | {j}
                    best = min(best, mst([VILLAGE[x] for x in changed], t.vertices)[0])
            self.assertEqual(t.cost-best, exchange_witness(7, VILLAGE, steps)[1])

    def test_replay_in_notes(self):
        g = next(jsonlines(DATA/"graphs.jsonl"))
        e = g["edges"]
        steps = list(greedy(g["n"], e, random_order(g,144,1)))
        self.assertEqual(exchange_witness(g["n"], e, steps[:14]), (14,2,(226,149)))
        self.assertEqual(exchange_witness(g["n"], e, steps), (14,5,(37,149)))
        self.assertEqual((steps[-1].cost, mst(e,steps[-1].vertices)[0]), (679,654))


class CacheReplication(unittest.TestCase):
    def test_uniform_racks_all_orders(self):
        edges = complete_racks(3, 2)
        for order in permutations(range(6)):
            for i, step in enumerate(greedy(6, edges, order),1):
                self.assertEqual(step.cost, rack_opt(order[:i],2))
        self.assertEqual([row["cost"] for row in compare()], [231,84,84])

    def test_perturbed_racks(self):
        rng = random.Random(14017)
        base = complete_racks(3, 2, 10, 40)
        for _ in range(100):
            e = [(a,b,rng.randint(w,w+w//5)) for a,b,w in base]
            order = rng.sample(range(6), rng.randint(2,6))
            s = list(greedy(6,e,order))[-1]
            opt, _ = enumerate_opt(6,e,order)
            self.assertLessEqual(rack_opt(order,2,10,40), opt)
            self.assertLessEqual(5*s.cost, 6*opt)


if __name__ == "__main__":
    unittest.main()
