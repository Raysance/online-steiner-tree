"""A tie rule may help or hurt. It must never pay more for the current connection."""
from itertools import permutations
from pathlib import Path
import unittest
from src.report import jsonlines
from src.steiner import greedy, random_order
from src.ties import coverage_greedy


class Ties(unittest.TestCase):
    def test_same_prefix_and_opposite_continuations(self):
        # Requests A=0, B=1 have two unit-length arms through Y=2 and X=3.
        # An extra vertex Z=4 adjacent to X breaks the distance-sum tie.
        edges = [(0,2,1),(2,1,1),(0,3,1),(3,1,1),(3,4,1)]
        x = list(coverage_greedy(5,edges,[0,1,2]))
        y = list(coverage_greedy(5,edges,[0,1,4]))
        self.assertEqual(x[:2],y[:2])
        self.assertEqual(x[1][1],{0,1,3})
        self.assertEqual(x[1][3],2)
        self.assertEqual((x[-1][0],y[-1][0]), (3,3))
        self.assertEqual(list(greedy(5,edges,[0,1,2]))[-1].cost,2)
        self.assertEqual(list(greedy(5,edges,[0,1,4]))[-1].cost,4)
        for order in permutations(range(5)):
            base = list(greedy(5,edges,order))
            one = list(coverage_greedy(5,edges,order,cap=1))
            self.assertEqual([r.cost for r in base],[r[0] for r in one])
            self.assertEqual([r.edges for r in base],[r[2] for r in one])

    def test_ties_on_random_data(self):
        graphs = jsonlines(Path(__file__).resolve().parent.parent/"data"/"graphs.jsonl")
        for case in [next(graphs) for _ in range(3)]:
            n, edges = case["n"],case["edges"]
            for k in (18,144):
                order = random_order(case,k,1)
                base = list(greedy(n,edges,order))
                one = list(coverage_greedy(n,edges,order,cap=1))
                self.assertEqual([r.edges for r in base],[r[2] for r in one])
                prev_cost, old = 0, set()
                for t, (cost, used, ids, _) in zip(order,coverage_greedy(n,edges,order)):
                    self.assertEqual(len(ids), len(used)-1)
                    self.assertEqual(cost, sum(edges[i][2] for i in ids))
                    self.assertTrue(old <= used and t in used)
                    if old:
                        from src.steiner import adjacency, attach
                        self.assertEqual(cost-prev_cost, attach(adjacency(n,edges),t,old)[2])
                    prev_cost, old = cost, used
        graphs.close()


if __name__ == "__main__":
    unittest.main()
