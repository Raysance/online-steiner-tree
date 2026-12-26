# Experimental protocol

All numerical results use generated graphs and requests. The Mooncake discussion motivates a separate transfer-cost model. It contributes no measurement data.

## Inputs and seeds

A batch fixes the vertex count n and the edge count m. The generator draws m distinct unordered pairs uniformly without replacement and rejects disconnected graphs. It can reject early when the remaining edges could not cover all isolated vertices. Conditioning on connectivity is part of the distribution. No spanning-tree backbone is planted. Edge weights are independent discrete uniforms on 1 through 10.

| Batch | n | m | Graph IDs | Orders per graph per k |
|---|---:|---:|---:|---:|
| Main | 176 | 256 | 1–500 | 5,000 |
| Smaller graph | 160 | 233 | 10001–10200 | 500 |
| Fewer edges | 176 | 240 | 20001–20200 | 500 |
| Fresh reference | 176 | 256 | 30001–30200 | 500 |
| More edges | 176 | 272 | 40001–40200 | 500 |
| Larger graph | 192 | 279 | 50001–50200 | 500 |

The smaller and larger graphs keep the mean degree close to 2.91. The edge-count comparisons keep n fixed. Every batch uses k = 18, 36, 72 and 144. Changing n at fixed k also changes k/n, so these checks establish local sensitivity, not an isolated causal effect of graph size.

For each graph, the prefix of length k in its `sites` permutation specifies the terminal set. There is one nested family of sets per graph. For the main and sensitivity comparisons each size uses its own stream of random arrival orders. An additional matched analysis takes the original full k = 144 orders and truncates each one at four points.

1. `src/generate.cpp` initializes `std::mt19937_64` with `std::seed_seq{93912086u, 4u, id, channel}`. Channels 0, 1 and 2 govern edges, weights and the first 36 sites. Low and high 32-bit halves are consumed in order. Integer sampling rejects the biased tail.
2. To preserve the original 36-site experiment, the remaining sites are sorted and shuffled with seed `21812000 + id`. All order streams use the 32-bit routine in `src/permute.hpp`.
3. The arrival seed is `base + 10000*n + 101*k + id`, with `base = 98200000` at k = 36 and `58200000` otherwise. Each Fisher–Yates shuffle continues from the previous permutation and includes the first site. The seeds and original order identify every run without storing millions of permutations.

## Decisions and ties

The reference implementation in `src/steiner.py` starts Dijkstra at the newest terminal. The heap key is (distance, vertex ID). Neighbors are visited in the original edge order and strict improvements alone change the predecessor. The first settled old vertex ends the search. The batch solver precomputes the same settle order and predecessor tree for every possible source on the known graph. Each step uses only the current request and the purchased tree.

Let S include every used junction as well as every terminal. Kruskal computes M on all original edges whose endpoints both belong to S. A shortest path through an outside vertex cannot be used in this comparison. Ties favor purchased edges, so the chosen MST minimizes the number of replacements among all minimum-cost spanning trees. Indeed, sorting by the integer key `n * weight + is_new` gives that priority because a spanning tree uses at most n − 1 edges.

## Offline certificates

For each terminal set, orient a pruned optimum away from a terminal root. Each other terminal has one incoming arc. Each optional vertex has at most one incoming arc, and a used optional vertex must have an outgoing arc. Every selected outgoing arc at a non-root vertex requires an incoming arc other than its own reverse. Each set containing a terminal and excluding the root has at least one entering arc.

`src/solve.py` adds violated directed cuts iteratively, solving a binary model when necessary. Each record contains a feasible undirected tree of integer cost C and an independently verifiable lower bound. A row is stored as `[tag, y]`. An integer tag selects a locally reconstructed constraint, and a hexadecimal string encodes a vertex set for an entering cut. Positive y uses the lower bound and negative y uses the upper bound. Zero multipliers are omitted.

The verification scale is Q = 1,000,000. Subtract the weighted constraint coefficients from Q times the cost vector to get a residual r. Add the weighted right sides and the sum of min(0, r) over free arcs. For fixed arcs, use r times the fixed value. A branch node takes the smaller bound over the two values of its split arc. The resulting integer L must satisfy (C − 1)Q < L ≤ CQ. Integer edge costs then certify OPT = C. The checker uses no floating-point comparisons and no optimizer.

## Shared edge costs

This analysis uses the same 12 million baseline orders as the original experiments. For each graph and k we use the tree in the archived `opt.jsonl` for every order, including when a new solver run produces a different tree of equal cost. Greedy has no access to this comparator. Edges match by original edge ID. There is no credit for an equal-cost path using different edges.

### Which quantity is averaged?

Write A for the online cost, O for the certified optimum and H for the weight of the edge intersection. Compute all three shares for each run before taking means at fixed k.

~~~text
s = mean(H / O)            shared fraction
u = mean((O - H) / O)      OPT-only fraction
v = mean((A - H) / O)      Greedy-only cost in units of OPT
g = mean((A - O) / O)      total excess
p = v / u - 1              premium when u > 0

s + u = 1                  g = v - u = u * p
~~~

The premium is the ratio of two sums of normalized costs, minus one. A run with identical trees contributes zero to both sums. When the denominator vanishes for an entire group, the corresponding ratio field is blank. The same convention applies to group coverage. In a positive-weight Greedy tree every leaf is required. If such a tree contains all edges of an optimal tree, it cannot have an extra branch ending in an optional leaf.

For r orders, let f(e) count how often Greedy buys edge e. For a fixed optimal tree F, the mean H on a graph is the sum of w(e) f(e) over F divided by r. No per-order edge lists are needed. The C++ replay counts purchases in its ordinary run, before any post-processing. The Python checker enforces count bounds, the total number of tree edges (vertices used minus one per order), and the weighted sum of purchases against the original cost histogram.

The threshold in the notes is the initial mean excess divided by the final OPT-only fraction. It describes the premium that would keep the mean excess unchanged. It does not simulate a new online policy. The fixed-vertex MST gap and the unshared-cost premium have distinct definitions. For a small counterexample to monotonicity, take a triangle with AB costing 3 and AC and BC costing 2 each. In order A, B, C the ratio goes from 3/3 to 5/4 even though the final vertex set is forced. The test suite checks this instance.

### Edges marked before sampling requests

L contains an edge if it is the unique cheapest edge incident to at least one endpoint. A degree-one endpoint qualifies, a tie at an endpoint does not, and an edge is counted only once. The set L depends on the weighted graph alone. Let W be the mean fraction of O spent on L and let J be the mean fraction spent on shared edges in L.

~~~text
coverage inside L  = J / W
coverage outside L = (s - J) / (1 - W)
s = W * coverage inside L + (1 - W) * coverage outside L
~~~

The measurements use all edges of L, even those with an optional endpoint. Separately, restrict L to edges with two required endpoints. Every optimum must contain each such edge. Otherwise adding it and deleting the heavier first edge on the old path from the qualifying endpoint would save cost. Greedy can miss it when only one endpoint qualifies. If both qualify, the later endpoint must join via this edge, or the shortest path bringing both in at once must contain it.

A given edge has both endpoints requested with probability k(k−1)/(n(n−1)). Therefore the expected *absolute* weight of the restricted set, conditional on the graph, equals that probability times the weight of L. This uses linearity of expectation and does not imply a monotone normalized cost. The restricted-set hit rates pool edge counts or raw costs across runs as indicated. The coverage plot uses the two fixed groups above. The dark part of each bar is the mean fraction of O spent on marked edges with both endpoints required. At k = 144 this fraction is 45.66%, with 43.84% of O also bought by Greedy. The latter value uses the entire optimal cost as its denominator.

### All choices of one optimal comparator

To bound the effect of multiple optima, minimize and maximize the sum of w(e) f(e) over original optimal trees. For each main graph and k, use B = (O+1)r + 1 and solve twice, with weights w(e)(B + f(e)) and w(e)(B − f(e)). Original costs are integral and 0 ≤ f(e) ≤ r.

- For the plus sign, B(O+1) > (B+r)O. Among original optima the new objective minimizes shared cost.
- For the minus sign, (B−r)(O+1) > BO. Among original optima the new objective maximizes shared cost.

Both objectives preserve original optimality. The checker verifies the integer proof for each changed objective and checks that the witness still has original cost O. Dividing the extremal weighted sums by rO and averaging across graphs gives tight bounds on the mean shared fraction. Each graph and k can choose its own tree, but it must use the same tree for all 5,000 orders. These ranges are deterministic bounds on comparator choice, separate from sampling uncertainty. A tree selected separately for each order would answer another question.

### Output fields

- `results/overlap.csv` reports main means by k. The fields `shared_pct`, `opt_only_pct`, `greedy_only_pct`, `excess_pct` and `premium_pct` are 100 times s, u, v, g and p. The bounds on s appear as `min_shared_pct` and `max_shared_pct`.
- `marked_opt_pct` and `marked_shared_pct` are 100 W and 100 J. The two normalized coverage rates appear in `marked_coverage_pct` and `other_coverage_pct`.
- `both_requested_pct` is the theoretical inclusion probability for two specified endpoints. The fields starting with `forced_` restrict L to the edges with two required endpoints. They give the optimal and shared costs of this subset as fractions of O, mean numbers and raw costs of eligible and purchased edges, and pooled hit rates. `expected_forced_cost` averages the conditional absolute-cost predictions.
- `results/overlap_by_graph.csv` supplies the main per-graph inputs to the means. `results/overlap_paired.csv` compares each graph at 144 and 18 requests. Its counts use graph-level changes, with no pairing of arrival orders. The sign is final minus initial. `results/overlap_robustness.csv` repeats the means for the five independent batches without the two secondary solves.

## Data dictionary

- `data/graphs.jsonl` has one graph per line. The fields are `id`, `n`, `edges` (ordered triples of two vertex IDs and a weight) and `sites` (the full permutation).
- `data/opt.jsonl` has one record per graph and k with `opt`, feasible `edges` and a lower-bound `proof`. Arc 2j follows edge j as stored, and arc 2j + 1 reverses it.
- `data/runs.csv` has one row per graph and k with sums over permutations. `sum_alg` and `sum_mst` record costs. `sum_vertices` counts used vertices. `sum_surplus` counts induced edges outside the purchased tree. `sum_free` counts zero-cost arrivals after the first. `sum_changes` counts the fewest edge insertions needed to reach an MST.
- `alg_eq_mst`, `mst_eq_opt`, `alg_eq_opt` and `within_10` are counts. The last uses `10*ALG <= 11*OPT`, including equality and exact hits. `first_mst_only` and `cost_mst_only` identify the first ALG = M > OPT. `first_opt` identifies the first ALG = OPT. Zero denotes no such run. `cost_histogram` lists semicolon-separated `cost:count` pairs.
- `data/edge_counts.csv` stores `id,k,runs,sum_alg` followed by one purchase count per edge in original order, starting at `e0`.
- `data/robust/N-M/` repeats the graph, optimum, run total, edge count and paired tie files for each independent sensitivity batch.
- `data/overlap_bounds.jsonl.gz` contains 2,000 pairs of integer certificates for the main batch. Each line corresponds to one row of `edge_counts.csv` in the same order. The minimum-overlap certificate comes first.
- `data/prefix.csv` summarizes the same long trajectories at 18, 36, 72 and 144 requests. Each row stores the aggregate absolute edge gap, best single-swap saving, affected count, count fully repaired by one swap among affected runs, and a histogram of first violations. Histogram index 0 means no violation observed by that prefix.

## Reading the output

The mean ratio is the mean of ALG/OPT across runs. It gives each graph equal weight because the permutation counts are equal. The standard deviation uses the empirical population of runs. Quantiles use the smallest observed value whose cumulative share reaches the specified fraction. The table of paired contrasts subtracts the smaller-k graph mean from the larger-k mean and uses the sample standard deviation of the graph differences divided by the square root of the number of graphs. Endpoints are the mean plus or minus 1.96 standard errors. They are descriptive normal approximations.

The matched prefix audit uses the time when a vertex first entered the tree, including entry as a junction. A non-tree edge can improve the purchased tree exactly when it is strictly cheaper than the heaviest edge on its tree path. Its first opportunity is when the later of its two endpoints entered. Future attachments leave old paths unchanged. The program cross-checks the first violation against independent Kruskal runs at all four prefixes. Prefix OPT is unnecessary for this statistic. The recovered share divides the sum of the best one-swap savings by the sum of the edge gaps.

`results/figures.tex` draws the statistical figures directly with TikZ. The same macros are included in the standalone lecture source. The underlying numbers are in `summary.csv`, `overlap.csv`, `matched.csv` and `first_violation.csv` under `results/`.


## A rule for ties that needs no lookahead

On strictly positive weights, `src/ties.hpp` enumerates minimum-cost ways to attach the current terminal. It considers tied endpoints in increasing vertex order. At each step back toward the new terminal it enumerates the ordinary Dijkstra predecessor first, then other shortest predecessors in adjacency-list order. The first path is therefore the baseline choice in that state. It examines at most 32 paths. No tested main-run decision exceeded this cap.

For each candidate, form the new tree vertex set. Score it by summing the distance of every graph vertex to that set. Choose the lowest score and keep the first path in a score tie. Under uniform sampling of the next unseen site, dividing this score by the number of sites not yet requested gives its expected next connection cost. No part of the rule uses the actual next arrival. After the choice, retain all bought edges. The modified rule therefore satisfies exactly the same worst-case upper bound as ordinary Greedy.

`data/ties.csv` contains one paired comparison per main graph and k. The fields include the two cost sums, win/loss counts, decision tie counts, changes from the baseline choice at the policy's own current state, truncated decisions and counts within 10%. `results/ties.csv` reports means, the graph-paired savings interval, and the fraction of baseline *excess* cost removed. The sign of this table is baseline minus alternative. The four rows reuse all 10 million main orders and all their certified optima. The same fixed rule was evaluated on all 2 million additional sensitivity orders. Results for each (n, m, k) are in `results/ties_robustness.csv`. The five batches were generated separately from the main data.

The family uses discrete weights, so ties occur fairly often. With continuously drawn independent weights the policy typically has no alternative cheapest path. These measurements do not establish universal superiority or algorithmic priority.
