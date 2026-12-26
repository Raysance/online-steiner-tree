# Online Steiner Tree

**Ruiyang Li · Online Algorithms · Lecture Notes++**

[Lecture notes (PDF)](https://github.com/Raysance/online-steiner-tree/blob/main/notes/Online-Steiner-Tree-Lecture-Notes.pdf) · [Standalone LaTeX source](https://github.com/Raysance/online-steiner-tree/blob/main/notes/Online-Steiner-Tree-Lecture-Notes.tex) · [Main results](results/summary.csv) · [Shared edge costs](results/overlap.csv) · [Matched trajectories](results/matched.csv) · [Sensitivity checks](results/robustness.csv)

How much does it cost to connect sites before knowing which ones will need service? The notes prove the tight logarithmic deterministic competitive ratio. The experiments ask a different question. On a fixed family of random graphs, why does Greedy get closer to the optimum on average while matching it exactly less often?

## Findings

Each row below uses 500 graphs and 5,000 permutations per graph. The offline optimum is certified separately for each graph and terminal set.

| Requests | Mean ALG / OPT | Within 10% | Exact hits out of 2,500,000 | Vertex-set term | Edge-choice term |
|---:|---:|---:|---:|---:|---:|
| 18 | 1.07271 | 75.86% | 49,254 | 6.591% | 0.681% |
| 36 | 1.06962 | 83.49% | 2,018 | 5.416% | 1.547% |
| 72 | 1.06442 | 93.39% | 16 | 3.566% | 2.876% |
| 144 | 1.05653 | 99.54% | 1 | 0.929% | 4.724% |

Let S be the vertices Greedy actually used and M the minimum spanning tree cost on the original induced graph G[S]. The decomposition is exact for every run.

~~~text
(ALG - OPT) / OPT = (M - OPT) / OPT + (ALG - M) / OPT
                       vertex set         edge choice
~~~

From 18 to 144 requests, the mean vertex-set term fell and the mean edge-choice term rose on all 500 graphs. The mean ratio fell on 418 of them. Five additional batches with 1,000 fresh graphs in total showed the same changes in the two terms and the mean ratio in aggregate. The numerical rates depend on the graph model.

### Why the two terms add up to a smaller gap

Take the opening example. The trees spend 6 on the same edges. After cancelling those costs, Greedy pays 4 where an optimal tree pays 2. A 100% premium on one quarter of the offline budget gives a 25% excess on the entire tree.

The [shared-cost comparison](results/overlap.csv) repeats this calculation on the original orders. Fix one optimal tree per graph and request count. Scale each run so that OPT costs 100, then average. The two rightmost columns use the same cost difference but divide it by different quantities.

| Requests | Shared cost | OPT only | Greedy only | Premium on OPT-only cost | Excess on all of OPT |
|---:|---:|---:|---:|---:|---:|
| 18 | 76.21 | 23.79 | 31.07 | 30.56% | 7.27% |
| 36 | 78.90 | 21.10 | 28.06 | 33.00% | 6.96% |
| 72 | 81.89 | 18.11 | 24.55 | 35.58% | 6.44% |
| 144 | 84.57 | 15.43 | 21.09 | 36.63% | 5.65% |

The unshared fraction of OPT shrank from 23.79% to 15.43%. At 144 requests it would take a 47.11% premium on that fraction to sustain the initial 7.27% excess. The observed premium was 36.63%. All calculations precede rounding.

**Why more of the cost is shared.** Mark any edge that is uniquely cheapest at either endpoint before drawing the requests. If both endpoints are required, every optimum uses that edge. If it is uniquely cheapest at both ends, Greedy must also buy it. From 18 to 144 requests, the fraction of OPT spent on marked edges rose from 34.83% to 56.34%. Greedy covered 86.73% and 95.38% of that spending, respectively. Coverage outside this fixed group was close to 71% at both endpoints.

**Scope.** Even the largest possible mean overlap at 18 requests (77.08%) is below the smallest at 144 (83.26%) when each comparator stays fixed across orders. All five [additional batches](results/overlap_robustness.csv) show rising mean coverage and falling mean excess. On [73 of the 500 main graphs](results/overlap_paired.csv), both rose. The local edge argument guarantees certain shared edges. The trend in the ratio remains empirical.

### Why exact hits become rare

On the same 2.5 million 144-request trajectories, the first strict MST cycle violation had median arrival index 20. A single best retrospective exchange could remove 86.03% of the aggregate edge-choice gap at request 18 and 17.45% at request 144. This diagnostic assumes a full refund for one old edge. The actual online decisions remain irrevocable.

### An online change that preserves the guarantee

When several attachments have the same minimum cost, prefer the one that leaves the lowest sum of distances to the new tree over all graph vertices. This uses the known graph only. In the [paired comparison](results/ties.csv) at 144 requests, the mean ratio fell from 1.05653 to 1.05088. The new tie rule won on 1,830,105 orders, lost on 198,188 and tied on 471,707. It has no effect when the minimum-cost path is unique. The main experiment uses integer weights. All 20 (n, m, k) cells of the [independent graph batches](results/ties_robustness.csv) show a positive mean saving of 0.434 to 0.663 percentage points.

## Run locally

Unzip or clone the project and run these commands from its root. The first four use only the Python standard library (tested with Python 3.9 and 3.13).

~~~sh
python3 run.py demo
python3 run.py check
python3 run.py case 1 144 1 --trace
python3 -m unittest discover -s tests -v
~~~

- `demo` prints the seven-vertex example, the adaptive diamond sequence and the two-tier KV-block model. Add `--depth 4 --trace` for every adversary decision and its offline path.
- `check` verifies all graphs, 6,000 offline optimality certificates and 4,000 proofs for the shared-cost bounds, checks histograms and edge frequencies, regenerates the summary tables and TikZ figures, and independently replays two exceptional runs. It reads the archived batch aggregates.
- `case GRAPH_ID K ORDER_ID` reconstructs one order with the Python implementation. Graph and order IDs start at 1. Vertex and edge IDs start at 0. The trace includes the first cycle violation and the best final one-edge exchange. Try `case 121 144 2464` and `case 315 144 3378` for the only two final trees satisfying ALG = M at k = 144 in the main experiment.
- The tests cover subset DP versus exhaustive enumeration, zero-weight edges, tied paths, adaptive diamonds, certificate corruption, shared costs, alternative optima, single swaps, matched prefixes and cache replication.

### Recompute every online decision

The replay needs a C++17 compiler with thread support and Python. Set `CXX` to the compiler executable if `c++` is unavailable. No optimization package is needed for this step.

~~~sh
python3 run.py replay --jobs 3
~~~

This replays 10 million main runs and 2 million sensitivity runs. A second pass over the 2.5 million longest main trajectories checks the prefix diagnostics. The tie comparison also replays every main and sensitivity order. These reused orders do not increase the sample size. The program compares each regenerated histogram, edge purchase count, fixed-vertex MST statistic and tie comparison against the archive.

### Rebuild from random seeds

Only this mode requires NumPy and HiGHS. The pinned versions were tested with Python 3.13 on macOS and Apple Clang. The examples below use a POSIX shell.

~~~sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python run.py rebuild --jobs 3 --out rebuilt
~~~

The rebuild regenerates every graph, weight and site permutation, solves the 6,000 original offline instances and 4,000 secondary objectives, verifies the certificates and runs all replay passes. Seed generation uses rejection sampling. The sparsest sensitivity batch can take several minutes. Equivalent optimal trees and dual multipliers can differ, so the verifier compares certified costs. The main overlap table always uses the original archived witness, with separate bounds over all optimal witnesses. This solver targets the supplied instances.

Use `--jobs 1` for serial execution. The commands `check`, `replay` and `rebuild` all accept `--out NEW_DIRECTORY`. They write recomputed results to a fresh directory and leave the archived files unchanged. Without this flag, intermediate products stay in temporary directories.

## Data and methods

- [Experimental protocol, fields and seeds](METHODS.md)
- [All graph-level averages](results/by_graph.csv), [paired differences](results/paired.csv) and [two exceptional cases](results/examples.csv)
- [Shared cost by graph](results/overlap_by_graph.csv), [paired changes](results/overlap_paired.csv) and [coverage across batches](results/overlap_robustness.csv)
- [First-violation distribution](results/first_violation.csv) and [one-exchange diagnostic](results/matched.csv)
- [Robustness by configuration](results/robustness.csv) and [paired estimates](results/robustness_paired.csv)
- [Rack model](results/replicas.csv) and [monochrome TikZ figures](results/figures.tex)

The cache application is an analytical model motivated by [Mooncake](https://github.com/kvcache-ai/Mooncake). No model weights, production traces, third-party source trees or GPU benchmarks are included.

## Source layout

| Files | Purpose |
|---|---|
| `src/steiner.py`, `src/diamond.py` | Incremental Greedy, Kruskal, exact enumeration, subset DP, cycle audits and the adaptive adversary |
| `src/generate.cpp`, `src/permute.hpp` | Graph generation and reproducible request orders |
| `src/replay.cpp`, `src/prefix.hpp` | Batch online solver, fixed-set MSTs and matched-prefix diagnostics |
| `src/ties.py`, `src/ties.hpp` | A shortest-path tie rule and its independent Python implementation |
| `src/solve.py`, `src/certificate.py` | Directed-cut solver and solver-independent integer verifier |
| `src/report.py`, `src/matched.py`, `src/robust.py` | Aggregation, consistency tests and sensitivity analysis |
| `src/overlap.py` | Shared costs, local edge conditions and bounds over alternative optimal trees |
| `src/replicas.py`, `src/plot.py` | Two-tier transfer model and native LaTeX plots |
| `tests/` | Reference and cross-implementation tests |

## Build the notes

The [TeX file](https://github.com/Raysance/online-steiner-tree/blob/main/notes/Online-Steiner-Tree-Lecture-Notes.tex) is self-contained. A standard TeX Live installation with TikZ, booktabs, algorithmicx and Latin Modern suffices. In the repository, run the following.

~~~sh
cd notes
pdflatex -halt-on-error Online-Steiner-Tree-Lecture-Notes.tex
pdflatex -halt-on-error Online-Steiner-Tree-Lecture-Notes.tex
~~~

To compile the data plots separately, run `pdflatex results/figures.tex` from the project root. All figures are drawn directly in LaTeX.
