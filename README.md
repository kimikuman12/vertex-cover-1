# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kimikuman12/vertex-cover-1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kimikuman12/vertex-cover-1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for up to 64 undirected graphs (N <= 40)
in pure Python 3.13 standard library, least CPU wins.

## Approach

Minimum vertex cover = N - maximum independent set, so the solver computes
the independence number exactly per connected component (bitset BFS splits
components; isolated vertices are free, self-loops force their vertex):

- **Bipartite components** are solved in polynomial time by Koenig's theorem
  (min vertex cover = max matching, Kuhn's algorithm).
- **Sparse components** (average degree <= 3.2): include/exclude
  branch-and-bound on bitmask candidate sets with degree-0/1 reductions
  (a leaf is always in some maximum independent set) and a greedy
  clique-cover upper bound.
- **Dense components** (average degree >= 26): plain max-degree
  include/exclude branching, where including a vertex deletes most of the
  candidate set.
- **Everything else**: maximum clique in the complement graph via bitset
  branch-and-bound (Tomita/BBMC) with a greedy colouring bound, vertices
  relabelled by ascending degree, colour classes built with big-int
  bit operations, and preallocated per-depth order/colour arrays.
- Every exact search starts from a strong lower bound: a greedy independent
  set improved by (1,2)-swap local search (replace one chosen vertex by two
  unchosen non-adjacent vertices whose only chosen neighbour it is). On the
  practice graphs this bound is within ~1 of optimal and cuts the search
  tree roughly by a third versus a plain greedy bound.
- Fast bulk parsing (`map(int, data.split())`), adjacency as Python-int
  bitmasks throughout, no writes anywhere except the output file.

## Benchmarks

Local CPython 3.12 (grader: 3.13), median process time, parsing included:

- Public examples: ex1-brief ~0.0 ms, ex2-edges (64 graphs) 3.3 ms,
  p1-practice (38 graphs, N=40) 46.5 ms — all outputs exact.
- Synthetic batches of 64 random G(40, p) graphs: p=0.05: 7.6 ms,
  p=0.1: 24.1 ms, p=0.2: 32.3 ms, p=0.3: 36.5 ms, p=0.5: 39.2 ms,
  p=0.7: 58.1 ms, p=0.9: 42.2 ms.
- Correctness: 600 randomized graphs (N <= 16, densities 0-1) checked
  against brute force; 180 random N=40 graphs cross-checked between the
  two independent exact solvers; structured cases (paths, cycles, cliques,
  complete bipartite, empty, self-loops) exact; read-only-directory run
  verified.

## Run

The grader runs `python3 -P -s main.py` once per test: the program reads
the sole batch file from `$MAKEFUN_INPUT_DIR` (fallback `/input`) and
writes one exact cover size per line to the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (fallback `/output`).
