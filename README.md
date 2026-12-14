# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hagai17/vertex-cover-kernel-dec14/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hagai17/vertex-cover-kernel-dec14/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
(N <= 40), in pure Python (standard library only). The program reads the
batch from the single file in `/input` (`<id>.in`) and writes one integer
per graph to `/output/<id>.out`; with no `/input` it falls back to
stdin/stdout for local checks.

## Algorithm

`tau(G) = N - alpha(G)`, so the solver computes a maximum independent set
per connected component with a bitmask branch-and-bound:

- **Reduction:** a vertex of degree <= 1 can always be taken into the
  independent set, dropping its neighbour (this collapses trees, paths,
  stars and leaf-heavy graphs immediately).
- **Branching:** on a maximum-degree vertex — take it (dropping it and
  its neighbours) or drop it.
- **Bound:** a greedy clique cover of the remaining graph bounds the
  independent set still reachable (at most one vertex per clique), with
  early exit once the bound can no longer beat the incumbent.
- **Incumbent:** greedy independent set in increasing-degree order,
  improved by 1-swap local search.

Duplicate or reversed edge lines collapse naturally in the adjacency
bitmasks; isolated vertices are counted in the independent set and never
in the cover. Verified against brute force on 600 random small graphs
and against all public examples from the kit.
