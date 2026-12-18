[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tungviperls-rgb/min-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tungviperls-rgb/min-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover — fast exact solver

Reads a batch of graphs from stdin and prints the exact minimum vertex
cover size of each, one integer per line. Input: first line `T`, then for
each graph a line `N M` followed by `M` lines `u v` (0-based vertices).

## Algorithm

Each graph is split into connected components (bitmask frontier
expansion; a two-vertex component answers immediately), and each
component is dispatched by density and degree spread to the cheapest
exact engine measured for its family:

- **Bipartite components** (average degree ≤ 12): bitmask-BFS 2-colouring,
  then a maximum matching (greedy pass over the smaller colour class,
  Kuhn augmenting paths only for vertices greedy left unmatched).
  By König's theorem the matching size is the minimum cover. The
  colouring attempt fails within a few BFS layers on random
  non-bipartite graphs, so trying it is nearly free; how late the
  odd-cycle conflict appears also flags nearly-bipartite graphs.
- **Sparse regular-ish components** (average degree ≤ ~3.2: cubic
  graphs, odd cycles): branch and bound with degree-2 folding — a
  degree-2 vertex with non-adjacent neighbours merges with them into
  one vertex at a cost of exactly one cover vertex — plus leaf
  reductions, a greedy maximal-matching lower bound, memoisation
  before the first fold, and an initial upper bound of `N` minus a
  greedy min-degree independent set (near-optimal on regular graphs,
  where a static degree-order greedy cover is far off). Folding is
  deliberately not used at degree 4, where it rarely fires and the
  branch tree explodes.
- **Very sparse, uneven-degree components**: plain cover branch and
  bound — leaf/isolated reductions, matching lower bound, branch on a
  max-degree vertex (take it, or take all its neighbours).
- **Everything else**: minimum cover = `N − α(G)`, and `α(G)` is a
  maximum clique in the complement, solved with a Tomita-style branch
  and bound over bitmask candidate sets with greedy-colouring bounds
  packed into single ints. Sparse-to-medium uneven-degree graphs are
  first relabelled by ascending degree, which makes the colouring pick
  high-degree complement vertices first and tightens the bound
  substantially; regular, nearly-bipartite, and dense graphs keep
  their original labelling. Complete graphs answer `N − 1` directly,
  and self-loop vertices are forced into the cover and removed.

All adjacency is stored as Python int bitmasks; only the standard
library is used, and there is no network access.

## Run

```sh
python3 main.py < input.txt
```

Sample (C5, K4, P4) output:

```
3
3
2
```

If an `/input/*.in` file exists it is read instead and the answer is
written to `/output/<name>.out`.
