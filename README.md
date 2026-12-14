[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tungviperls-rgb/min-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tungviperls-rgb/min-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover for batches of undirected graphs (N ≤ 40, T ≤ 64),
optimised for least CPU time. Reads graphs from `/input/<id>.in` and writes one
optimal cover size per line to `/output/<id>.out`; with no `/input` files it
falls back to stdin/stdout.

Algorithm: split into connected components; bipartite components are solved in
polynomial time via König's theorem (maximum matching); leaf-neighbour
reduction shrinks sparse components; odd cycles are answered directly; the
remaining components use bit-parallel branch-and-bound maximum clique
(Tomita-style greedy-colouring bound, Python ints as bitsets) on the complement
graph, since minimum vertex cover = N − maximum independent set.

## Run it

```
python3 main.py
```

Input format: first line `T`, then per graph `N M` followed by `M` lines `u v`.
Output: one integer per graph, the exact minimum vertex cover size.

<sub>Entered on [make.fun](https://make.fun/?ref={referral_code}&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
