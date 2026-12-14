# makefun-vertex-cover

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/meomuop21/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd#leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/meomuop21/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd#leaderboard)

Exact minimum vertex cover for a batch of graphs (up to 64 graphs, up to
40 vertices each), written for speed in pure Python 3.13 (standard library
only). Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

## How it works

Minimum vertex cover = N − (maximum independent set), so the program
computes a maximum independent set over bitmask adjacency:

- isolated vertices are dropped and the graph is split into connected
  components, each solved separately;
- degree ≤ 1 vertices are taken into the independent set immediately
  (always safe), which strips trees, paths and planted structure;
- the remaining core is renumbered by increasing degree, then solved by
  one of two exact branch-and-bound searches chosen by density:
  - sparse cores: branch on a maximum-degree vertex (in / out), with
    the degree ≤ 1 reduction applied at every node;
  - denser cores: a BBMC-style maximum-clique search on the complement
    graph, bounded by a greedy colouring of the candidates and seeded
    with a greedy independent set.

Input parsing uses a prebuilt token table for large inputs, since dense
batches carry ~100k numbers.

## Run it

The program reads the only file in `MAKEFUN_INPUT_DIR` (fallback
`/input`) and writes `<id>.out` in `MAKEFUN_OUTPUT_DIR` (fallback
`/output`), one integer per graph:

```sh
mkdir -p in out
printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' > in/sample.in
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
cat out/sample.out   # 3, 3, 2
```
