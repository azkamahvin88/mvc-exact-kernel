# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/azkamahvin88/mvc-exact-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/azkamahvin88/mvc-exact-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs with up to 40
vertices each, in pure Python 3.13 (stdlib only, no network). Built for
the make.fun competition
`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`, where the
score is least CPU time under a 1.9 s cap per hidden test.

## How it works

Per graph, in order:

1. **Connected components** are split and solved independently
   (isolated vertices are free), with exact memoization of repeated
   components inside a batch.
2. **Bipartite components** are solved in polynomial time via Koenig's
   theorem (minimum vertex cover = maximum matching, Kuhn's algorithm).
3. Other components get a greedy upper bound (max-degree cover and the
   complement of greedy min-degree independent sets) and a
   maximal-matching lower bound; if they meet, done.
4. Otherwise an adaptive exact search runs, chosen by benchmarked
   density:
   - average degree >= 2.8 (or a small independent set): **maximum
     clique on the complement graph** (Tomita-style branch and bound
     with a greedy coloring bound over Python-int bitsets), using
     `MVC = n - alpha`;
   - very sparse, leaf-heavy graphs: **direct vertex-cover branch and
     bound** (branch on a max-degree vertex: take it or all its
     neighbours; leaf-parent reduction, isolated removal,
     maximal-matching lower bound, closed form for paths/cycles).

Input is parsed from raw bytes with `map(int, data.split())`; only `os`
and `sys` are imported, so startup cost stays minimal.

## Run

Grading mode: reads the single `*.in` file in `/input/` and writes the
answers (one integer per graph) to `/output/<id>.out`:

```sh
python3 -P -s main.py
```

Local fallback (only when `/input/` does not exist): reads stdin and
writes stdout.

Input format: first line `T`, then per graph a line `N M` followed by
`M` lines `u v` (undirected, duplicates allowed).

## License

MIT — see [LICENSE](LICENSE).
