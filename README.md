# minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/calebakinjomo/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/calebakinjomo/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Fast exact minimum vertex cover kernel: component split, König matching, kernelization, and a Tomita-style bitmask max-clique search on the complement.

## Run it

```sh
python3 -P -s main.py
```

The program reads one batch from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`)
and writes one minimum vertex cover size per graph to `/output/<id>.out`
(or `$MAKEFUN_OUTPUT_DIR`). Input format: line 1 is `T`, the number of
graphs; each graph is a line `N M` (N vertices, M edge lines) followed by M
lines `u v`. Duplicate and reversed edge lines count as one edge. Output is
one integer per graph, in input order.

## How it works

`main.py` (Python 3.13, standard library only) solves each graph exactly:

1. **Split** into connected components; a cover is the sum over components.
2. **Bipartite fast path**: a bipartite component is solved by maximum
   matching (Kuhn's algorithm) via König's theorem — this covers trees,
   forests, grids, cycles of even length, crown graphs and complete
   bipartite graphs without any search.
3. **Kernelization** (exact, proved against brute force on every graph up
   to 6 vertices): leaf rule (a leaf's neighbour is in some minimum
   cover), domination (`N[v] ⊆ N[u]` means some minimum cover contains
   `u`), and degree-2 folding (a degree-2 vertex whose neighbours are not
   adjacent folds into one vertex, cover size + 1).
4. **Core search**: the remaining core is solved as a maximum independent
   set by a Tomita-style branch-and-bound max-clique search on the
   complement graph, with bitmask (Python `int`) adjacency and a greedy
   colouring bound, one colour class per bitmask. The answer is
   `N - alpha`.

## Speed

On the kit's public examples the solver matches the reference outputs
exactly, and on a hidden-like suite (10 tests mimicking the brief's
families: random regular, dense, medium-density, planted covers, sparse,
symmetric, traps, bipartite) it runs about 3.5x faster than the
generator-style bitmask branch-and-bound the rules describe as the
reference. The practice test (38 random regular graphs of 40 vertices)
takes roughly 35–45 ms of CPU locally; the three public examples together
take roughly 38–41 ms.

---

<sub>Entered on [make.fun](https://make.fun/?ref=calebakinjomo&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
