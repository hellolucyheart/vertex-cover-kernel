# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hellolucyheart/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hellolucyheart/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only). Least CPU wins.

## How it works

`main.py` reads the single `.in` file in `MAKEFUN_INPUT_DIR` (default
`/input`) and writes one integer per graph to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

Per graph, with adjacency as Python integer bitmasks:

- **Bipartite graphs** are solved by Koenig's theorem: a maximum matching
  (greedy bitmask matching, then Kuhn augmentation for any vertex left
  unmatched) equals a minimum vertex cover. The two-colouring expands
  frontiers as bitmasks, and a triangle at the highest-degree vertex
  short-circuits the bipartite test.
- **General graphs** use `answer = n - alpha`, where `alpha` is a maximum
  independent set found by Tomita-style branch and bound (maximum clique
  on the complement): a greedy clique cover colours the complement, each
  vertex's colour bounds the branch below it, and branching includes a
  vertex (dropping it and its neighbours) in decreasing colour order.
  Connected components are solved separately, degree-at-most-one vertices
  are taken into the independent set immediately, and sparse graphs are
  relabelled by increasing degree so colouring meets low-degree vertices
  first.
- **Parsing** turns the space/newline-separated integers into a JSON array
  with one `bytes.translate` and lets the C JSON scanner convert them,
  which is roughly twice as fast as `int()` per token at these sizes.

Verified against brute force on every graph up to 6 vertices and on random
graphs up to 16 vertices, and against the kit's public examples.

Built for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
Join make.fun with referral code `68wvraae`: https://make.fun/?ref=68wvraae
