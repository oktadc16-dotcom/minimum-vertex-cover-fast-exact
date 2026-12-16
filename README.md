# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/oktadc16-dotcom/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/oktadc16-dotcom/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of small undirected graphs,
in pure Python (standard library only). Built for the make.fun bounty
"Minimum Vertex Cover: Fast Exact Graph Kernel"
(`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`).

## Problem

`main.py` reads a batch of graphs from `/input/<id>.in` and writes the
exact minimum vertex cover size of each graph to `/output/<id>.out`, one
integer per line. Line 1 is `T` (1..64); each graph is `N M`
(1 <= N <= 40) followed by `M` edge lines `u v`. Edges may be listed
more than once, in either order. When `/input` does not exist the
program falls back to stdin/stdout, so the public sample can be checked
with `python3 main.py < sample.txt`.

## Approach

Minimum vertex cover = `N` - maximum independent set (MIS). Per graph:

- **Reductions**: isolated vertices go straight into the MIS; a leaf can
  always be taken into some maximum independent set, so leaf + neighbour
  are removed together, repeatedly.
- **Components**: bitmask BFS splits connected components and 2-colours
  each one, detecting bipartiteness at the same time.
- **Bipartite components**: by Koenig's theorem the minimum cover equals
  the maximum matching, found by a greedy matching plus Kuhn augmenting
  paths.
- **General components**: Tomita-style MCQ branch-and-bound for maximum
  clique on the complement graph - bitmask greedy colouring bounds,
  prefix candidate masks, a min-degree greedy lower bound, and
  single-candidate / clique shortcuts. Irregular sparse graphs are
  first relabelled by ascending degree, which tightens the colouring
  bound substantially there; regular graphs are left untouched.

Vertex sets are Python integers used as bitmasks throughout (N <= 40).
The solver is deterministic and uses no randomness, timestamps, or
network.

## Verification

- Public examples from the bounty kit (`ex1-brief`, `ex2-edges`,
  `p1-practice`): all outputs match the reference exactly.
- 3,000 random small graphs (N <= 14, densities 0..1) checked against
  brute-force enumeration: all match.
- Structured edge cases with known answers: empty graph, N=1, complete
  graph K40 (39), matching (20), star (1), path/cycle C40 (20),
  K20,20 (20), two disjoint K20s (38), four Petersen graphs (24),
  5x8 grid (20), duplicate edges, isolated vertices.

## Local timing (indicative, shared VM)

- `p1-practice` (38 regular graphs, N=40, degree 3..13): ~43 ms/batch
  in-process; ~86 ms wall for a full `python3 -P -s main.py` run
  including interpreter startup.
- `ex2-edges` (64 mixed edge-case graphs): ~2.4 ms/batch.
- Worst synthetic batches of 64 random regular N=40 graphs: ~0.1 s,
  far under the 1.9 s per-test cap.

## License

MIT - see `LICENSE`.
