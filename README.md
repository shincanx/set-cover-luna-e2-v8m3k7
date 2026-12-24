# Exact Set Cover — Fractional Dual Bounds with Exclusion Branching

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/shincanx/set-cover-luna-e2-v8m3k7/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/shincanx/set-cover-luna-e2-v8m3k7/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets), written for the make.fun bounty
[Exact Set Cover Benchmark (Python)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918).

## Method

- Subsets are 40-bit masks in Python integers; duplicates and dominated
  subsets are dropped before search.
- Several greedy dual-ascent passes (different element orders) build
  feasible fractional dual weights. Their average is a smooth dual
  solution: the weight of the still-uncovered elements is a lower bound
  on the subsets still needed, evaluated in the search through byte
  lookup tables over the uncovered mask.
- Greedy covers under a few deterministic orderings give an upper bound.
  When it meets the ceiling of the dual bound, the instance is done.
- Otherwise a branch-and-bound search looks for a strictly smaller
  cover. It branches on a low-degree uncovered element with exclusion
  branching: branch *i* takes candidate *i* and forbids the earlier
  candidates, so the branches partition the cover space without
  repetition and no memo table is needed. Nodes are pruned by the dual
  weight bound, a counting bound, and a packing bound (uncovered
  elements no two of which share an allowed subset need distinct
  subsets). Forced candidates and the one-subset remainder are handled
  directly.

The program reads the batch file from `MAKEFUN_INPUT_DIR` (fallback
`/input`) and writes answers to `MAKEFUN_OUTPUT_DIR` (fallback
`/output`), with a stdin/stdout fallback when no input file is present.
Python 3.13, standard library only, deterministic.
