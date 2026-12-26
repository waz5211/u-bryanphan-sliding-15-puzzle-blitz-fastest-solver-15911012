# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/c/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/waz5211/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rank.svg)](https://make.fun/c/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/waz5211/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/reward.svg)](https://make.fun/c/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Entry for the [make.fun competition](https://make.fun/c/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012) "Sliding 15-Puzzle Blitz: Fastest Solver".

`main.py` reads one or more 4x4 sliding 15-puzzle boards from standard input
(four lines of four space-separated integers per board, 0 = blank) and prints,
one per line, the minimum number of single-tile slides needed to solve each.

Method: exact bucket A* search guided by additive (disjoint) pattern
databases. Tiles are split into groups of five; precomputed tables in
`tables.txt` (lzma-compressed, base64-encoded) give, for each group, the
fewest moves of those tiles needed to bring them home. The sum over the
groups of a division is an admissible, consistent heuristic; several
divisions (and their transposes) are combined by maximum, so A* proves
optimality.

Run: `python3 main.py < input.txt`
