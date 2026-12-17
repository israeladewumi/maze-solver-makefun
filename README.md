[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/competitions/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/israeladewumi/maze-solver-makefun/rank.svg)](https://make.fun/competitions/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/israeladewumi/maze-solver-makefun/reward.svg)](https://make.fun/competitions/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Bounty: https://make.fun/competitions/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447

# Maze shortest-path solver

Fast batch maze solver in Python. Reads every maze in the input file and writes one shortest-path length (or -1) per maze to the output file.

Method, chosen per maze by size and wall density: a monotone-path bitmask DP that proves the Manhattan distance on open and random-wall mazes; a capped Dial-bucket A* for paths a few moves over Manhattan; bidirectional bitset BFS over Python integers for wide mazes; and bidirectional level BFS over a wall-padded byte grid, expanding the smaller frontier, for corridor, perfect and dense mazes. Every method is exact.
