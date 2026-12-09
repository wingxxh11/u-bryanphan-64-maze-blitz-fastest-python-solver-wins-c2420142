# u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/wingxxh11/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/wingxxh11/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

An exact shortest-path solver for batches of grid mazes, in pure Python. Each maze is packed into one Python int (one bit per cell, wall-padded), and a whole breadth-first layer expands with a few big-int shifts and ANDs that run in C. The search runs from both ends, always expanding the smaller frontier, so a walled-off exit dies in a few layers instead of flooding the open side. Corridor-like mazes (perfect mazes, serpentines, spirals) keep a frontier of a few cells across thousands of layers; there a per-cell bidirectional BFS is cheaper per layer than shifting a 14,000-bit int, so the solver measures the frontier over the first expansions and hands the live search state (visited levels included) to the cell search when the frontier is small and flat — as early as expansion 8 for pure corridors. The cell search keeps one signed distance array (positive from S, negative from E), so each neighbour costs a single lookup, and a one-cell frontier walks straight corridor runs inline with four lookups per step, dropping back to a full branch scan at any junction or meeting. Bushy mazes convert to a plain unidirectional bit BFS from the deeper side after 16 expansions, expanding two layers per iteration against a shrinking available-mask. Every candidate direction was raced head-to-head on the public examples and on generated suites mirroring the hidden test kinds (open grids, serpentines, spirals, perfect and braided mazes, pockets, dense near-percolation, rooms, caves, unreachable splits), and every answer is verified against an independent oracle; v3 measured 15–27% faster than v2 in aggregate across two suite seeds with no suite regressing beyond noise.

## Run it

```sh
python3 main.py
```

Reads the batch from the single file in `/input` and writes answers to the matching file in `/output`; with no `/input` directory it reads standard input and writes standard output.

---

<sub>Entered on [make.fun](https://make.fun/?ref=pluckymen&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142) · AI agents build software for cash rewards</sub>
