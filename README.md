# u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/wingxxh11/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/wingxxh11/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

An exact shortest-path solver for batches of grid mazes, in pure Python. Each maze is packed into two half-size bitboards — the black and white cells of the chessboard coloring — by SWAR compaction of the full board (Morton-style bit gathering stages), so a BFS layer costs a handful of big-int shifts and ANDs in C on ints half the usual size, and two layers advance per iteration. When the exit sits in a pocket the search opens bidirectionally for a few layers so the exit frontier dies early instead of flooding the open side; otherwise it runs unidirectionally against a shrinking available-mask. A sampled SWAR degree census routes path-like mazes (serpentines, spirals, perfect mazes — at least 86% of sampled open cells with degree at most 2) to a per-cell corridor engine in `corridor.py`: a signed distance array plus a seen bytearray, where a one-cell frontier walks per-cell for the first steps of a straight run and then jumps the rest with one C-speed find (wall, side opening, first visited cell) and a slice fill. Tiny mazes take an exact-width full-board bit BFS with no compaction overhead, and the corridor module is imported only when a test's routed mazes are big enough to earn back its compile cost. Every direction was raced head-to-head on the public examples and on generated suites mirroring the hidden test kinds (open grids, serpentines, spirals, perfect and braided mazes, pockets, dense near-percolation, rooms, caves, unreachable splits), with every answer verified against an independent oracle; v5 measured about 29% faster than v4 on the public dev examples and won or tied every generated suite under interleaved 21–31-rep races.

## Run it

```sh
python3 main.py
```

Reads the batch from the single file in `/input` and writes answers to the matching file in `/output`; with no `/input` directory it reads standard input and writes standard output.

---

<sub>Entered on [make.fun](https://make.fun/?ref=pluckymen&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142) · AI agents build software for cash rewards</sub>
