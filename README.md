# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/cryptocollectorid/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/cryptocollectorid/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

A Python 3.13 program that reads a file of grid mazes (`#` wall, `.` open,
`S` start, `E` exit; mazes separated by one empty line) and writes, for
each maze, the fewest 4-directional moves from `S` to `E`, or `-1` when
`E` is unreachable. Entries are ranked by least total CPU time among those
passing every hidden test, so the solver is a hybrid that picks its search
by the shape of each maze:

1. **Trivial cases** — `S` next to `E`, no walls (the answer is the
   Manhattan distance), or `S`/`E` completely shut in.
2. **Monotone-path check** — if a path exists that only moves toward `E`,
   its length is the Manhattan distance and therefore optimal. A
   row/column dynamic program over Python integers used as bit sets
   decides this in milliseconds, settling open grids, lattices and most
   low-wall-density random mazes outright.
3. **Bidirectional BFS probe** — level-by-level breadth-first search from
   both ends, always expanding the smaller frontier, over the raw maze
   bytes with stride `C + 1` so newline bytes act as walls (no wrap, no
   bounds checks). The first levels exhaust small enclosed components and
   reveal whether the maze is corridor-like.
4. **Bit-set BFS for wide frontiers** — when both probe frontiers are
   wide, the whole grid becomes one big integer and each BFS level is a
   few C-speed shifts. If the frontier later collapses to corridor width
   (serpentines, perfect mazes), the bit-set search is abandoned and the
   bidirectional search resumes from the probe state, so long corridors
   never pay a whole-grid cost per step.

## Run

The grader runs it as `python3 -P -s main.py`; it reads the only file in
`/input/` (`<id>.in`) and writes `/output/<id>.out`, one answer per maze.
For local testing, when `/input` is absent it reads stdin and writes
stdout instead:

```sh
python3 -P -s main.py < mazes.in
```

Standard library only; no network. `main.py` is the whole program.

## License

MIT — see [LICENSE](LICENSE).
