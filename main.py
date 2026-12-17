"""Fastest maze shortest-path solver.

Reads the single file /input/<id>.in (one or more mazes separated by one
empty line) and writes one answer per maze to /output/<id>.out: the fewest
4-directional moves from S to E, or -1 when E is unreachable.  When /input
is absent it falls back to stdin/stdout, which is only for local testing.

Algorithm, per maze (a hybrid, chosen by the maze's shape):

1. Trivial cases: S next to E, no walls (answer is the Manhattan distance),
   or S/E completely shut in.
2. Monotone-path check: if a path exists that only moves toward E, its
   length is the Manhattan distance, which is optimal.  This is decided by
   a row/column dynamic program over Python integers used as bit sets,
   propagating reachability along each line by repeated doubling.  It
   settles open grids, lattices and most low-wall-density random mazes in
   a couple of milliseconds.
3. Bidirectional breadth-first search, level by level, always expanding
   the smaller frontier, over the raw maze bytes with stride C+1 so the
   newline bytes act as walls (a padded wall row above and below makes
   every neighbour index safe and wrap-free).  The first levels double as
   a probe: a small enclosed component is exhausted at once, and the
   frontier sizes tell whether the maze is corridor-like.
4. If both probe frontiers are wide (open, roomy or random mazes), switch
   to a level-by-level BFS over one big integer used as a bit set of all
   cells, which expands a whole level with a few C-speed shifts.  If the
   frontier later collapses to corridor width, abandon it and resume the
   bidirectional search from the probe state, so long serpentine
   corridors never pay the bit-set cost per step.

Only the standard library is used, and only `os`/`sys` are imported.
"""

import os
import sys

# Byte translation for bit-set construction: open cells ('.', 'S', 'E')
# become the ASCII digit '1', everything else ('#', newline) becomes '0',
# so int(translated, 2) is a bit set with one bit per cell.
_BITS = bytes(49 if c in (46, 83, 69) else 48 for c in range(256))


def _monotone_reachable(chunk, width, sr, sc, er, ec):
    """True if E is reachable from S moving only toward E.

    Such a path has exactly the Manhattan length, so it is a shortest
    path.  The search stays inside the rectangle spanned by S and E and
    sweeps line by line (rows or columns, whichever there are fewer of),
    propagating reachability along each line with doubling shifts masked
    by the open cells, so a jump never crosses a wall.
    """
    dr = er - sr
    dc = ec - sc
    r0, r1 = (sr, er) if sr <= er else (er, sr)
    c0, c1 = (sc, ec) if sc <= ec else (ec, sc)
    if abs(dr) <= abs(dc):
        # Sweep rows from S's row to E's row; propagate along columns.
        lines = abs(dr) + 1
        span = c1 - c0 + 1
        start_at = sc - c0
        target_at = ec - c0
        propagate_right = dc >= 0  # toward increasing column
        row_sweep = True
    else:
        # Sweep columns from S's column to E's column; propagate along rows.
        lines = abs(dc) + 1
        span = r1 - r0 + 1
        start_at = sr - r0
        target_at = er - r0
        propagate_right = dr >= 0  # toward increasing row
        row_sweep = False

    prev = 0
    for i in range(lines):
        if row_sweep:
            r = sr + i if dr >= 0 else sr - i
            line = chunk[r * width + c0:r * width + c1 + 1]
        else:
            c = sc + i if dc >= 0 else sc - i
            line = chunk[r0 * width + c:r1 * width + c + 1:width]
        open_mask = int(line.translate(_BITS), 2)
        reach = prev & open_mask
        if i == 0:
            reach |= 1 << (span - 1 - start_at)
            reach &= open_mask
        # Closure under steps toward the target along this line, by
        # doubling: jump_mask has a bit wherever a jump of the current
        # length lands only on open cells.
        jump_mask = open_mask
        jump = 1
        if propagate_right:
            # Increasing index along the line is decreasing bit position.
            while jump < span:
                reach |= (reach >> jump) & jump_mask
                jump_mask &= jump_mask >> jump
                jump <<= 1
        else:
            while jump < span:
                reach |= (reach << jump) & jump_mask
                jump_mask &= jump_mask << jump
                jump <<= 1
        if not reach:
            return False
        prev = reach
    return bool(prev & (1 << (span - 1 - target_at)))


def _bidirectional(grid, width, front, back, df, db, budget):
    """Bidirectional level BFS; expand the smaller frontier each level.

    `grid` is a bytearray or list of ints holding the padded maze, with
    cells visited from S marked 1 and from E marked 2 ('.' is 46, walls
    and newlines are anything else).  `front`/`back` are the current
    frontiers at distances `df`/`db`.  Returns (answer, None) when the
    search finishes, or (None, state) when `budget` newly visited cells
    is exceeded, so the caller can resume later from the same state.

    Meeting correctness: before a level is expanded, df + db is below the
    true distance (otherwise the two visited balls would already share a
    cell of a shortest path), so stepping onto a cell visited from the
    other side gives the exact distance df + db after the increment.
    """
    visited = 0
    while front and back:
        if len(front) <= len(back):
            cur, own, other = front, 1, 2
            df += 1
            from_front = True
        else:
            cur, own, other = back, 2, 1
            db += 1
            from_front = False
        nxt = []
        append = nxt.append
        answer = df + db
        for p in cur:
            n = p + 1
            b = grid[n]
            if b == 46:
                grid[n] = own
                append(n)
            elif b == other:
                return answer, None
            n = p - 1
            b = grid[n]
            if b == 46:
                grid[n] = own
                append(n)
            elif b == other:
                return answer, None
            n = p + width
            b = grid[n]
            if b == 46:
                grid[n] = own
                append(n)
            elif b == other:
                return answer, None
            n = p - width
            b = grid[n]
            if b == 46:
                grid[n] = own
                append(n)
            elif b == other:
                return answer, None
        if from_front:
            front = nxt
        else:
            back = nxt
        if budget is not None:
            visited += len(nxt)
            if visited > budget:
                return None, (grid, front, back, df, db)
    return -1, None


def _bitset_bfs(chunk, width, start, target, manhattan, cells):
    """Level BFS with the whole grid as one big-integer bit set.

    Bit i of the integer is cell i of the raw maze bytes (stride
    width = C + 1, newline bits are 0), so the four neighbours of a
    frontier are four shifts and wrap-around is masked out by the
    newline/wall bits.  Returns the distance, -1, or None if the
    frontier collapses to corridor width with much of the grid still
    unvisited -- then per-cell search is cheaper per level and the
    caller resumes it instead.
    """
    open_mask = int(chunk[::-1].translate(_BITS), 2)
    frontier = 1 << start
    target_bit = 1 << target
    unvisited = open_mask ^ frontier
    # A frontier narrower than this costs less to expand cell by cell
    # than one big-integer level over `cells` bits.
    narrow = cells // 10000
    if narrow < 12:
        narrow = 12
    dist = 0
    while frontier:
        frontier = (frontier << 1 | frontier >> 1 |
                    frontier << width | frontier >> width) & unvisited
        unvisited ^= frontier
        dist += 1
        # The grid is bipartite: the answer has Manhattan's parity.
        if dist >= manhattan and (dist - manhattan) & 1 == 0:
            if frontier & target_bit:
                return dist
        if dist & 63 == 0 and frontier:
            if frontier.bit_count() < narrow and \
                    unvisited.bit_count() > 4096:
                return None
    return -1


def solve_maze(chunk):
    """Answer for one maze given as raw bytes (rows joined by '\\n')."""
    if chunk.endswith(b"\n"):
        chunk = chunk[:-1]
    newline = chunk.find(b"\n")
    cols = newline if newline >= 0 else len(chunk)
    width = cols + 1
    start = chunk.find(b"S")
    target = chunk.find(b"E")
    sr, sc = divmod(start, width)
    er, ec = divmod(target, width)
    manhattan = abs(er - sr) + abs(ec - sc)
    if manhattan == 1:
        return 1
    rows = (len(chunk) + 1) // width
    cells = rows * cols
    walls = chunk.count(b"#")
    if walls == 0:
        return manhattan

    # S or E shut in by walls/edges: no path, whatever the rest holds.
    for pos, r, c in ((start, sr, sc), (target, er, ec)):
        if (r == 0 or chunk[pos - width] == 35) and \
                (r == rows - 1 or chunk[pos + width] == 35) and \
                (c == 0 or chunk[pos - 1] == 35) and \
                (c == cols - 1 or chunk[pos + 1] == 35):
            return -1

    density = walls / cells
    if cells >= 4000 and density <= 0.40 and manhattan > 30:
        if _monotone_reachable(chunk, width, sr, sc, er, ec):
            return manhattan

    # Padded grid for the bidirectional search: a wall row above and
    # below, newline bytes as side walls, so p +/- 1 and p +/- width
    # are always in range and never wrap.
    grid = bytearray(b"#" * width)
    grid += chunk
    grid += b"\n"
    grid += b"#" * width
    front = [width + start]
    back = [width + target]
    grid[front[0]] = 1
    grid[back[0]] = 2

    if cells < 2000:
        answer, _ = _bidirectional(grid, width, front, back, 0, 0, None)
        return answer

    # Probe: run the bidirectional search for a bounded number of
    # visited cells.  This exhausts small enclosed components, solves
    # short mazes outright, and reveals the frontier width.
    budget = cells // 80
    if budget < 400:
        budget = 400
    elif budget > 4000:
        budget = 4000
    answer, state = _bidirectional(grid, width, front, back, 0, 0, budget)
    if answer is not None:
        return answer
    grid, front, back, df, db = state
    narrowest = len(front) if len(front) < len(back) else len(back)

    if cells >= 60000 and density <= 0.42 and narrowest >= 48:
        # Wide frontiers: big-integer levels beat per-cell expansion.
        answer = _bitset_bfs(chunk, width, start, target, manhattan, cells)
        if answer is not None:
            return answer
        # Frontier collapsed later (e.g. a corridor after a room):
        # resume the per-cell search from the probe state.
    elif cells < 60000 and density <= 0.42 and narrowest > 3:
        answer = _bitset_bfs(chunk, width, start, target, manhattan, cells)
        if answer is not None:
            return answer

    # Continue per-cell.  A list of ints indexes faster than a bytearray
    # when many cells will be visited; keep the bytearray for dense
    # mazes (perfect mazes, small components) where building the list
    # would cost more than it saves.
    if cells >= 20000 and (density <= 0.42 or narrowest >= 12):
        grid = list(grid)
    answer, _ = _bidirectional(grid, width, front, back, df, db, None)
    return answer


def main():
    names = []
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        answers = [str(solve_maze(chunk))
                   for chunk in data.split(b"\n\n")]
        os.makedirs("/output", exist_ok=True)
        out_path = os.path.join("/output", name[:-3] + ".out")
        with open(out_path, "wb") as fh:
            fh.write(("\n".join(answers) + "\n").encode("ascii"))
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            answers = [str(solve_maze(chunk))
                       for chunk in data.split(b"\n\n")]
            sys.stdout.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
