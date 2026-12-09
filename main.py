"""64-Maze Blitz solver.

Reads a batch of grid mazes and prints, per maze, the fewest 4-directional
steps from S to E, or -1 when E is unreachable.

Method: bit-parallel bidirectional breadth-first search.  Each maze is
packed into one Python int (one bit per cell, padded with a wall border);
a whole BFS layer expands with a few big-int shifts and ANDs, which run
in C.  The smaller frontier expands each round, so a walled-off pocket
dies in a few layers instead of flooding the open side.  On corridor-like
mazes (perfect mazes, serpentines, spirals) the frontier stays at a
handful of cells while the layer count runs to thousands, and there a
per-cell bidirectional BFS is cheaper per layer than shifting a
14,000-bit int; the solver measures the frontier over the first
expansions and hands the search state to the cell search when the
frontier is small and flat — as early as expansion 8 for pure corridors.
The cell search keeps one signed distance array (positive from S,
negative from E), so each neighbour costs a single lookup, and a
one-cell frontier walks straight corridor runs inline with four lookups
per step, dropping back to a full branch scan at any junction or
meeting.  On bushy mazes it converts to a plain unidirectional bit BFS
from the deeper side after 16 expansions, expanding two layers per
iteration against a shrinking available-mask and dropping the
bidirectional bookkeeping.
"""

import os
import sys

# Byte translation tables: '#' -> wall, everything else -> open.
_BIT_TABLE = bytes(49 if i != 35 else 48 for i in range(256))   # to '0'/'1'
_CELL_TABLE = bytes(0 if i == 35 else 1 for i in range(256))    # to 0/1

# Signed-distance storage for the cell search: a cell holds +(dist+1)
# when reached from S, -(dist+1) when reached from E, and 0 when
# unreached.  One array lookup per neighbour replaces the paired
# stamp/dist lookups.  A fresh list per switched maze (C-speed zeroing)
# beats tracking and resetting touched cells in Python.


def parse_batch(data):
    """Split raw input into per-maze records.

    Each record: (open_bits, width, start_bit, exit_bit, rows, R, C, nbits)
    where the grid is padded to (R+2) x (C+2) with wall borders and bit
    positions count from the most significant bit of the packed int.
    """
    lines = data.split(b"\n")
    total = int(lines[0])
    idx = 1
    records = []
    for _ in range(total):
        r_text, c_text = lines[idx].split()
        rows_n = int(r_text)
        cols_n = int(c_text)
        idx += 1
        rows = lines[idx:idx + rows_n]
        idx += rows_n
        width = cols_n + 2
        border = b"0" * width
        parts = [border]
        for row in rows:
            parts.append(b"0" + row.translate(_BIT_TABLE) + b"0")
        parts.append(border)
        bits = b"".join(parts)
        nbits = len(bits)
        # S and E positions via two scans of the joined row block: the
        # block joins rows with a sentinel byte so a byte offset maps
        # straight to (row, col).
        block = b"\x00".join(rows)
        s_off = block.find(b"S")
        e_off = block.find(b"E")
        stride = cols_n + 1
        start_pos = (s_off // stride + 1) * width + (s_off % stride) + 1
        exit_pos = (e_off // stride + 1) * width + (e_off % stride) + 1
        records.append((
            int(bits, 2),
            width,
            1 << (nbits - 1 - start_pos),
            1 << (nbits - 1 - exit_pos),
            rows,
            rows_n,
            cols_n,
            nbits,
        ))
    return records


def build_grid(rows, rows_n, cols_n):
    """Padded byte grid for the cell search: 1 = open, 0 = wall/border."""
    width = cols_n + 2
    grid = bytearray((rows_n + 2) * width)
    for ri, row in enumerate(rows):
        base = (ri + 1) * width + 1
        grid[base:base + cols_n] = row.translate(_CELL_TABLE)
    return grid


def cell_search(grid, width, sd, frontier_a, frontier_b, depth_a, depth_b):
    """Bidirectional per-cell BFS from a seeded state.  Returns the exact
    shortest distance, or -1 when either frontier dies out.

    _sdist encodes both sides: +(d+1) from S, -(d+1) from E, 0 unseen.
    A one-cell frontier in a corridor walks inline: straight runs (the
    common case in serpentines and spirals) advance with four lookups
    per step, and any branch or meeting drops back to the general step.
    """
    g = grid
    W = width
    walked_a_last = False
    while frontier_a and frontier_b:
        if len(frontier_a) < len(frontier_b) or (len(frontier_a) == len(frontier_b) and not walked_a_last):
            if len(frontier_a) == 1:
                u = frontier_a[0]
                # general walk step(s): find the unique unvisited neighbour
                steps = 0
                while steps < 512:
                    nxt_u = -1
                    step_dir = 0
                    branches = 0
                    v = u - 1
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = -1
                        elif d < 0:
                            return depth_a + 1 + (-d - 1)
                    v = u + 1
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = 1
                        elif d < 0:
                            return depth_a + 1 + (-d - 1)
                    v = u - W
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = -W
                        elif d < 0:
                            return depth_a + 1 + (-d - 1)
                    v = u + W
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = W
                        elif d < 0:
                            return depth_a + 1 + (-d - 1)
                    if branches != 1:
                        break
                    depth_a += 1
                    sd[nxt_u] = depth_a + 1
                    u = nxt_u
                    steps += 1
                    # straight-run fast path: keep going while the cell
                    # ahead is open and unseen and both side cells are
                    # walls (a side opening would be a branch).
                    perp = W if step_dir in (-1, 1) else 1
                    while steps < 512:
                        v = u + step_dir
                        if not g[v]:
                            break
                        d = sd[v]
                        if d < 0:
                            return depth_a + 1 + (-d - 1)
                        if d > 0:
                            break
                        if g[u - perp] or g[u + perp]:
                            break
                        depth_a += 1
                        sd[v] = depth_a + 1
                        u = v
                        steps += 1
                frontier_a = [u] if branches else []
                if not frontier_a:
                    break
                if branches == 1:
                    walked_a_last = True
                    continue
                # branch: fall through to the normal expansion below
            nxt = []
            append = nxt.append
            depth_a += 1
            mark = depth_a + 1
            for u in frontier_a:
                v = u - 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
            frontier_a = nxt
            walked_a_last = False
        else:
            if len(frontier_b) == 1:
                u = frontier_b[0]
                steps = 0
                while steps < 512:
                    nxt_u = -1
                    step_dir = 0
                    branches = 0
                    v = u - 1
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = -1
                        elif d > 0:
                            return depth_b + 1 + (d - 1)
                    v = u + 1
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = 1
                        elif d > 0:
                            return depth_b + 1 + (d - 1)
                    v = u - W
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = -W
                        elif d > 0:
                            return depth_b + 1 + (d - 1)
                    v = u + W
                    if g[v]:
                        d = sd[v]
                        if d == 0:
                            branches += 1
                            nxt_u = v
                            step_dir = W
                        elif d > 0:
                            return depth_b + 1 + (d - 1)
                    if branches != 1:
                        break
                    depth_b += 1
                    sd[nxt_u] = -(depth_b + 1)
                    u = nxt_u
                    steps += 1
                    perp = W if step_dir in (-1, 1) else 1
                    while steps < 512:
                        v = u + step_dir
                        if not g[v]:
                            break
                        d = sd[v]
                        if d > 0:
                            return depth_b + 1 + (d - 1)
                        if d < 0:
                            break
                        if g[u - perp] or g[u + perp]:
                            break
                        depth_b += 1
                        sd[v] = -(depth_b + 1)
                        u = v
                        steps += 1
                frontier_b = [u] if branches else []
                if not frontier_b:
                    break
                if branches == 1:
                    walked_a_last = False
                    continue
            nxt = []
            append = nxt.append
            depth_b += 1
            mark = -(depth_b + 1)
            for u in frontier_b:
                v = u - 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
            frontier_b = nxt
            walked_a_last = True
    return -1


def hand_over_to_cells(rows, rows_n, cols_n, nbits, hist_a, hist_b, depth_a, depth_b):
    """Seed the cell search from the bit search's frontier history: every
    visited cell keeps the level at which the bit search reached it."""
    grid = build_grid(rows, rows_n, cols_n)
    width = cols_n + 2
    sd = [0] * ((rows_n + 2) * width)
    frontier_a = []
    frontier_b = []
    for level, layer in enumerate(hist_a):
        last = level == depth_a
        mark = level + 1
        while layer:
            low = layer & -layer
            cell = nbits - low.bit_length()
            sd[cell] = mark
            if last:
                frontier_a.append(cell)
            layer ^= low
    for level, layer in enumerate(hist_b):
        last = level == depth_b
        mark = -(level + 1)
        while layer:
            low = layer & -layer
            cell = nbits - low.bit_length()
            sd[cell] = mark
            if last:
                frontier_b.append(cell)
            layer ^= low
    return cell_search(grid, width, sd, frontier_a, frontier_b, depth_a, depth_b)


def solve_maze(open_bits, width, start_bit, exit_bit, rows, rows_n, cols_n, nbits):
    visited_a = start_bit
    visited_b = exit_bit
    avail_a = open_bits & ~start_bit
    avail_b = open_bits & ~exit_bit
    frontier_a = start_bit
    frontier_b = exit_bit
    hist_a = [start_bit]
    hist_b = [exit_bit]
    depth_a = 0
    depth_b = 0
    count_a = 1
    count_b = 1
    expansions = 0
    cells_first = 0    # frontier cells over expansions 1-8
    cells_second = 0   # frontier cells over expansions 9-16
    # A bit layer costs in proportion to the int's digit count; a cell
    # layer costs in proportion to the frontier size.  The break-even
    # frontier grows with the maze, hence the scaled threshold.
    threshold = nbits // 700
    if threshold < 6:
        threshold = 6
    while frontier_a and frontier_b:
        if count_a <= count_b:
            f = frontier_a
            nxt = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & avail_a
            depth_a += 1
            if nxt & visited_b:
                for level, layer in enumerate(hist_b):
                    if nxt & layer:
                        return depth_a + level
            visited_a |= nxt
            avail_a &= ~nxt
            frontier_a = nxt
            hist_a.append(nxt)
            count_a = nxt.bit_count()
            cells = count_a
        else:
            f = frontier_b
            nxt = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & avail_b
            depth_b += 1
            if nxt & visited_a:
                for level, layer in enumerate(hist_a):
                    if nxt & layer:
                        return depth_b + level
            visited_b |= nxt
            avail_b &= ~nxt
            frontier_b = nxt
            hist_b.append(nxt)
            count_b = nxt.bit_count()
            cells = count_b
        expansions += 1
        if expansions <= 8:
            cells_first += cells
            if expansions == 8 and count_a + count_b <= 4 and cells_first <= 24:
                # Pure corridor from the first layers: hand over now
                # instead of spending eight more bit layers on it.
                return hand_over_to_cells(
                    rows, rows_n, cols_n, nbits, hist_a, hist_b, depth_a, depth_b)
        elif expansions <= 16:
            cells_second += cells
            if expansions == 16:
                # Corridor-like: small, flat frontier.  The cell search
                # walks it far cheaper than thousand-layer bit shifts.
                if (count_a + count_b < threshold
                        and cells_first + cells_second < threshold * 16
                        and cells_second <= 3 * cells_first):
                    return hand_over_to_cells(
                        rows, rows_n, cols_n, nbits, hist_a, hist_b, depth_a, depth_b)
                # Bushy maze: finish as a plain unidirectional bit BFS
                # from the deeper side, without the per-layer bit_count
                # and meeting checks.  Converting at 16 rather than 24
                # measured faster overall: the bidirectional phase has
                # already caught the shallow pockets by then, and the
                # saved bookkeeping outweighs the rare deep pocket.
                if depth_a >= depth_b:
                    visited, frontier, depth, target = visited_a, frontier_a, depth_a, exit_bit
                else:
                    visited, frontier, depth, target = visited_b, frontier_b, depth_b, start_bit
                avail = open_bits & ~visited
                while frontier:
                    if frontier & target:
                        return depth
                    nxt = ((frontier << 1) | (frontier >> 1)
                           | (frontier << width) | (frontier >> width)) & avail
                    avail &= ~nxt
                    depth += 1
                    if nxt & target:
                        return depth
                    frontier = ((nxt << 1) | (nxt >> 1)
                                | (nxt << width) | (nxt >> width)) & avail
                    avail &= ~frontier
                    depth += 1
                return -1
    return -1


def solve_batch(data):
    records = parse_batch(data)
    answers = [solve_maze(*record) for record in records]
    return ("\n".join(map(str, answers)) + "\n").encode()


def main():
    input_dir = "/input"
    if os.path.isdir(input_dir):
        names = [n for n in os.listdir(input_dir)
                 if os.path.isfile(os.path.join(input_dir, n))]
        if names:
            names.sort()
            in_path = os.path.join(input_dir, names[0])
            with open(in_path, "rb") as fh:
                data = fh.read()
            out_name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
            os.makedirs("/output", exist_ok=True)
            with open(os.path.join("/output", out_name), "wb") as fh:
                fh.write(solve_batch(data))
            return
    data = sys.stdin.buffer.read()
    sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
