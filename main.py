"""64-Maze Blitz solver.

Reads a batch of grid mazes and prints, per maze, the fewest 4-directional
steps from S to E, or -1 when E is unreachable.

Method: bit-parallel bidirectional breadth-first search.  Each maze is
packed into one Python int (one bit per cell, padded with a wall border);
a whole BFS layer expands with a few big-int shifts and ANDs, which run
in C.  The smaller frontier expands each round, so a walled-off pocket
dies in a few layers instead of flooding the open side.  On corridor-like
mazes (perfect mazes, serpentines) the frontier stays at a handful of
cells while the layer count runs to thousands, and there a per-cell
bidirectional BFS is cheaper per layer than shifting a 14,000-bit int;
the solver measures the frontier over the first 16 expansions and hands
the search state to the cell search when the frontier is small and flat.
On bushy mazes it converts to a plain unidirectional bit BFS from the
deeper side after 24 expansions, dropping the bidirectional bookkeeping.
"""

import os
import sys

# Byte translation tables: '#' -> wall, everything else -> open.
_BIT_TABLE = bytes(49 if i != 35 else 48 for i in range(256))   # to '0'/'1'
_CELL_TABLE = bytes(0 if i == 35 else 1 for i in range(256))    # to 0/1

# Reusable distance storage for the cell search, stamped per maze so no
# per-maze allocation is needed.  Max padded grid is 122 x 122.
_MAX_CELLS = 122 * 122
_stamp_a = [0] * _MAX_CELLS
_stamp_b = [0] * _MAX_CELLS
_dist_a = [0] * _MAX_CELLS
_dist_b = [0] * _MAX_CELLS
_epoch = [0]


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
        start_pos = -1
        exit_pos = -1
        for ri, row in enumerate(rows):
            parts.append(b"0" + row.translate(_BIT_TABLE) + b"0")
            if start_pos < 0:
                j = row.find(b"S")
                if j >= 0:
                    start_pos = (ri + 1) * width + j + 1
            if exit_pos < 0:
                j = row.find(b"E")
                if j >= 0:
                    exit_pos = (ri + 1) * width + j + 1
        parts.append(border)
        bits = b"".join(parts)
        nbits = len(bits)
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


def cell_search(grid, width, frontier_a, frontier_b, depth_a, depth_b, epoch):
    """Bidirectional per-cell BFS from a seeded state.  Returns the exact
    shortest distance, or -1 when either frontier dies out."""
    g = grid
    stamp_a, stamp_b = _stamp_a, _stamp_b
    dist_a, dist_b = _dist_a, _dist_b
    walked_a_last = False
    while frontier_a and frontier_b:
        # Corridor walk: a one-cell frontier in a one-wide corridor just
        # follows its only unvisited neighbour.  Walking up to 64 steps
        # inline skips the frontier-list churn per step; each walk step
        # is still one full BFS level with its meeting check, and the
        # cap returns control to the side choice so a dying opposite
        # frontier is noticed promptly.
        if len(frontier_a) == 1 and len(frontier_a) <= len(frontier_b) and not walked_a_last:
            u = frontier_a[0]
            steps = 0
            while steps < 64:
                nxt_u = -1
                branches = 0
                v = u - 1
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + 1 + dist_b[v]
                    branches += 1
                    nxt_u = v
                v = u + 1
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + 1 + dist_b[v]
                    branches += 1
                    nxt_u = v
                v = u - width
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + 1 + dist_b[v]
                    branches += 1
                    nxt_u = v
                v = u + width
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + 1 + dist_b[v]
                    branches += 1
                    nxt_u = v
                if branches != 1:
                    break
                depth_a += 1
                stamp_a[nxt_u] = epoch
                dist_a[nxt_u] = depth_a
                u = nxt_u
                steps += 1
            frontier_a = [u] if branches else []
            if branches != 1:
                if not frontier_a:
                    break
                # fall through to the normal expansion below
            else:
                walked_a_last = True
                continue
        if len(frontier_b) == 1 and (len(frontier_b) < len(frontier_a) or walked_a_last):
            u = frontier_b[0]
            steps = 0
            while steps < 64:
                nxt_u = -1
                branches = 0
                v = u - 1
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + 1 + dist_a[v]
                    branches += 1
                    nxt_u = v
                v = u + 1
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + 1 + dist_a[v]
                    branches += 1
                    nxt_u = v
                v = u - width
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + 1 + dist_a[v]
                    branches += 1
                    nxt_u = v
                v = u + width
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + 1 + dist_a[v]
                    branches += 1
                    nxt_u = v
                if branches != 1:
                    break
                depth_b += 1
                stamp_b[nxt_u] = epoch
                dist_b[nxt_u] = depth_b
                u = nxt_u
                steps += 1
            frontier_b = [u] if branches else []
            if branches != 1:
                if not frontier_b:
                    break
            else:
                walked_a_last = False
                continue
        walked_a_last = False
        if len(frontier_a) <= len(frontier_b):
            nxt = []
            append = nxt.append
            depth_a += 1
            for u in frontier_a:
                v = u - 1
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + dist_b[v]
                    stamp_a[v] = epoch
                    dist_a[v] = depth_a
                    append(v)
                v = u + 1
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + dist_b[v]
                    stamp_a[v] = epoch
                    dist_a[v] = depth_a
                    append(v)
                v = u - width
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + dist_b[v]
                    stamp_a[v] = epoch
                    dist_a[v] = depth_a
                    append(v)
                v = u + width
                if g[v] and stamp_a[v] != epoch:
                    if stamp_b[v] == epoch:
                        return depth_a + dist_b[v]
                    stamp_a[v] = epoch
                    dist_a[v] = depth_a
                    append(v)
            frontier_a = nxt
        else:
            nxt = []
            append = nxt.append
            depth_b += 1
            for u in frontier_b:
                v = u - 1
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + dist_a[v]
                    stamp_b[v] = epoch
                    dist_b[v] = depth_b
                    append(v)
                v = u + 1
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + dist_a[v]
                    stamp_b[v] = epoch
                    dist_b[v] = depth_b
                    append(v)
                v = u - width
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + dist_a[v]
                    stamp_b[v] = epoch
                    dist_b[v] = depth_b
                    append(v)
                v = u + width
                if g[v] and stamp_b[v] != epoch:
                    if stamp_a[v] == epoch:
                        return depth_b + dist_a[v]
                    stamp_b[v] = epoch
                    dist_b[v] = depth_b
                    append(v)
            frontier_b = nxt
    return -1


def hand_over_to_cells(rows, rows_n, cols_n, nbits, hist_a, hist_b, depth_a, depth_b):
    """Seed the cell search from the bit search's frontier history: every
    visited cell keeps the level at which the bit search reached it."""
    grid = build_grid(rows, rows_n, cols_n)
    width = cols_n + 2
    _epoch[0] += 1
    epoch = _epoch[0]
    frontier_a = []
    frontier_b = []
    for level, layer in enumerate(hist_a):
        last = level == depth_a
        while layer:
            low = layer & -layer
            cell = nbits - low.bit_length()
            _stamp_a[cell] = epoch
            _dist_a[cell] = level
            if last:
                frontier_a.append(cell)
            layer ^= low
    for level, layer in enumerate(hist_b):
        last = level == depth_b
        while layer:
            low = layer & -layer
            cell = nbits - low.bit_length()
            _stamp_b[cell] = epoch
            _dist_b[cell] = level
            if last:
                frontier_b.append(cell)
            layer ^= low
    return cell_search(grid, width, frontier_a, frontier_b, depth_a, depth_b, epoch)


def solve_maze(open_bits, width, start_bit, exit_bit, rows, rows_n, cols_n, nbits):
    visited_a = start_bit
    visited_b = exit_bit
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
    cells_recent = 0   # frontier cells over expansions 17-24
    # A bit layer costs in proportion to the int's digit count; a cell
    # layer costs in proportion to the frontier size.  The break-even
    # frontier grows with the maze, hence the scaled threshold.
    threshold = nbits // 700
    if threshold < 6:
        threshold = 6
    while frontier_a and frontier_b:
        if count_a <= count_b:
            f = frontier_a
            nxt = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & open_bits
            nxt &= ~visited_a
            depth_a += 1
            if nxt & visited_b:
                for level, layer in enumerate(hist_b):
                    if nxt & layer:
                        return depth_a + level
            visited_a |= nxt
            frontier_a = nxt
            hist_a.append(nxt)
            count_a = nxt.bit_count()
            cells = count_a
        else:
            f = frontier_b
            nxt = ((f << 1) | (f >> 1) | (f << width) | (f >> width)) & open_bits
            nxt &= ~visited_b
            depth_b += 1
            if nxt & visited_a:
                for level, layer in enumerate(hist_a):
                    if nxt & layer:
                        return depth_b + level
            visited_b |= nxt
            frontier_b = nxt
            hist_b.append(nxt)
            count_b = nxt.bit_count()
            cells = count_b
        expansions += 1
        if expansions <= 8:
            cells_first += cells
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
        elif expansions <= 24:
            cells_recent += cells
            if expansions == 24:
                if count_a + count_b < threshold and cells_recent < threshold * 8:
                    return hand_over_to_cells(
                        rows, rows_n, cols_n, nbits, hist_a, hist_b, depth_a, depth_b)
                # Bushy maze: finish as a plain unidirectional bit BFS
                # from the deeper side, without the per-layer bit_count
                # and meeting checks.
                if depth_a >= depth_b:
                    visited, frontier, depth, target = visited_a, frontier_a, depth_a, exit_bit
                else:
                    visited, frontier, depth, target = visited_b, frontier_b, depth_b, start_bit
                while frontier:
                    if frontier & target:
                        return depth
                    nxt = ((frontier << 1) | (frontier >> 1)
                           | (frontier << width) | (frontier >> width)) & open_bits
                    nxt &= ~visited
                    visited |= nxt
                    frontier = nxt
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
