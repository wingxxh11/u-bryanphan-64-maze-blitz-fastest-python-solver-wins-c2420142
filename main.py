"""Solver for the 64-Maze Blitz batch task.

Input is a batch of grid mazes; for each maze the program prints the
length of the shortest 4-directional path from S to E, or -1 when no
path exists.

Two engines share the work.  The bit engine packs a maze into a single
Python int (one bit per cell, wall-padded) and expands a whole BFS
layer with a handful of big-int shifts and ANDs executed in C; it runs
from both ends, always expanding the smaller frontier, and after 16
expansions it converts to a unidirectional bit BFS from the deeper
side, taking two layers per iteration against a shrinking
available-mask.  The cell engine is a per-cell bidirectional BFS over
a signed distance array (positive distances from S, negative from E)
with a parallel seen bytearray, so every neighbour costs one lookup.

A SWAR degree census on the packed int chooses the engine up front:
a density pre-gate rejects bushy mazes, and degree statistics over
the middle rows then detect corridor-dominated mazes (perfect mazes,
serpentines, spirals), which seed the cell engine directly and skip
the bit phase.  Inside the cell engine, a one-cell frontier walks
per-cell for the first steps of a corridor; once a straight run
proves long, the walk jumps the remainder of the run with one
C-speed find (next wall, first side opening, first visited cell)
and a slice fill of the distance array, stopping exactly at the
first branch cell, meeting, or own-visited cell.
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


def _jump(g, sd, seen, u, step_dir, W, depth, sign):
    """Jump along a straight corridor run from u in direction step_dir.

    The run ends at the first wall or the first cell with a side opening
    (a branch cell, included as the landing cell).  A C-speed find on
    the seen bytearray locates the first visited cell in the run: none
    = fill the whole run by slice; other-side sign = meeting; own sign
    = stop just before it.  (The other side's seed can sit in the
    middle of a run, so a landing-cell check alone would be wrong.)
    Returns (new_u, new_depth, meeting_distance_or_None, progressed).
    """
    perp = W if step_dir in (-1, 1) else 1
    if g[u - perp] or g[u + perp]:
        # u itself is a branch cell: the general step must scan it.
        return u, depth, None, False
    if step_dir == 1:
        row_end = (u // W + 1) * W
        end = g.find(0, u + 1, row_end) - 1
        a = g.find(1, u + 1 - W, end - W + 1)
        if a >= 0 and a + W < end:
            end = a + W
        b = g.find(1, u + 1 + W, end + W + 1)
        if b >= 0 and b - W < end:
            end = b - W
        if end <= u:
            return u, depth, None, False
        nz = seen.find(1, u + 1, end + 1)
        if nz < 0:
            cnt = end - u
            if sign > 0:
                sd[u + 1:end + 1] = range(depth + 2, depth + 2 + cnt)
            else:
                sd[u + 1:end + 1] = range(-depth - 2, -depth - 2 - cnt, -1)
            seen[u + 1:end + 1] = b"\x01" * cnt
            return end, depth + cnt, None, True
        d = sd[nz]
        if d * sign < 0:
            other = -d - 1 if sign > 0 else d - 1
            return u, depth, depth + (nz - u) + other, True
        if nz == u + 1:
            return u, depth, None, False
        cnt = nz - 1 - u
        if sign > 0:
            sd[u + 1:nz] = range(depth + 2, depth + 2 + cnt)
        else:
            sd[u + 1:nz] = range(-depth - 2, -depth - 2 - cnt, -1)
        seen[u + 1:nz] = b"\x01" * cnt
        return nz - 1, depth + cnt, None, True
    if step_dir == -1:
        row_base = (u // W) * W
        end = g.rfind(0, row_base, u) + 1
        a = g.rfind(1, end - W, u - W)
        if a >= 0 and a + W > end:
            end = a + W
        b = g.rfind(1, end + W, u + W)
        if b >= 0 and b - W > end:
            end = b - W
        if end >= u:
            return u, depth, None, False
        nz = seen.rfind(1, end, u)
        if nz < 0:
            cnt = u - end
            if sign > 0:
                sd[end:u] = range(depth + 1 + cnt, depth + 1, -1)
            else:
                sd[end:u] = range(-depth - 1 - cnt, -depth - 1)
            seen[end:u] = b"\x01" * cnt
            return end, depth + cnt, None, True
        d = sd[nz]
        if d * sign < 0:
            other = -d - 1 if sign > 0 else d - 1
            return u, depth, depth + (u - nz) + other, True
        if nz == u - 1:
            return u, depth, None, False
        cnt = u - nz - 1
        if sign > 0:
            sd[nz + 1:u] = range(depth + 1 + cnt, depth + 1, -1)
        else:
            sd[nz + 1:u] = range(-depth - 1 - cnt, -depth - 1)
        seen[nz + 1:u] = b"\x01" * cnt
        return nz + 1, depth + cnt, None, True
    # vertical: column slices (C-speed copies of ~R bytes)
    c = u % W
    r = u // W
    col = g[c::W]
    scol = seen[c::W]
    if step_dir == W:
        end_r = col.find(0, r + 1) - 1
        a = g[c - 1::W].find(1, r + 1, end_r + 1)
        if 0 <= a < end_r:
            end_r = a
        b = g[c + 1::W].find(1, r + 1, end_r + 1)
        if 0 <= b < end_r:
            end_r = b
        if end_r <= r:
            return u, depth, None, False
        nz = scol.find(1, r + 1, end_r + 1)
        end = end_r * W + c
        if nz < 0:
            cnt = end_r - r
            if sign > 0:
                sd[u + W:end + 1:W] = range(depth + 2, depth + 2 + cnt)
            else:
                sd[u + W:end + 1:W] = range(-depth - 2, -depth - 2 - cnt, -1)
            seen[u + W:end + 1:W] = b"\x01" * cnt
            return end, depth + cnt, None, True
        d = sd[nz * W + c]
        if d * sign < 0:
            other = -d - 1 if sign > 0 else d - 1
            return u, depth, depth + (nz - r) + other, True
        if nz == r + 1:
            return u, depth, None, False
        cnt = nz - 1 - r
        land = (nz - 1) * W + c
        if sign > 0:
            sd[u + W:land + 1:W] = range(depth + 2, depth + 2 + cnt)
        else:
            sd[u + W:land + 1:W] = range(-depth - 2, -depth - 2 - cnt, -1)
        seen[u + W:land + 1:W] = b"\x01" * cnt
        return land, depth + cnt, None, True
    end_r = col.rfind(0, 0, r) + 1
    a = g[c - 1::W].rfind(1, end_r, r)
    if a > end_r:
        end_r = a
    b = g[c + 1::W].rfind(1, end_r, r)
    if b > end_r:
        end_r = b
    if end_r >= r:
        return u, depth, None, False
    nz = scol.rfind(1, end_r, r)
    end = end_r * W + c
    if nz < 0:
        cnt = r - end_r
        if sign > 0:
            sd[end:u:W] = range(depth + 1 + cnt, depth + 1, -1)
        else:
            sd[end:u:W] = range(-depth - 1 - cnt, -depth - 1)
        seen[end:u:W] = b"\x01" * cnt
        return end, depth + cnt, None, True
    d = sd[nz * W + c]
    if d * sign < 0:
        other = -d - 1 if sign > 0 else d - 1
        return u, depth, depth + (r - nz) + other, True
    if nz == r - 1:
        return u, depth, None, False
    cnt = r - nz - 1
    land = (nz + 1) * W + c
    if sign > 0:
        sd[land:u:W] = range(depth + 1 + cnt, depth + 1, -1)
    else:
        sd[land:u:W] = range(-depth - 1 - cnt, -depth - 1)
    seen[land:u:W] = b"\x01" * cnt
    return land, depth + cnt, None, True


def cell_search(grid, width, sd, seen, frontier_a, frontier_b, depth_a, depth_b):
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
                    seen[nxt_u] = 1
                    u = nxt_u
                    steps += 1
                    # Short runs step per-cell (jump finds cost more
                    # than a few steps); after 3 straight steps the
                    # run is long enough to jump the rest in one
                    # C-speed find + slice fill.
                    perp = W if step_dir in (-1, 1) else 1
                    pre = 0
                    while pre < 3:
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
                        seen[v] = 1
                        u = v
                        steps += 1
                        pre += 1
                    if pre == 3:
                        d0 = depth_a
                        u, depth_a, meet, prog = _jump(g, sd, seen, u, step_dir, W, depth_a, 1)
                        if meet is not None:
                            return meet
                        steps += depth_a - d0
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
                        seen[v] = 1
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
                        append(v)
                    elif d < 0:
                        return depth_a + (-d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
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
                    seen[nxt_u] = 1
                    u = nxt_u
                    steps += 1
                    perp = W if step_dir in (-1, 1) else 1
                    pre = 0
                    while pre < 3:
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
                        seen[v] = 1
                        u = v
                        steps += 1
                        pre += 1
                    if pre == 3:
                        d0 = depth_b
                        u, depth_b, meet, prog = _jump(g, sd, seen, u, step_dir, W, depth_b, -1)
                        if meet is not None:
                            return meet
                        steps += depth_b - d0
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
                        seen[v] = 1
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
                        append(v)
                    elif d > 0:
                        return depth_b + (d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark
                        seen[v] = 1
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
    seen = bytearray((rows_n + 2) * width)
    frontier_a = []
    frontier_b = []
    for level, layer in enumerate(hist_a):
        last = level == depth_a
        mark = level + 1
        while layer:
            low = layer & -layer
            cell = nbits - low.bit_length()
            sd[cell] = mark
            seen[cell] = 1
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
            seen[cell] = 1
            if last:
                frontier_b.append(cell)
            layer ^= low
    return cell_search(grid, width, sd, seen, frontier_a, frontier_b, depth_a, depth_b)


def _is_corridor_maze(o, W, nbits):
    """True when >=85% of open cells have degree <= 2.  A density
    pre-gate skips bushy mazes (corridor mazes are about half wall,
    so density above 3/4 cannot be corridor-dominated), and the
    degree statistics run on the middle half of the rows only: the
    corridor/bushy gap is wide (observed fractions 0.93+ vs 0.57-),
    so a sampled estimate decides safely at half the cost."""
    if o.bit_count() * 4 > nbits * 3:
        return False
    rows_total = nbits // W
    r1 = rows_total // 4
    r2 = rows_total - r1
    sub = (o >> (nbits - r2 * W)) & ((1 << ((r2 - r1) * W)) - 1)
    open_count = sub.bit_count()
    if not open_count:
        return False
    a1 = (sub << 1) & sub
    a2 = (sub >> 1) & sub
    a3 = (sub << W) & sub
    a4 = (sub >> W) & sub
    deg3 = ((a1 & a2) & (a3 | a4)) | ((a3 & a4) & (a1 | a2))
    return (open_count - deg3.bit_count()) * 20 >= open_count * 17


def solve_maze(open_bits, width, start_bit, exit_bit, rows, rows_n, cols_n, nbits):
    if nbits >= 6000 and _is_corridor_maze(open_bits, width, nbits):
        # Pure corridor maze: seed the cell search directly and skip
        # the bit phase plus hand-over extraction entirely.
        grid = build_grid(rows, rows_n, cols_n)
        sd = [0] * ((rows_n + 2) * width)
        s_pos = nbits - start_bit.bit_length()
        e_pos = nbits - exit_bit.bit_length()
        sd[s_pos] = 1
        sd[e_pos] = -1
        seen = bytearray((rows_n + 2) * width)
        seen[s_pos] = 1
        seen[e_pos] = 1
        return cell_search(grid, width, sd, seen, [s_pos], [e_pos], 0, 0)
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
    # Parse the whole batch first, then solve maze by maze; the
    # answers keep input order, one per line.
    records = parse_batch(data)
    solve = solve_maze
    answers = [solve(*record) for record in records]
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
