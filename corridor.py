"""Corridor engine: bidirectional per-cell BFS with straight-run jumps.

Signed distance array: +(d+1) from S, -(d+1) from E, 0 unseen; a
parallel seen bytearray lets C-speed finds locate the first visited
cell inside a corridor run.  A one-cell frontier walks per-cell for
the first steps of a run; once the run proves long, one find (next
wall / side opening / visited cell) plus a slice fill jumps it.
Vertical jumps read a strided column slice, so their run scans run
on a short contiguous copy of one column.
"""
_CELL = bytes(0 if i == 35 else 1 for i in range(256))


def _jump(g, gtbox, sd, seen, u, step, W, H, depth, sign):
    perp = W if step in (-1, 1) else 1
    if g[u - perp] or g[u + perp]:
        return u, depth, None
    if step == 1:
        gfind = g.find
        row_end = (u // W + 1) * W
        end = gfind(0, u + 1, row_end) - 1
        a = gfind(1, u + 1 - W, end - W + 1)
        if a >= 0 and a + W < end:
            end = a + W
        b = gfind(1, u + 1 + W, end + W + 1)
        if b >= 0 and b - W < end:
            end = b - W
        if end <= u:
            return u, depth, None
        nz = seen.find(1, u + 1, end + 1)
        if nz < 0:
            cnt = end - u
            if sign > 0:
                sd[u + 1:end + 1] = range(depth + 2, depth + 2 + cnt)
            else:
                sd[u + 1:end + 1] = range(-depth - 2, -depth - 2 - cnt, -1)
            seen[u + 1:end + 1] = b"\x01" * cnt
            return end, depth + cnt, None
        d = sd[nz]
        if d * sign < 0:
            return u, depth, depth + (nz - u) + (-d - 1 if sign > 0 else d - 1)
        if nz == u + 1:
            return u, depth, None
        cnt = nz - 1 - u
        if sign > 0:
            sd[u + 1:nz] = range(depth + 2, depth + 2 + cnt)
        else:
            sd[u + 1:nz] = range(-depth - 2, -depth - 2 - cnt, -1)
        seen[u + 1:nz] = b"\x01" * cnt
        return nz - 1, depth + cnt, None
    if step == -1:
        row_base = (u // W) * W
        end = g.rfind(0, row_base, u) + 1
        a = g.rfind(1, end - W, u - W)
        if a >= 0 and a + W > end:
            end = a + W
        b = g.rfind(1, end + W, u + W)
        if b >= 0 and b - W > end:
            end = b - W
        if end >= u:
            return u, depth, None
        nz = seen.rfind(1, end, u)
        if nz < 0:
            cnt = u - end
            if sign > 0:
                sd[end:u] = range(depth + 1 + cnt, depth + 1, -1)
            else:
                sd[end:u] = range(-depth - 1 - cnt, -depth - 1)
            seen[end:u] = b"\x01" * cnt
            return end, depth + cnt, None
        d = sd[nz]
        if d * sign < 0:
            return u, depth, depth + (u - nz) + (-d - 1 if sign > 0 else d - 1)
        if nz == u - 1:
            return u, depth, None
        cnt = u - nz - 1
        if sign > 0:
            sd[nz + 1:u] = range(depth + 1 + cnt, depth + 1, -1)
        else:
            sd[nz + 1:u] = range(-depth - 1 - cnt, -depth - 1)
        seen[nz + 1:u] = b"\x01" * cnt
        return nz + 1, depth + cnt, None
    c = u % W
    r = u // W
    col = g[c::W]
    scol = seen[c::W]
    if step > 0:
        end_r = col.find(0, r + 1) - 1
        a = g[c - 1::W].find(1, r + 1, end_r + 1)
        if 0 <= a < end_r:
            end_r = a
        b = g[c + 1::W].find(1, r + 1, end_r + 1)
        if 0 <= b < end_r:
            end_r = b
        if end_r <= r:
            return u, depth, None
        nz = scol.find(1, r + 1, end_r + 1)
        end = end_r * W + c
        if nz < 0:
            cnt = end_r - r
            if sign > 0:
                sd[u + W:end + 1:W] = range(depth + 2, depth + 2 + cnt)
            else:
                sd[u + W:end + 1:W] = range(-depth - 2, -depth - 2 - cnt, -1)
            seen[u + W:end + 1:W] = b"\x01" * cnt
            return end, depth + cnt, None
        d = sd[nz * W + c]
        if d * sign < 0:
            return u, depth, depth + (nz - r) + (-d - 1 if sign > 0 else d - 1)
        if nz == r + 1:
            return u, depth, None
        cnt = nz - 1 - r
        land = (nz - 1) * W + c
        if sign > 0:
            sd[u + W:land + 1:W] = range(depth + 2, depth + 2 + cnt)
        else:
            sd[u + W:land + 1:W] = range(-depth - 2, -depth - 2 - cnt, -1)
        seen[u + W:land + 1:W] = b"\x01" * cnt
        return land, depth + cnt, None
    end_r = col.rfind(0, 0, r) + 1
    a = g[c - 1::W].rfind(1, end_r, r)
    if a > end_r:
        end_r = a
    b = g[c + 1::W].rfind(1, end_r, r)
    if b > end_r:
        end_r = b
    if end_r >= r:
        return u, depth, None
    nz = scol.rfind(1, end_r, r)
    end = end_r * W + c
    if nz < 0:
        cnt = r - end_r
        if sign > 0:
            sd[end:u:W] = range(depth + 1 + cnt, depth + 1, -1)
        else:
            sd[end:u:W] = range(-depth - 1 - cnt, -depth - 1)
        seen[end:u:W] = b"\x01" * cnt
        return end, depth + cnt, None
    d = sd[nz * W + c]
    if d * sign < 0:
        return u, depth, depth + (r - nz) + (-d - 1 if sign > 0 else d - 1)
    if nz == r - 1:
        return u, depth, None
    cnt = r - nz - 1
    land = (nz + 1) * W + c
    if sign > 0:
        sd[land:u:W] = range(depth + 1 + cnt, depth + 1, -1)
    else:
        sd[land:u:W] = range(-depth - 1 - cnt, -depth - 1)
    seen[land:u:W] = b"\x01" * cnt
    return land, depth + cnt, None


def _walk_a(g, gtbox, sd, seen, u, W, H, depth):
    steps = 0
    while steps < 4096:
        nxt_u = -1
        step = 0
        branches = 0
        v = u - 1
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = -1
            elif d < 0:
                return [u], depth, depth + 1 + (-d - 1)
        v = u + 1
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = 1
            elif d < 0:
                return [u], depth, depth + 1 + (-d - 1)
        v = u - W
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = -W
            elif d < 0:
                return [u], depth, depth + 1 + (-d - 1)
        v = u + W
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = W
            elif d < 0:
                return [u], depth, depth + 1 + (-d - 1)
        if branches != 1:
            return ([u] if branches else []), depth, None
        depth += 1
        sd[nxt_u] = depth + 1
        seen[nxt_u] = 1
        u = nxt_u
        steps += 1
        perp = W if step in (-1, 1) else 1
        pre = 0
        while pre < 3:
            v = u + step
            if not g[v]:
                break
            d = sd[v]
            if d < 0:
                return [u], depth, depth + 1 + (-d - 1)
            if d > 0:
                break
            if g[u - perp] or g[u + perp]:
                break
            depth += 1
            sd[v] = depth + 1
            seen[v] = 1
            u = v
            steps += 1
            pre += 1
        if pre == 3:
            d0 = depth
            u, depth, meet = _jump(g, gtbox, sd, seen, u, step, W, H, depth, 1)
            if meet is not None:
                return [u], depth, meet
            steps += depth - d0
    return [u], depth, None


def _walk_b(g, gtbox, sd, seen, u, W, H, depth):
    steps = 0
    while steps < 4096:
        nxt_u = -1
        step = 0
        branches = 0
        v = u - 1
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = -1
            elif d > 0:
                return [u], depth, depth + 1 + (d - 1)
        v = u + 1
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = 1
            elif d > 0:
                return [u], depth, depth + 1 + (d - 1)
        v = u - W
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = -W
            elif d > 0:
                return [u], depth, depth + 1 + (d - 1)
        v = u + W
        if g[v]:
            d = sd[v]
            if d == 0:
                branches += 1; nxt_u = v; step = W
            elif d > 0:
                return [u], depth, depth + 1 + (d - 1)
        if branches != 1:
            return ([u] if branches else []), depth, None
        depth += 1
        sd[nxt_u] = -(depth + 1)
        seen[nxt_u] = 1
        u = nxt_u
        steps += 1
        perp = W if step in (-1, 1) else 1
        pre = 0
        while pre < 3:
            v = u + step
            if not g[v]:
                break
            d = sd[v]
            if d > 0:
                return [u], depth, depth + 1 + (d - 1)
            if d < 0:
                break
            if g[u - perp] or g[u + perp]:
                break
            depth += 1
            sd[v] = -(depth + 1)
            seen[v] = 1
            u = v
            steps += 1
            pre += 1
        if pre == 3:
            d0 = depth
            u, depth, meet = _jump(g, gtbox, sd, seen, u, step, W, H, depth, -1)
            if meet is not None:
                return [u], depth, meet
            steps += depth - d0
    return [u], depth, None


def solve_corridor(rows, R, C, s_pos, e_pos):
    W = C + 2
    H = R + 2
    g = bytearray(H * W)
    cell = _CELL
    for ri, row in enumerate(rows):
        base = (ri + 1) * W + 1
        g[base:base + C] = row.translate(cell)
    gtbox = [None]
    sd = [0] * len(g)
    seen = bytearray(len(g))
    sd[s_pos] = 1
    sd[e_pos] = -1
    seen[s_pos] = 1
    seen[e_pos] = 1
    fa = [s_pos]
    fb = [e_pos]
    da = db = 0
    a_last = False
    while fa and fb:
        if len(fa) < len(fb) or (len(fa) == len(fb) and not a_last):
            if len(fa) == 1:
                fa, da, meet = _walk_a(g, gtbox, sd, seen, fa[0], W, H, da)
                if meet is not None:
                    return meet
                if not fa:
                    break
            nxt = []
            append = nxt.append
            da += 1
            mark = da + 1
            for u in fa:
                v = u - 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d < 0:
                        return da + (-d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d < 0:
                        return da + (-d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d < 0:
                        return da + (-d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d < 0:
                        return da + (-d - 1)
            fa = nxt
            a_last = False
        else:
            if len(fb) == 1:
                fb, db, meet = _walk_b(g, gtbox, sd, seen, fb[0], W, H, db)
                if meet is not None:
                    return meet
                if not fb:
                    break
            nxt = []
            append = nxt.append
            db += 1
            mark = -(db + 1)
            for u in fb:
                v = u - 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d > 0:
                        return db + (d - 1)
                v = u + 1
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d > 0:
                        return db + (d - 1)
                v = u - W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d > 0:
                        return db + (d - 1)
                v = u + W
                if g[v]:
                    d = sd[v]
                    if d == 0:
                        sd[v] = mark; seen[v] = 1; append(v)
                    elif d > 0:
                        return db + (d - 1)
            fb = nxt
            a_last = True
    return -1
