from heapq import heappop, heappush

_TR = bytes.maketrans(b'#.SE', bytes((0, 1, 1, 1)))
_INF = 10 ** 9


def _scan(seg, p1, p2):
    wpos = seg.find(0)
    bad = wpos if wpos >= 0 else len(seg)
    spos = seg.find(2, 0, bad)
    if spos >= 0:
        bad = spos
    perp = bad
    for p in (p1, p2):
        a = p.find(1, 0, perp)
        if a >= 0:
            perp = a
        b = p.find(2, 0, perp)
        if b >= 0:
            perp = b
    if perp < bad:
        return perp + 1, 0, perp
    if seg[bad] == 2:
        return bad, 1, bad
    return bad, 2, bad


def _seen_endpoint(x, ld, sg, dist, bk, best):
    v = dist[x] * sg
    if v < 0:
        cand = ld + 1 + (-v - 1)
        if cand < best:
            best = cand
    elif v > ld + 2:
        dist[x] = sg * (ld + 2)
        b = bk[0][(ld + 1) & 255]
        if b is None:
            b = []
            bk[0][(ld + 1) & 255] = b
            heappush(bk[1], ld + 1)
        b.append(x)
    return best


def _jump(cur, cd, step, sg, dist, bk, g, W, best):
    find = g.find
    rfind = g.rfind
    if step == 1:
        row0 = (cur // W) * W
        a = cur + 1
        row_end = row0 + W
        wp = find(0, a, row_end)
        bad = wp - a if wp >= 0 else row_end - a
        sp = find(2, a, a + bad)
        if sp >= 0:
            bad = sp - a
        perp = bad
        up0 = a - W
        p1 = find(1, up0, up0 + perp)
        if p1 >= 0:
            perp = p1 - up0
        p2 = find(2, up0, up0 + perp)
        if p2 >= 0:
            perp = p2 - up0
        dn0 = a + W
        p1 = find(1, dn0, dn0 + perp)
        if p1 >= 0:
            perp = p1 - dn0
        p2 = find(2, dn0, dn0 + perp)
        if p2 >= 0:
            perp = p2 - dn0
        if perp < bad:
            k = perp + 1
            kind = 0
        elif g[a + bad] == 2:
            k = bad
            kind = 1
        else:
            k = bad
            kind = 2
        if k:
            g[a:a + k] = b'\x02' * k
            dist[a] = sg * (cd + 2)
            dist[a + k - 1] = sg * (cd + k + 1)
        last = cur + k
        x = a + bad
    elif step == -1:
        row0 = (cur // W) * W
        wp = rfind(0, row0, cur)
        bad = cur - 1 - wp if wp >= 0 else cur - row0
        sp = rfind(2, cur - bad, cur)
        if sp >= 0:
            bad = cur - 1 - sp
        perp = bad
        up1 = cur - W
        p1 = rfind(1, up1 - perp, up1)
        if p1 >= 0:
            perp = up1 - 1 - p1
        p2 = rfind(2, up1 - perp, up1)
        if p2 >= 0:
            perp = up1 - 1 - p2
        dn1 = cur + W
        p1 = rfind(1, dn1 - perp, dn1)
        if p1 >= 0:
            perp = dn1 - 1 - p1
        p2 = rfind(2, dn1 - perp, dn1)
        if p2 >= 0:
            perp = dn1 - 1 - p2
        if perp < bad:
            k = perp + 1
            kind = 0
        elif g[cur - 1 - bad] == 2:
            k = bad
            kind = 1
        else:
            k = bad
            kind = 2
        if k:
            g[cur - k:cur] = b'\x02' * k
            dist[cur - 1] = sg * (cd + 2)
            dist[cur - k] = sg * (cd + k + 1)
        last = cur - k
        x = cur - 1 - bad
    elif step == W:
        a = cur + W
        seg = g[a::W]
        k, kind, bad = _scan(seg, g[a - 1::W], g[a + 1::W])
        if k:
            g[a:a + k * W:W] = b'\x02' * k
            dist[a] = sg * (cd + 2)
            dist[a + (k - 1) * W] = sg * (cd + k + 1)
        last = cur + k * W
        x = cur + (bad + 1) * W
    else:
        a = cur - W
        seg = g[a::-W]
        k, kind, bad = _scan(seg, g[a - 1::-W], g[a + 1::-W])
        if k:
            g[cur - k * W:cur:W] = b'\x02' * k
            dist[cur - W] = sg * (cd + 2)
            dist[cur - k * W] = sg * (cd + k + 1)
        last = cur - k * W
        x = cur - (bad + 1) * W
    ld = cd + k
    if kind == 0:
        b = bk[0][ld & 255]
        if b is None:
            b = []
            bk[0][ld & 255] = b
            heappush(bk[1], ld)
        b.append(last)
    elif kind == 1:
        best = _seen_endpoint(x, ld, sg, dist, bk, best)
    return best


def solve(rows, R, C, sr, sc, er, ec):
    W = C + 2
    N = W * (R + 2)
    g = bytearray(N)
    dist = [0] * N
    s = (sr + 1) * W + sc + 1
    e = (er + 1) * W + ec + 1
    for r in range(R):
        base = (r + 1) * W + 1
        g[base:base + C] = rows[r].translate(_TR)
    dist[s] = 1
    dist[e] = -1
    g[s] = 2
    g[e] = 2
    bS = [[None] * 256, [0]]
    bE = [[None] * 256, [0]]
    bS[0][0] = [s]
    bE[0][0] = [e]
    best = _INF
    hp = heappush
    hpop = heappop
    while True:
        topS = bS[1][0] if bS[1] else _INF
        topE = bE[1][0] if bE[1] else _INF
        if topS == _INF or topE == _INF:
            return best if best < _INF else -1
        if topS + topE >= best:
            return best
        if topS <= topE:
            p = hpop(bS[1])
            sg = 1
            bk = bS
        else:
            p = hpop(bE[1])
            sg = -1
            bk = bE
        bk0 = bk[0]
        bkh = bk[1]
        cells = bk0[p & 255]
        bk0[p & 255] = None
        nd = p + 1
        enc = sg * (nd + 1)
        penc = sg * (p + 1)
        for x in cells:
            if dist[x] != penc:
                continue
            cnt = 0
            step = 0
            u1 = u2 = u3 = u4 = -1
            nb = x - 1
            gv = g[nb]
            if gv == 1:
                cnt = 1
                step = -1
                u1 = nb
            elif gv == 2:
                v = dist[nb] * sg
                if v < 0:
                    cand = nd + (-v - 1)
                    if cand < best:
                        best = cand
                elif v > nd + 1:
                    dist[nb] = enc
                    b = bk0[nd & 255]
                    if b is None:
                        b = []
                        bk0[nd & 255] = b
                        hp(bkh, nd)
                    b.append(nb)
            nb = x + 1
            gv = g[nb]
            if gv == 1:
                cnt += 1
                step = 1
                if u1 < 0:
                    u1 = nb
                elif u2 < 0:
                    u2 = nb
                elif u3 < 0:
                    u3 = nb
                else:
                    u4 = nb
            elif gv == 2:
                v = dist[nb] * sg
                if v < 0:
                    cand = nd + (-v - 1)
                    if cand < best:
                        best = cand
                elif v > nd + 1:
                    dist[nb] = enc
                    b = bk0[nd & 255]
                    if b is None:
                        b = []
                        bk0[nd & 255] = b
                        hp(bkh, nd)
                    b.append(nb)
            nb = x - W
            gv = g[nb]
            if gv == 1:
                cnt += 1
                step = -W
                if u1 < 0:
                    u1 = nb
                elif u2 < 0:
                    u2 = nb
                elif u3 < 0:
                    u3 = nb
                else:
                    u4 = nb
            elif gv == 2:
                v = dist[nb] * sg
                if v < 0:
                    cand = nd + (-v - 1)
                    if cand < best:
                        best = cand
                elif v > nd + 1:
                    dist[nb] = enc
                    b = bk0[nd & 255]
                    if b is None:
                        b = []
                        bk0[nd & 255] = b
                        hp(bkh, nd)
                    b.append(nb)
            nb = x + W
            gv = g[nb]
            if gv == 1:
                cnt += 1
                step = W
                if u1 < 0:
                    u1 = nb
                elif u2 < 0:
                    u2 = nb
                elif u3 < 0:
                    u3 = nb
                else:
                    u4 = nb
            elif gv == 2:
                v = dist[nb] * sg
                if v < 0:
                    cand = nd + (-v - 1)
                    if cand < best:
                        best = cand
                elif v > nd + 1:
                    dist[nb] = enc
                    b = bk0[nd & 255]
                    if b is None:
                        b = []
                        bk0[nd & 255] = b
                        hp(bkh, nd)
                    b.append(nb)
            if cnt == 1:
                best = _jump(x, p, step, sg, dist, bk, g, W, best)
            elif cnt > 1:
                b = bk0[nd & 255]
                if b is None:
                    b = []
                    bk0[nd & 255] = b
                    hp(bkh, nd)
                g[u1] = 2
                dist[u1] = enc
                b.append(u1)
                g[u2] = 2
                dist[u2] = enc
                b.append(u2)
                if u3 >= 0:
                    g[u3] = 2
                    dist[u3] = enc
                    b.append(u3)
                if u4 >= 0:
                    g[u4] = 2
                    dist[u4] = enc
                    b.append(u4)
