_TR = bytes.maketrans(b'#.SE', b'0111')


def _find_se(rows, R):
    sr = sc = er = ec = -1
    for r in range(R):
        row = rows[r]
        if sr < 0:
            c = row.find(b'S')
            if c >= 0:
                sr, sc = r, c
        if er < 0:
            c = row.find(b'E')
            if c >= 0:
                er, ec = r, c
        if sr >= 0 and er >= 0:
            break
    return sr, sc, er, ec


def _pack(rows, R, C, sr, sc, er, ec):
    w = (C + 3) & ~1
    hw = w // 2
    pad = b'0' * (w - C - 1)
    zr = b'0' * w
    parts = [zr]
    for r in range(R):
        parts.append(b'0' + rows[r].translate(_TR) + pad)
    parts.append(zr)
    be = []
    bo = []
    we = []
    wo = []
    for pr in range(R + 2):
        rb = parts[pr]
        if pr & 1:
            bo.append(rb[1::2])
            wo.append(rb[0::2])
        else:
            be.append(rb[0::2])
            we.append(rb[1::2])
    boards = [int(b''.join(be)[::-1], 2), int(b''.join(bo)[::-1], 2),
              int(b''.join(we)[::-1], 2), int(b''.join(wo)[::-1], 2)]
    spr = sr + 1
    spc = sc + 1
    epr = er + 1
    epc = ec + 1
    scol = (spr + spc) & 1
    ecol = (epr + epc) & 1
    return (boards, hw, scol, ecol, scol * 2 + (spr & 1), (spr // 2) * hw + spc // 2,
            ecol * 2 + (epr & 1), (epr // 2) * hw + epc // 2)


def _census_rows(rows, R, C):
    lo = 0
    hi = R
    step = R // 6
    if step < 1:
        step = 1
    if step % 2 == 0:
        step += 1
    cache = {}
    oc = 0
    bc = 0
    r = lo
    while r < hi:
        o = cache.get(r)
        if o is None:
            o = int(rows[r].translate(_TR), 2)
            cache[r] = o
        if r > 0:
            u = cache.get(r - 1)
            if u is None:
                u = int(rows[r - 1].translate(_TR), 2)
                cache[r - 1] = u
        else:
            u = 0
        if r + 1 < R:
            d = cache.get(r + 1)
            if d is None:
                d = int(rows[r + 1].translate(_TR), 2)
                cache[r + 1] = d
        else:
            d = 0
        l = o << 1
        rr = o >> 1
        bc += (o & ((u & d & (l | rr)) | (l & rr & (u | d)))).bit_count()
        bc += (o & (u ^ d) & (l ^ rr)).bit_count()
        oc += o.bit_count()
        r += step
    return oc > 0 and bc * 1000 <= oc * 120


def _full_bfs(board, w, si, ei):
    sb = 1 << si
    eb = 1 << ei
    avail = board ^ sb
    f = sb
    d = 0
    while f:
        if f & eb:
            return d
        f = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & avail
        avail ^= f
        d += 1
    return -1


def _bit_bfs(boards, hw, sc, ec, s_sub, s_idx, e_sub, e_idx, peel):
    sb = 1 << s_idx
    eb = 1 << e_idx
    visE = [0, 0, 0, 0]
    visE[e_sub] = eb
    avE = [boards[0], boards[1], boards[2], boards[3]]
    avE[e_sub] ^= eb
    if e_sub & 1:
        histE = [(0, eb)]
        fa = 0
        fb = eb
    else:
        histE = [(eb, 0)]
        fa = eb
        fb = 0
    cE = ec
    dE = 0
    while dE < 24:
        if cE == 0:
            na = (fa | (fa >> 1) | fb | (fb << hw)) & avE[2]
            nb = (fa | (fa >> hw) | fb | (fb << 1)) & avE[3]
            avE[2] ^= na
            avE[3] ^= nb
            visE[2] |= na
            visE[3] |= nb
            if sc == 1 and ((s_sub == 2 and na & sb) or (s_sub == 3 and nb & sb)):
                return dE + 1
            cE = 1
        else:
            na = (fa | (fa << 1) | fb | (fb << hw)) & avE[0]
            nb = (fa | (fa >> hw) | fb | (fb >> 1)) & avE[1]
            avE[0] ^= na
            avE[1] ^= nb
            visE[0] |= na
            visE[1] |= nb
            if sc == 0 and ((s_sub == 0 and na & sb) or (s_sub == 1 and nb & sb)):
                return dE + 1
            cE = 0
        if not (na or nb):
            return -1
        histE.append((na, nb))
        dE += 1
        fa = na
        fb = nb
        if na.bit_count() + nb.bit_count() > 16:
            break
    av0 = boards[0]
    av1 = boards[1]
    av2 = boards[2]
    av3 = boards[3]
    if s_sub == 0:
        av0 ^= sb
        fa = sb
        fb = 0
    elif s_sub == 1:
        av1 ^= sb
        fa = 0
        fb = sb
    elif s_sub == 2:
        av2 ^= sb
        fa = sb
        fb = 0
    else:
        av3 ^= sb
        fa = 0
        fb = sb
    cS = sc
    dS = 0
    streak = 0
    oc = boards[0].bit_count() + boards[1].bit_count() + boards[2].bit_count() + boards[3].bit_count() if peel else 0
    while fa or fb:
        if cS == 0:
            g1a = (fa | (fa >> 1) | fb | (fb << hw)) & av2
            g1b = (fa | (fa >> hw) | fb | (fb << 1)) & av3
            av2 ^= g1a
            av3 ^= g1b
            if not (g1a or g1b):
                break
            g2a = (g1a | (g1a << 1) | g1b | (g1b << hw)) & av0
            g2b = (g1a | (g1a >> hw) | g1b | (g1b >> 1)) & av1
            av0 ^= g2a
            av1 ^= g2b
            if not (g2a or g2b):
                dS += 2
                ha = g1a & visE[2]
                hb = g1b & visE[3]
                if ha or hb:
                    j = 0 if ec == 1 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 1 + j
                break
            g3a = (g2a | (g2a >> 1) | g2b | (g2b << hw)) & av2
            g3b = (g2a | (g2a >> hw) | g2b | (g2b << 1)) & av3
            av2 ^= g3a
            av3 ^= g3b
            if not (g3a or g3b):
                dS += 3
                ha = g1a & visE[2]
                hb = g1b & visE[3]
                if ha or hb:
                    j = 0 if ec == 1 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 2 + j
                ha = g2a & visE[0]
                hb = g2b & visE[1]
                if ha or hb:
                    j = 0 if ec == 0 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 1 + j
                break
            g4a = (g3a | (g3a << 1) | g3b | (g3b << hw)) & av0
            g4b = (g3a | (g3a >> hw) | g3b | (g3b >> 1)) & av1
            av0 ^= g4a
            av1 ^= g4b
        else:
            g1a = (fa | (fa << 1) | fb | (fb << hw)) & av0
            g1b = (fa | (fa >> hw) | fb | (fb >> 1)) & av1
            av0 ^= g1a
            av1 ^= g1b
            if not (g1a or g1b):
                break
            g2a = (g1a | (g1a >> 1) | g1b | (g1b << hw)) & av2
            g2b = (g1a | (g1a >> hw) | g1b | (g1b << 1)) & av3
            av2 ^= g2a
            av3 ^= g2b
            if not (g2a or g2b):
                dS += 2
                ha = g1a & visE[0]
                hb = g1b & visE[1]
                if ha or hb:
                    j = 0 if ec == 0 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 1 + j
                break
            g3a = (g2a | (g2a << 1) | g2b | (g2b << hw)) & av0
            g3b = (g2a | (g2a >> hw) | g2b | (g2b >> 1)) & av1
            av0 ^= g3a
            av1 ^= g3b
            if not (g3a or g3b):
                dS += 3
                ha = g1a & visE[0]
                hb = g1b & visE[1]
                if ha or hb:
                    j = 0 if ec == 0 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 2 + j
                ha = g2a & visE[2]
                hb = g2b & visE[3]
                if ha or hb:
                    j = 0 if ec == 1 else 1
                    while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                        j += 2
                    return dS - 1 + j
                break
            g4a = (g3a | (g3a >> 1) | g3b | (g3b << hw)) & av2
            g4b = (g3a | (g3a >> hw) | g3b | (g3b << 1)) & av3
            av2 ^= g4a
            av3 ^= g4b
        dS += 4
        h4a = g4a & visE[2 * cS]
        h4b = g4b & visE[2 * cS + 1]
        if h4a or h4b or not (g4a or g4b):
            ha = g1a & visE[2 - 2 * cS]
            hb = g1b & visE[3 - 2 * cS]
            if ha or hb:
                j = 0 if ec == 1 - cS else 1
                while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                    j += 2
                return dS - 3 + j
            ha = g2a & visE[2 * cS]
            hb = g2b & visE[2 * cS + 1]
            if ha or hb:
                j = 0 if ec == cS else 1
                while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                    j += 2
                return dS - 2 + j
            ha = g3a & visE[2 - 2 * cS]
            hb = g3b & visE[3 - 2 * cS]
            if ha or hb:
                j = 0 if ec == 1 - cS else 1
                while not ((ha & histE[j][0]) or (hb & histE[j][1])):
                    j += 2
                return dS - 1 + j
            if h4a or h4b:
                j = 0 if ec == cS else 1
                while not ((h4a & histE[j][0]) or (h4b & histE[j][1])):
                    j += 2
                return dS + j
            break
        fa = g4a
        fb = g4b
        if peel and dS >= 1200:
            if fa.bit_count() + fb.bit_count() <= 8:
                streak += 1
                if streak >= 8:
                    if (av0.bit_count() + av1.bit_count() + av2.bit_count() + av3.bit_count()) * 2 > oc:
                        return None
                    peel = False
            else:
                streak = 0
    return -1


def _tiny(rows, R, C):
    w = C + 2
    zr = b'0' * w
    parts = [zr]
    si = ei = -1
    for r in range(R):
        row = rows[r]
        if si < 0:
            c = row.find(b'S')
            if c >= 0:
                si = (r + 1) * w + c + 1
        if ei < 0:
            c = row.find(b'E')
            if c >= 0:
                ei = (r + 1) * w + c + 1
        parts.append(b'0' + row.translate(_TR) + b'0')
    parts.append(zr)
    board = int(b''.join(parts)[::-1], 2)
    return _full_bfs(board, w, si, ei)


def solve_batch(toks, sizes):
    ans = [0] * len(sizes)
    pending = []
    routed_cells = 0
    for idx, (R, C, s) in enumerate(sizes):
        rows = toks[s:s + R]
        if R * C < 900:
            ans[idx] = _tiny(rows, R, C)
            continue
        sr, sc, er, ec = _find_se(rows, R)
        man = abs(sr - er) + abs(sc - ec)
        if man > 12 and _census_rows(rows, R, C):
            pending.append((idx, rows, R, C, sr, sc, er, ec, False))
            routed_cells += R * C
        else:
            boards, hw, scol, ecol, s_sub, s_idx, e_sub, e_idx = _pack(rows, R, C, sr, sc, er, ec)
            r = _bit_bfs(boards, hw, scol, ecol, s_sub, s_idx, e_sub, e_idx, True)
            if r is None:
                pending.append((idx, rows, R, C, sr, sc, er, ec, True))
            else:
                ans[idx] = r
    corr = None
    for (idx, rows, R, C, sr, sc, er, ec, peeled) in pending:
        if peeled or routed_cells > 16000:
            if corr is None:
                import corridor as corr
            ans[idx] = corr.solve(rows, R, C, sr, sc, er, ec)
        else:
            boards, hw, scol, ecol, s_sub, s_idx, e_sub, e_idx = _pack(rows, R, C, sr, sc, er, ec)
            r = _bit_bfs(boards, hw, scol, ecol, s_sub, s_idx, e_sub, e_idx, True)
            if r is None:
                if corr is None:
                    import corridor as corr
                r = corr.solve(rows, R, C, sr, sc, er, ec)
            ans[idx] = r
    return ans
