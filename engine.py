"""64-Maze Blitz engine v7: exact-width bipartite bit BFS + corridor.

Each maze is packed at its exact even width into a full-board int,
then SWAR-compacted into two half-size bitboards (black/white cells)
so a BFS layer costs a handful of big-int ops on ints half the usual
size, four layers per iteration.  A sampled SWAR degree census
routes path-like mazes (serpentines, spirals, perfect mazes) to a
bidirectional corridor walk with straight-run jumps, and a bit
frontier that stays thin past 320 layers peels to the corridor
engine as well.  When E sits in a pocket the bit search opens from
the E side for a few layers so the E frontier can die early.  Tiny
mazes and short S-E distances take an exact-width full-board bit
BFS.
"""
_T = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))
_FULL = (1 << 16384) - 1
_S1 = _FULL // 3
_S2 = _FULL // 5
_S3 = _FULL // 17
_S4 = _FULL // 257
_S5 = _FULL // 65537
_S6 = _FULL // 4294967297
_K0 = ((1 << 64) - 1) * (_FULL // ((1 << 128) - 1))
_K1 = ((1 << 128) - 1) * (_FULL // ((1 << 256) - 1))
_K2 = ((1 << 256) - 1) * (_FULL // ((1 << 512) - 1))
_K3 = ((1 << 512) - 1) * (_FULL // ((1 << 1024) - 1))
_K4 = ((1 << 1024) - 1) * (_FULL // ((1 << 2048) - 1))
_K5 = ((1 << 2048) - 1) * (_FULL // ((1 << 4096) - 1))
_K6 = ((1 << 4096) - 1) * (_FULL // ((1 << 8192) - 1))
_K7 = ((1 << 8192) - 1) * (_FULL // ((1 << 16384) - 1))
_black_cache = {}
_hm_cache = {}
_census_cache = {}
_solve_corridor = None


def _compact14(x):
    x = (x | (x >> 1)) & _S1
    x = (x | (x >> 1)) & _S2
    x = (x | (x >> 2)) & _S3
    x = (x | (x >> 4)) & _S4
    x = (x | (x >> 8)) & _S5
    x = (x | (x >> 16)) & _S6
    x = (x | (x >> 32)) & _K0
    x = (x | (x >> 64)) & _K1
    x = (x | (x >> 128)) & _K2
    x = (x | (x >> 256)) & _K3
    x = (x | (x >> 512)) & _K4
    x = (x | (x >> 1024)) & _K5
    x = (x | (x >> 2048)) & _K6
    x = (x | (x >> 4096)) & _K7
    return x


def _compact13(x):
    x = (x | (x >> 1)) & _S1
    x = (x | (x >> 1)) & _S2
    x = (x | (x >> 2)) & _S3
    x = (x | (x >> 4)) & _S4
    x = (x | (x >> 8)) & _S5
    x = (x | (x >> 16)) & _S6
    x = (x | (x >> 32)) & _K0
    x = (x | (x >> 64)) & _K1
    x = (x | (x >> 128)) & _K2
    x = (x | (x >> 256)) & _K3
    x = (x | (x >> 512)) & _K4
    x = (x | (x >> 1024)) & _K5
    x = (x | (x >> 2048)) & _K6
    return x


def _compact12(x):
    x = (x | (x >> 1)) & _S1
    x = (x | (x >> 1)) & _S2
    x = (x | (x >> 2)) & _S3
    x = (x | (x >> 4)) & _S4
    x = (x | (x >> 8)) & _S5
    x = (x | (x >> 16)) & _S6
    x = (x | (x >> 32)) & _K0
    x = (x | (x >> 64)) & _K1
    x = (x | (x >> 128)) & _K2
    x = (x | (x >> 256)) & _K3
    x = (x | (x >> 512)) & _K4
    x = (x | (x >> 1024)) & _K5
    return x


def _black(w, nrows):
    # Cached by width only, built to the maximum board height the
    # 16384-bit frame allows: mask bits above a shorter board are
    # never touched, and oversized masks do not slow the ops.
    b = _black_cache.get(w)
    if b is None:
        pe = ((1 << w) - 1) // 3
        b = pe | (pe << (w + 1))
        shift = 2 * w
        while shift < 16384:
            b |= b << shift
            shift <<= 1
        _black_cache[w] = b
    return b


def _masks(w2, nrows):
    hm = _hm_cache.get(w2)
    if hm is None:
        top = 16384 // w2 * w2
        full = (1 << top) - 1
        c0 = 1
        shift = w2
        while shift < top:
            c0 |= c0 << shift
            shift <<= 1
        cl = c0 << (w2 - 1)
        me = (1 << w2) - 1
        shift = 2 * w2
        while shift < top:
            me |= me << shift
            shift <<= 1
        mo = full ^ me
        hm = (me & ~c0, mo & ~cl, me & ~cl, mo & ~c0)
        _hm_cache[w2] = hm
    return hm


def _solve_small(rows, R, C):
    w = C + 2
    joined = b"00".join(rows)
    border = b"0" * w
    bits = b"".join((border, b"0", joined, b"0", border))
    F = int(bits.translate(_T)[::-1], 2)
    so = joined.find(b"S"); eo = joined.find(b"E")
    s_bit = 1 << ((so // w + 1) * w + so % w + 1)
    e_bit = 1 << ((eo // w + 1) * w + eo % w + 1)
    avail = F & ~s_bit
    f = s_bit
    d = 0
    while f:
        if f & e_bit:
            return d
        nxt = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & avail
        avail ^= nxt
        d += 1
        f = nxt
    return -1


def _solve_full(F, w, sr, sc, er, ec):
    """Exact-width full-board bit BFS for short S-E distances: skips
    compaction, census, and masks when the layer count is small."""
    s_bit = 1 << (sr * w + sc)
    e_bit = 1 << (er * w + ec)
    avail = F & ~s_bit
    f = s_bit
    d = 0
    while f:
        if f & e_bit:
            return d
        nxt = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & avail
        avail ^= nxt
        d += 1
        f = nxt
    return -1


def _solve_bip(B, Wb, sr, sc, er, ec, w2, hm, e_deg):
    ME0, MO63, ME63, MO0 = hm
    s_bit = 1 << (sr * w2 + sc // 2)
    e_bit = 1 << (er * w2 + ec // 2)
    sb = (sr + sc) & 1
    eb = (er + ec) & 1
    open_ = (B, Wb)
    avail_s = [B, Wb]
    avail_e = [B, Wb]
    vis_e = [0, 0]
    avail_s[sb] = open_[sb] & ~s_bit
    avail_e[eb] = open_[eb] & ~e_bit
    vis_e[eb] = e_bit
    hist_e = [[], []]
    hist_e[eb].append(e_bit)
    fs, fe = s_bit, e_bit
    bs, be = sb, eb
    ds = de = 0
    # E-side opening only when E sits in a pocket (degree <= 1): the
    # E frontier then dies within a few layers and settles
    # unreachable mazes without exploring the whole S component.
    # S stays at layer 0 during the opening, so a meet means the E
    # frontier reached S itself.
    opened = False
    if e_deg <= 1:
        opened = True
        for _ in range(24):
            ob = be ^ 1
            if be == 0:
                nxt = (fe | ((fe & ME0) >> 1) | ((fe & MO63) << 1) | (fe >> w2) | (fe << w2)) & avail_e[ob]
            else:
                nxt = (fe | ((fe & ME63) << 1) | ((fe & MO0) >> 1) | (fe >> w2) | (fe << w2)) & avail_e[ob]
            de += 1
            if nxt & s_bit and ob == sb:
                return de
            if not nxt:
                return -1
            avail_e[ob] ^= nxt
            vis_e[ob] |= nxt
            hist_e[ob].append(nxt)
            fe, be = nxt, ob
            if nxt.bit_count() > 16:
                break
    # Unidirectional finish from the S side, four layers per iteration.
    # When the opening ran, meets against E-visited layers count too;
    # otherwise the finish checks only the E bit (zero overhead).  A
    # frontier still thin at 320 layers peels to the corridor engine
    # (signalled by returning None).
    avail = avail_s[bs]
    open_ob = open_[bs ^ 1]
    e_on_bs = eb == bs
    f = fs
    d = ds
    if not opened:
        if bs == 0:
            while f:
                mid = (f | ((f & ME0) >> 1) | ((f & MO63) << 1) | (f >> w2) | (f << w2)) & open_ob
                if not e_on_bs and (mid & e_bit):
                    return d + 1
                nxt = (mid | ((mid & ME63) << 1) | ((mid & MO0) >> 1) | (mid >> w2) | (mid << w2)) & avail
                d += 2
                if e_on_bs and (nxt & e_bit):
                    return d
                avail ^= nxt
                f = nxt
                if not f:
                    break
                mid = (f | ((f & ME0) >> 1) | ((f & MO63) << 1) | (f >> w2) | (f << w2)) & open_ob
                if not e_on_bs and (mid & e_bit):
                    return d + 1
                nxt = (mid | ((mid & ME63) << 1) | ((mid & MO0) >> 1) | (mid >> w2) | (mid << w2)) & avail
                d += 2
                if e_on_bs and (nxt & e_bit):
                    return d
                avail ^= nxt
                f = nxt
                if d >= 320 and f and f.bit_count() <= 24:
                    return None
        else:
            while f:
                mid = (f | ((f & ME63) << 1) | ((f & MO0) >> 1) | (f >> w2) | (f << w2)) & open_ob
                if not e_on_bs and (mid & e_bit):
                    return d + 1
                nxt = (mid | ((mid & ME0) >> 1) | ((mid & MO63) << 1) | (mid >> w2) | (mid << w2)) & avail
                d += 2
                if e_on_bs and (nxt & e_bit):
                    return d
                avail ^= nxt
                f = nxt
                if not f:
                    break
                mid = (f | ((f & ME63) << 1) | ((f & MO0) >> 1) | (f >> w2) | (f << w2)) & open_ob
                if not e_on_bs and (mid & e_bit):
                    return d + 1
                nxt = (mid | ((mid & ME0) >> 1) | ((mid & MO63) << 1) | (mid >> w2) | (mid << w2)) & avail
                d += 2
                if e_on_bs and (nxt & e_bit):
                    return d
                avail ^= nxt
                f = nxt
                if d >= 320 and f and f.bit_count() <= 24:
                    return None
        return -1
    vis_e_bs = vis_e[bs]
    vis_e_ob = vis_e[bs ^ 1]
    hist_e_bs = hist_e[bs]
    hist_e_ob = hist_e[bs ^ 1]
    base_bs = 0 if e_on_bs else 1
    base_ob = 1 - base_bs
    if bs == 0:
        while f:
            mid = (f | ((f & ME0) >> 1) | ((f & MO63) << 1) | (f >> w2) | (f << w2)) & open_ob
            if mid & vis_e_ob:
                for i, layer in enumerate(hist_e_ob):
                    if mid & layer:
                        return d + 1 + 2 * i + base_ob
            nxt = (mid | ((mid & ME63) << 1) | ((mid & MO0) >> 1) | (mid >> w2) | (mid << w2)) & avail
            d += 2
            if nxt & vis_e_bs:
                for i, layer in enumerate(hist_e_bs):
                    if nxt & layer:
                        return d + 2 * i + base_bs
            avail ^= nxt
            f = nxt
            if not f:
                break
            mid = (f | ((f & ME0) >> 1) | ((f & MO63) << 1) | (f >> w2) | (f << w2)) & open_ob
            if mid & vis_e_ob:
                for i, layer in enumerate(hist_e_ob):
                    if mid & layer:
                        return d + 1 + 2 * i + base_ob
            nxt = (mid | ((mid & ME63) << 1) | ((mid & MO0) >> 1) | (mid >> w2) | (mid << w2)) & avail
            d += 2
            if nxt & vis_e_bs:
                for i, layer in enumerate(hist_e_bs):
                    if nxt & layer:
                        return d + 2 * i + base_bs
            avail ^= nxt
            f = nxt
            if d >= 320 and f and f.bit_count() <= 24:
                return None
    else:
        while f:
            mid = (f | ((f & ME63) << 1) | ((f & MO0) >> 1) | (f >> w2) | (f << w2)) & open_ob
            if mid & vis_e_ob:
                for i, layer in enumerate(hist_e_ob):
                    if mid & layer:
                        return d + 1 + 2 * i + base_ob
            nxt = (mid | ((mid & ME0) >> 1) | ((mid & MO63) << 1) | (mid >> w2) | (mid << w2)) & avail
            d += 2
            if nxt & vis_e_bs:
                for i, layer in enumerate(hist_e_bs):
                    if nxt & layer:
                        return d + 2 * i + base_bs
            avail ^= nxt
            f = nxt
            if not f:
                break
            mid = (f | ((f & ME63) << 1) | ((f & MO0) >> 1) | (f >> w2) | (f << w2)) & open_ob
            if mid & vis_e_ob:
                for i, layer in enumerate(hist_e_ob):
                    if mid & layer:
                        return d + 1 + 2 * i + base_ob
            nxt = (mid | ((mid & ME0) >> 1) | ((mid & MO63) << 1) | (mid >> w2) | (mid << w2)) & avail
            d += 2
            if nxt & vis_e_bs:
                for i, layer in enumerate(hist_e_bs):
                    if nxt & layer:
                        return d + 2 * i + base_bs
            avail ^= nxt
            f = nxt
            if d >= 320 and f and f.bit_count() <= 24:
                return None
    return -1


def solve_batch(data, toks=None):
    global _solve_corridor
    if toks is None:
        toks = data.split()
    total = int(toks[0])
    idx = 1
    recs = []
    for _ in range(total):
        R = int(toks[idx]); C = int(toks[idx + 1]); idx += 2
        rows = toks[idx:idx + R]; idx += R
        if R * C < 900:
            recs.append([_solve_small(rows, R, C)])
            continue
        w = (C + 3) & ~1
        w2 = w // 2
        nrows = R + 2
        joined = (b"0" * (w - C)).join(rows)
        border = b"0" * w
        bits = b"".join((border, b"0", joined, b"0" * (w - 1 - C), border))
        F = int(bits.translate(_T)[::-1], 2)
        so = joined.find(b"S"); eo = joined.find(b"E")
        sr, sc = so // w + 1, so % w + 1
        er, ec = eo // w + 1, eo % w + 1
        if abs(sr - er) + abs(sc - ec) <= 12:
            # Short S-E distance: full-board BFS beats compaction.
            recs.append([_solve_full(F, w, sr, sc, er, ec)])
            continue
        # Degree census on the middle rows: branch cells (degree >= 3)
        # vs open cells decide corridor routing; the corridor/bushy
        # gap is wide, so a sampled fraction routes safely at half
        # cost.
        if nrows >= 16:
            cw = _census_cache.get((nrows, w))
            if cw is None:
                r1 = nrows // 4
                cw = (r1 * w, (1 << ((nrows - 2 * r1) * w)) - 1)
                _census_cache[(nrows, w)] = cw
            sub = (F >> cw[0]) & cw[1]
        else:
            sub = F
        n1 = sub & (sub >> 1); n2 = sub & (sub << 1); n3 = sub & (sub >> w); n4 = sub & (sub << w)
        br = (((n1 & n2) & (n3 | n4)) | ((n3 & n4) & (n1 | n2))).bit_count()
        op = sub.bit_count()
        r0, c0 = er - 1, ec - 1
        e_deg = 0
        if r0 > 0 and rows[r0 - 1][c0] != 35:
            e_deg += 1
        if r0 + 1 < R and rows[r0 + 1][c0] != 35:
            e_deg += 1
        if c0 > 0 and rows[r0][c0 - 1] != 35:
            e_deg += 1
        if c0 + 1 < C and rows[r0][c0 + 1] != 35:
            e_deg += 1
        r0, c0 = sr - 1, sc - 1
        s_deg = 0
        if r0 > 0 and rows[r0 - 1][c0] != 35:
            s_deg += 1
        if r0 + 1 < R and rows[r0 + 1][c0] != 35:
            s_deg += 1
        if c0 > 0 and rows[r0][c0 - 1] != 35:
            s_deg += 1
        if c0 + 1 < C and rows[r0][c0 + 1] != 35:
            s_deg += 1
        nbits = nrows * w
        compact = _compact12 if nbits <= 4096 else (_compact13 if nbits <= 8192 else _compact14)
        recs.append([F, w, nrows, w2, compact, sr, sc, er, ec, R, C, rows, br, op, e_deg, s_deg])
    corridor = []
    for r in recs:
        if len(r) == 1:
            continue
        le2 = r[13] - r[12]
        # Path-like mazes (at least 86% of open cells have degree <= 2:
        # serpentines, spirals, perfect mazes) go to the corridor
        # engine; the bit engine handles the rest.
        if le2 * 100 >= 86 * r[13]:
            corridor.append(r)
    corr_ids = set()
    # Importing the corridor engine costs a module compile; only pay
    # it when the routed mazes are big enough to earn it back.
    if corridor and sum(r[9] * r[10] for r in corridor) > 16000:
        corr_ids = set(id(r) for r in corridor)
    out = []
    for r in recs:
        if len(r) == 1:
            out.append(r[0])
            continue
        F, w, nrows, w2, compact = r[0], r[1], r[2], r[3], r[4]
        sr, sc, er, ec, R, C, rows, e_deg, s_deg = r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[14], r[15]
        if e_deg == 0 or s_deg == 0:
            out.append(-1)
        elif id(r) in corr_ids:
            if _solve_corridor is None:
                from corridor import solve_corridor as _sc
                _solve_corridor = _sc
            Wg = C + 2
            out.append(_solve_corridor(rows, R, C, sr * Wg + sc, er * Wg + ec))
        else:
            black = _black(w, nrows)
            B = compact(F & black)
            Wb = compact(F & ~black)
            ans = _solve_bip(B, Wb, sr, sc, er, ec, w2, _masks(w2, nrows), e_deg)
            if ans is None:
                # Peel: the bit frontier stayed thin past 320 layers,
                # so the maze is path-like despite the census; the
                # corridor engine finishes it faster.
                if _solve_corridor is None:
                    from corridor import solve_corridor as _sc
                    _solve_corridor = _sc
                Wg = C + 2
                ans = _solve_corridor(rows, R, C, sr * Wg + sc, er * Wg + ec)
            out.append(ans)
    return ("\n".join(map(str, out)) + "\n").encode()
