"""64-Maze Blitz solver: bipartite half-board bit BFS + corridor engine.

Each maze is packed into two half-size bitboards (the black and
white cells of the chessboard coloring) by SWAR compaction of the
full board.  When E sits in a pocket the search opens
bidirectionally for a few layers so the E frontier can die early;
otherwise it runs as a unidirectional two-layer-per-iteration bit
BFS.  Path-like mazes, detected by a SWAR degree census, route to
a per-cell corridor engine (corridor.py, imported only when a
test contains such mazes).
"""
import os
import sys

_T = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))
_FULL = (1 << 16384) - 1

def _rep(pat, period):
    return pat * (_FULL // ((1 << period) - 1))

_S1 = _rep(0x5555555555555555, 64)
_S2 = _rep(0x3333333333333333, 64)
_S3 = _rep(0x0F0F0F0F0F0F0F0F, 64)
_S4 = _rep(0x00FF00FF00FF00FF, 64)
_S5 = _rep(0x0000FFFF0000FFFF, 64)
_S6 = _rep(0x00000000FFFFFFFF, 64)
_K0 = _rep((1 << 64) - 1, 128)
_K1 = _rep((1 << 128) - 1, 256)
_K2 = _rep((1 << 256) - 1, 512)
_K3 = _rep((1 << 512) - 1, 1024)
_K4 = _rep((1 << 1024) - 1, 2048)
_K5 = _rep((1 << 2048) - 1, 4096)
_K6 = _rep((1 << 4096) - 1, 8192)
_K7 = _rep((1 << 8192) - 1, 16384)

def _compact128(x):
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

def _compact128s(x):
    # Short boards (<= 64 rows): the last compaction stage is the
    # identity once the content fits in the low 4096 bits.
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

def _compact64(x):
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

def _black_mask(w):
    pe = ((1 << w) - 1) // 3
    return _rep(pe, 2 * w) | (_rep(pe << 1, 2 * w) << w)

_BLACK64 = _black_mask(64)
_BLACK128 = _black_mask(128)

def _hmasks(w2):
    me = _rep((1 << w2) - 1, 2 * w2)
    mo = _FULL ^ me
    c0 = _rep(1, w2)
    cl = _rep(1 << (w2 - 1), w2)
    return (me & ~c0, mo & ~cl, me & ~cl, mo & ~c0)

_H32 = _hmasks(32)
_H64 = _hmasks(64)

def solve_small(rows, R, C):
    # Exact-width full-board bit BFS for tiny mazes: no compaction,
    # no census, one int conversion and a lean layer loop.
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

def parse(data):
    toks = data.split()
    total = int(toks[0])
    idx = 1
    recs = []
    for _ in range(total):
        R = int(toks[idx]); C = int(toks[idx + 1]); idx += 2
        rows = toks[idx:idx + R]; idx += R
        if R * C < 900:
            recs.append([solve_small(rows, R, C)])
            continue
        if C <= 62:
            w = 64; black = _BLACK64; compact = _compact64; w2 = 32; hm = _H32
        else:
            w = 128; black = _BLACK128; w2 = 64; hm = _H64
            compact = _compact128s if R <= 62 else _compact128
        joined = (b"0" * (w - C)).join(rows)
        border = b"0" * w
        bits = b"".join((border, b"0", joined, b"0" * (w - 1 - C), border))
        F = int(bits.translate(_T)[::-1], 2)
        so = joined.find(b"S"); eo = joined.find(b"E")
        sr, sc = so // w + 1, so % w + 1
        er, ec = eo // w + 1, eo % w + 1
        # Degree census on the middle rows: the corridor/bushy gap
        # is wide, so a sampled fraction routes safely at half cost.
        H = R + 2
        if H >= 16:
            r1 = H // 4
            sub = (F >> (r1 * w)) & ((1 << ((H - 2 * r1) * w)) - 1)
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
        recs.append([F, w, black, compact, w2, hm, sr, sc, er, ec, R, C, rows, br, op, e_deg, s_deg])
    return recs

def solve_bip(B, Wb, sr, sc, er, ec, w2, hm, e_deg):
    ME0, MO63, ME63, MO0 = hm
    s_bit = 1 << (sr * w2 + sc // 2)
    e_bit = 1 << (er * w2 + ec // 2)
    sb = (sr + sc) & 1
    eb = (er + ec) & 1
    open_ = (B, Wb)
    avail_s = [B, Wb]
    avail_e = [B, Wb]
    vis_s = [0, 0]
    vis_e = [0, 0]
    avail_s[sb] = open_[sb] & ~s_bit
    avail_e[eb] = open_[eb] & ~e_bit
    vis_s[sb] = s_bit
    vis_e[eb] = e_bit
    hist_s = [[], []]
    hist_e = [[], []]
    hist_s[sb].append(s_bit)
    hist_e[eb].append(e_bit)
    fs, fe = s_bit, e_bit
    bs, be = sb, eb
    ds = de = 0
    cs = ce = 1
    # Bidirectional opening only when E sits in a pocket (degree <= 1):
    # the E frontier then dies within a couple of layers and settles
    # unreachable mazes without exploring the whole S component.
    for _ in range(8 if e_deg <= 1 else 0):
        if cs <= ce:
            ob = bs ^ 1
            if bs == 0:
                nxt = (fs | ((fs & ME0) >> 1) | ((fs & MO63) << 1) | (fs >> w2) | (fs << w2)) & avail_s[ob]
            else:
                nxt = (fs | ((fs & ME63) << 1) | ((fs & MO0) >> 1) | (fs >> w2) | (fs << w2)) & avail_s[ob]
            ds += 1
            if nxt & vis_e[ob]:
                base = 0 if ob == eb else 1
                for i, layer in enumerate(hist_e[ob]):
                    if nxt & layer:
                        return ds + 2 * i + base
            if not nxt:
                return -1
            avail_s[ob] ^= nxt
            vis_s[ob] |= nxt
            hist_s[ob].append(nxt)
            fs, bs = nxt, ob
            cs = nxt.bit_count()
        else:
            ob = be ^ 1
            if be == 0:
                nxt = (fe | ((fe & ME0) >> 1) | ((fe & MO63) << 1) | (fe >> w2) | (fe << w2)) & avail_e[ob]
            else:
                nxt = (fe | ((fe & ME63) << 1) | ((fe & MO0) >> 1) | (fe >> w2) | (fe << w2)) & avail_e[ob]
            de += 1
            if nxt & vis_s[ob]:
                base = 0 if ob == sb else 1
                for i, layer in enumerate(hist_s[ob]):
                    if nxt & layer:
                        return de + 2 * i + base
            if not nxt:
                return -1
            avail_e[ob] ^= nxt
            vis_e[ob] |= nxt
            hist_e[ob].append(nxt)
            fe, be = nxt, ob
            ce = nxt.bit_count()
    # Unidirectional finish from the S side, two layers per iteration.
    avail = avail_s[bs]
    open_ob = open_[bs ^ 1]
    e_on_bs = eb == bs
    f = fs
    d = ds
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
    return -1

def solve_batch(data):
    recs = parse(data)
    corridor = []
    for r in recs:
        if len(r) == 1:
            continue
        le2 = r[14] - r[13]
        # Path-like mazes (at least 86% of sampled open cells have
        # degree <= 2: serpentines, spirals, perfect mazes) go to
        # the corridor engine; the bit engine handles the rest.
        if le2 * 100 >= 86 * r[14]:
            corridor.append(r)
    solve_corridor = None
    # Importing the corridor engine costs a module compile; only pay
    # it when the routed mazes are big enough to earn it back.
    if corridor and sum(r[10] * r[11] for r in corridor) > 16000:
        try:
            from corridor import solve_corridor
        except Exception:
            solve_corridor = None
    corr_ids = set(id(r) for r in corridor) if solve_corridor else set()
    out = []
    append = out.append
    bip = solve_bip
    for r in recs:
        if len(r) == 1:
            append(r[0])
            continue
        F, w, black, compact, w2, hm = r[0], r[1], r[2], r[3], r[4], r[5]
        sr, sc, er, ec, R, C, rows, br, op, e_deg, s_deg = r[6], r[7], r[8], r[9], r[10], r[11], r[12], r[13], r[14], r[15], r[16]
        if e_deg == 0 or s_deg == 0:
            append(-1)
        elif id(r) in corr_ids:
            Wg = C + 2
            append(solve_corridor(rows, R, C, sr * Wg + sc, er * Wg + ec))
        else:
            B = compact(F & black)
            Wb = compact(F & ~black)
            append(bip(B, Wb, sr, sc, er, ec, w2, hm, e_deg))
    return ("\n".join(map(str, out)) + "\n").encode()

def main():
    if os.path.isdir("/input"):
        names = sorted(n for n in os.listdir("/input") if os.path.isfile(os.path.join("/input", n)))
        if names:
            with open(os.path.join("/input", names[0]), "rb") as fh:
                data = fh.read()
            os.makedirs("/output", exist_ok=True)
            out_name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
            fd = os.open(os.path.join("/output", out_name), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
            os.write(fd, solve_batch(data))
            os.close(fd)
            os._exit(0)
    data = sys.stdin.buffer.read()
    os.write(1, solve_batch(data))
    os._exit(0)

if __name__ == "__main__":
    main()
