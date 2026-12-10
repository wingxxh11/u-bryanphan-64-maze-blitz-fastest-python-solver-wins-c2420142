import os
import sys

_TR = bytes.maketrans(b'#.SE', b'0111')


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


def main():
    out_path = None
    data = None
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    for nm in names:
        if nm.endswith('.in'):
            with open('/input/' + nm, 'rb') as fh:
                data = fh.read()
            out_path = '/output/' + nm[:-3] + '.out'
            break
    if data is None:
        data = sys.stdin.buffer.read()
    toks = data.split()
    if not toks:
        if out_path:
            with open(out_path, 'wb'):
                pass
        os._exit(0)
    T = int(toks[0])
    sizes = []
    i = 1
    all_tiny = True
    for _ in range(T):
        R = int(toks[i])
        C = int(toks[i + 1])
        sizes.append((R, C, i + 2))
        if R * C >= 900:
            all_tiny = False
        i += 2 + R
    if all_tiny:
        ans = [_tiny(toks[s:s + R], R, C) for (R, C, s) in sizes]
    else:
        from engine import solve_batch
        ans = solve_batch(toks, sizes)
    text = '\n'.join(map(str, ans)) + '\n'
    if out_path:
        with open(out_path, 'w') as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)
        sys.stdout.flush()
    os._exit(0)


main()
