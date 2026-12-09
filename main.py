import os
import sys

_T = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))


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


def _solve(data):
    toks = data.split()
    total = int(toks[0])
    idx = 1
    big = False
    for _ in range(total):
        R = int(toks[idx]); C = int(toks[idx + 1]); idx += 2 + R
        if R * C >= 900:
            big = True
            break
    if not big:
        # Every maze is tiny: skip the engine compile entirely.
        idx = 1
        out = []
        for _ in range(total):
            R = int(toks[idx]); C = int(toks[idx + 1]); idx += 2
            rows = toks[idx:idx + R]; idx += R
            out.append(_solve_small(rows, R, C))
        return ("\n".join(map(str, out)) + "\n").encode()
    from engine import solve_batch
    return solve_batch(data, toks)


def main():
    if os.path.isdir("/input"):
        names = sorted(n for n in os.listdir("/input") if os.path.isfile(os.path.join("/input", n)))
        if names:
            fd = os.open(os.path.join("/input", names[0]), os.O_RDONLY)
            chunks = []
            while True:
                chunk = os.read(fd, 65536)
                if not chunk:
                    break
                chunks.append(chunk)
            os.close(fd)
            data = b"".join(chunks)
            out = _solve(data)
            os.makedirs("/output", exist_ok=True)
            out_name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
            fd = os.open(os.path.join("/output", out_name), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
            os.write(fd, out)
            os.close(fd)
            os._exit(0)
    data = sys.stdin.buffer.read()
    os.write(1, _solve(data))
    os._exit(0)


if __name__ == "__main__":
    main()
