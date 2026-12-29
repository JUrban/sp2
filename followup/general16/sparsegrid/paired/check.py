"""Matrix bound on the four-step Hamming grid. Standard Python, unbounded integers."""

from collections import Counter
from functools import reduce
from math import lcm
from operator import xor

FULL = 65535
WT = int.bit_count
TARGET = 1 << 20
N = 1 << 27
DIRECTIONS = [a for a in range(16) if a not in (0, 1, 2, 4, 8)]


def linear(p):
    """16 images of basis vectors, extended to a permutation of all masks."""
    h = [0]
    for v in p:
        h += [a | (1 << v) for a in h]
    assert len(set(h)) == 65536
    return h


def hamming(s):
    return not WT(s) % 2 and not reduce(xor, (i for i in range(16) if s >> i & 1), 0)


def orbit(root, perms):
    q = [root]
    seen = {root}
    for v in q:
        for p in perms:
            u = tuple(p[a] for a in v)
            if u not in seen:
                q.append(u)
                seen.add(u)
    return seen


def size(s, b):
    return WT(s) + 4 * WT(b)


def physical(perms, file, M, loss):
    entries = []
    seen = set()
    for line in open(file, encoding="ascii"):
        s, b, a, c, d = map(int, line.split())
        assert s & b == 0 and hamming(s)
        o = orbit((s, b), perms)
        assert not o.intersection(seen)
        seen.update(o)
        for t, r in o:
            assert hamming(t) and t & r == 0
            j = size(t, r)
            if j >= 8:
                if (t, r) != (0, FULL):
                    assert a <= 0
                if size(t, r ^ t ^ FULL) >= 8:
                    assert max(c, d) <= 0
        if s == 0 and b in (0, FULL):
            assert d == M // 2
            if not b:
                assert a == M - loss
        entries.append((o, (a, c, d)))
    assert {(0, 0), (0, FULL)} <= seen
    scale = lcm(*(len(o) for o, v in entries))
    print("orbit sizes", *[len(o) for o, v in entries])
    print("rows, pairs, scale", len(entries), len(seen), scale)
    return entries, scale


def fourier(entries, scale, perms, M, kappa2):
    C = [s for s in range(FULL + 1) if hamming(s)]
    assert len(C) == 2048
    # Codeword is uniquely determined by the eleven positions off 0,1,2,4,8.
    ind = {s: sum((s >> d & 1) << j for j, d in enumerate(DIRECTIONS)) for s in C}
    assert sorted(ind.values()) == list(range(2048))
    assert sum(2**16 for s in C) == N
    odds = [s for s in C if WT(s) % 4 == 2]
    assert len(odds) == 896
    seen = set()
    counts = Counter()
    amin = detmin = None
    for k in range(65536):
        if (k,) in seen:
            continue
        ko = orbit((k,), perms)
        seen.update(ko)
        tab = [[0] * len(C) for _ in range(3)]
        if k == 0:
            # The uniform odd penalty is 1/65536 per difference.
            for s in odds:
                for v in tab:
                    v[ind[s]] -= scale
        for o, weights in entries:
            for s, b in o:
                if s & k:
                    continue
                sign = (-1) ** WT(k & b)
                m = ind[s]
                for v, z in zip(tab, weights):
                    v[m] += sign * z * (scale // len(o))
        for v in tab:
            h = 1
            while h < len(v):
                for i in range(0, len(v), 2 * h):
                    for j in range(i, i + h):
                        a, b = v[j], v[j + h]
                        v[j] = a + b
                        v[j + h] = a - b
                h *= 2
        offset = 0 if hamming(k) else scale * kappa2 // 2
        for u, (a, b, c) in enumerate(zip(*tab)):
            if u == k == 0:
                a -= scale * M * (N // TARGET)
                b -= scale * M * (N // TARGET)
                c -= scale * M * (N // TARGET)
            a -= offset
            b -= offset
            c -= offset
            counts["characters"] += len(ko)
            counts["tested"] += 1
            assert a > 0
            amin = min(amin, a) if amin is not None else a
            if WT(k) % 2:
                counts["odd"] += len(ko)
                continue
            assert c >= 0 and a * c >= b * b
            if not c:
                counts["zero"] += len(ko)
            else:
                assert a * c > b * b
                detmin = min(detmin, a * c - b * b) if detmin is not None else a * c - b * b
    assert counts["characters"] == N
    print(
        "tested, characters, odd, zero",
        *[counts[k] for k in ("tested", "characters", "odd", "zero")],
    )
    print("least top left, least positive determinant", amin, detmin)
    print("partner and odd-pair inequality verified")


if __name__ == "__main__":
    assert __debug__
    perms = [
        linear([i ^ 1 for i in range(16)]),
        linear([(2 * i) % 16 + (i >> 3) for i in range(16)]),
        linear([i ^ (i & 1) * 2 for i in range(16)]),
    ]
    for file, M, loss, kappa2 in [("weights.txt", 16384, 4, 1), ("affine.txt", 32768, 0, 32)]:
        c = (1024, 256, 1) if file == "weights.txt" else (2048, 0, 16)
        assert TARGET * c[0] == M * 65536
        assert TARGET * loss == M * c[1]
        assert TARGET * kappa2 == M * c[2] * 64
        print(file)
        table, factor = physical(perms, file, M, loss)
        fourier(table, factor, perms, M, kappa2)
