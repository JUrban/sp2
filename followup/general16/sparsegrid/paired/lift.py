"""Three types on H / 4D16. All transforms and determinants are integer checks."""

from check import FULL, WT, DIRECTIONS, hamming, linear, orbit, physical, size
from math import lcm
from collections import Counter

M = 32768
KAPPA = 8
N = 1 << 28
TARGET = 1 << 21
assert N == TARGET * 128
assert TARGET * 1024 == M * 65536
assert TARGET * 2048 == M * (1 << 17)
assert TARGET * KAPPA == M * 64 * 8


def tables(gens):
    base, d = physical(gens, "affine.txt", M, 0)
    old = {x: (o, v) for o, v in base for x in o}
    extra = {}
    for line in open("lift.txt", encoding="ascii"):
        s, b, a, c, h, j = map(int, line.split())
        o, v = old[s, b]
        assert s & b == 0 and hamming(s) and min(o) == (s, b)
        assert not b or c == 0
        if not s and not b:
            assert a == M - 1024
        else:
            assert c <= 0
        if size(s, b) >= 8:
            assert a <= 0 and h <= 0
            if size(s, b ^ s ^ FULL) >= 8:
                assert j <= 0
        assert (s, b) not in extra
        extra[s, b] = (a, c, h, j)
    assert (0, 0) in extra
    tab = []
    for o, v in base:
        a, c, h, j = extra.pop(min(o), (0, 0, 0, 0))
        tab.append((o, (a + c, h, j, *v), a - c))
    assert not extra
    return tab, d


def walsh(x):
    a = x
    l = 1
    while l < len(a):
        for i in range(0, len(a), 2 * l):
            for j in range(l):
                u = i + j
                v = u + l
                a[u], a[v] = a[u] + a[v], a[u] - a[v]
        l *= 2
    return a


def check(tab, d, gens):
    words = [p for p in range(65536) if hamming(p)]
    idx = {s: sum(1 << j for j, t in enumerate(DIRECTIONS) if (s >> t) & 1) for s in words}
    assert sorted(idx.values()) == list(range(2048))
    # For characters nontrivial on the order-two kernel, only b=0 terms remain.
    denom = lcm(*(len(o) << (WT(p) // 2) for o, z, t in tab for p, b in [min(o)] if b == 0))
    u = [0] * 2048
    for o, z, t in tab:
        if min(o)[1]:
            continue
        for p, b in o:
            assert b == 0 and not WT(p) % 2
            u[idx[p]] += t * (denom // (len(o) << (WT(p) // 2)))
    vals = walsh(u)
    low = min(vals) - KAPPA * denom
    print("new frequencies, scale, least residual", len(vals), denom, low)
    assert low > 0

    # Remaining characters are lifted directly from H / 4Z^16.
    seen = set()
    counts = Counter()
    amin = minor = pos = None
    for k in range(65536):
        if (k,) in seen:
            continue
        orb = orbit((k,), gens)
        seen.update(orb)
        sums = [[0] * len(words) for _ in range(6)]
        if k == 0:
            for p in words:
                if WT(p) % 4 == 2:
                    for col in sums:
                        col[idx[p]] -= d
        for o, z, t in tab:
            for p, b in o:
                if p & k:
                    continue
                q = (-1) ** WT(k & b) * (d // len(o))
                for col, v in zip(sums, z):
                    col[idx[p]] += q * v
        for l, row in enumerate(zip(*[walsh(x) for x in sums])):
            offset = d * (128 * M if k == l == 0 else KAPPA if not hamming(k) else 0)
            a, b, c, e, f, g = (v - offset for v in row)
            m2 = a * e - b * b
            assert a > 0 and m2 > 0
            amin = min(amin, a) if amin is not None else a
            minor = min(minor, m2) if minor is not None else m2
            counts["checked"] += 1
            counts["characters"] += len(orb)
            if WT(k) % 2:
                continue
            det = m2 * g + 2 * b * c * f - a * f * f - c * c * e
            assert det >= 0
            if not det:
                assert c == f == g == 0
                counts["singular"] += len(orb)
            else:
                pos = min(pos, det) if pos is not None else det
    print("old frequency counts", dict(counts))
    assert 2 * counts["characters"] == N
    print("minima for scale", d, amin, minor, pos)
    print("lift inequality verified")


if __name__ == "__main__":
    assert __debug__
    gens = [
        linear([i ^ 1 for i in range(16)]),
        linear([(2 * i) % 16 + (i >> 3) for i in range(16)]),
        linear([i ^ (i & 1) * 2 for i in range(16)]),
    ]
    data, scale = tables(gens)
    check(data, scale, gens)
