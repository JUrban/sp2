"""Independent exact check using affine permutations, signs and short lifts.
Uses only standard Python. Indices are binary vectors on four bits.
"""

from collections import Counter
from math import prod
from functools import reduce
from operator import xor

I = range(16)
ALL = 65535


def support(p):
    return [i for i in I if p >> i & 1]


def labels(p):
    return reduce(xor, (16 + i for i in support(p)), 0)


def mask(f):
    return sum(int(f(i)) << i for i in I)


planes = [mask(lambda i: ((i & a).bit_count() + b) & 1) for a in range(1, 16) for b in (0, 1)]
cosine = (1, 1, 0, -1, -1, -1, 0, 1)
sine = (0, 1, 1, 1, 0, -1, -1, -1)


def lower_classes(c):
    # All even parities modulo simultaneous complementation.
    def normalized(p):
        return p ^ ALL if p & 1 else p

    pending = {p for p in range(0, 65536, 2) if p.bit_count() % 2 == 0}
    maps = []
    for i in range(4):
        for j in range(4):

            def op(x):
                return x ^ ((1 if j == i else (x >> j) & 1) << i)

            a = [op(x) for x in I]
            assert len(set(a)) == 16
            if sum(1 << a[k] for k in support(c)) == c:
                maps.append(a)
    while pending:
        p = min(pending)
        pending.remove(p)
        orb = [p]
        for u in orb:
            xs = support(u)
            for a in maps:
                q = normalized(sum(1 << a[i] for i in xs))
                if q in pending:
                    pending.remove(q)
                    orb.append(q)
        yield p, len(orb)


def lifts(c, p):
    # Return counts of all vectors of square <8 for each of the 32 syndromes.
    # A lift has twice its coordinates c+2p+4z.
    out = [Counter() for _ in range(32)]
    for q, r in ((p, 0), (p ^ ALL, labels(p))):
        choices = []
        for i in I:
            v = ((c >> i) & 1) + 2 * ((q >> i) & 1)
            choices.append(
                [
                    ((v + 4 * z) ** 2, (16 + i) * (z % 2))
                    for z in range(-2, 2)
                    if abs(v + 4 * z) <= 5
                ]
            )
        left = [0] * 17
        for i in reversed(I):
            left[i] = left[i + 1] + min(a for a, b in choices[i])

        def walk(i, k, u):
            if k + left[i] >= 32:
                return
            if i == 16:
                assert k % 4 == 0
                out[u][k // 4] += 1
                return
            for a, b in choices[i]:
                walk(i + 1, k + a, u ^ b)

        walk(0, 0, r)
    return out


def value(y):
    # 32 F(y/2). Each hyperplane contains 0, 4 or 8 half-integers.
    t = [cosine[(2 * v) % 8] for v in y]
    m = sum(a * a for a in t)
    a = 32 + 2 * (sum(t) ** 2 - m)
    for H in planes:
        S = support(H)
        k = sum(y[i] & 1 for i in S)
        assert k in (0, 4, 8)
        factor = 16 >> (k // 2)
        u = factor * prod(cosine[y[i] % 8] for i in S)
        v = factor * prod(sine[y[i] % 8] for i in S)
        w = sum(t[i] for i in I if not H >> i & 1)
        a += 8 * (u + v) + (u - v) * w
    assert a % 4 == 0
    return a // 4


def run():
    totals = Counter()
    tables = Counter()
    reps = Counter()
    synd = {}
    for h in range(1 << 9):
        # only positions 0,1,2,4,8 are needed
        synd.setdefault(labels(h), h)
    assert len(synd) == 32
    for c, mult in [(0, 1), (ALL, 1), (65280, 30)]:
        for p, count in lower_classes(c):
            reps[c] += 1
            by = lifts(c, p)
            for s, z in synd.items():
                y = [((c >> i) & 1) + 2 * ((p >> i) & 1) + 4 * ((z >> i) & 1) for i in I]
                a = value(y)
                b = by[s]
                k = sum(v * v for v in y) // 4 % 4
                assert all(j % 4 == k for j in b)
                for j, num in b.items():
                    totals[j] += mult * count * num
                # Check both the sign and the stronger exact identity.
                rhs = (
                    2048 * b[0]
                    + 416 * b[2]
                    + 165 * b[3]
                    + 64 * b[4]
                    + 24 * b[5]
                    + 8 * b[6]
                    - (5 if k == 1 else 8 if k == 2 else 0)
                )
                assert 6 * (a - rhs) == 5 * b[7]
                if not b:
                    assert a <= 0 and (a < 0 or k == 0)
                tables[int(bool(b) and not b[0]), k, a] += mult * count
    for c, n in reps.items():
        print("low orbits", c, n)
    for k, n in sorted(totals.items()):
        print("shell", k, n)
    for row, n in sorted(tables.items()):
        print(*row, n)
    assert sum(tables.values()) == 2**24 and totals[0] == 1
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
