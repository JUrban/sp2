"""An exact four-slot Walsh inequality for a real set on the 1/8 angle grid."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from linecheck import read


def part(data):
    N, B, t, C = data
    assert B == 8 and t == [4, 2, 1, 0]
    d = {i: Counter() for i in t}
    q = {i: Counter() for i in t}

    def label(a, b, c):
        v, w = sorted([abs(b), abs(c)], reverse=True)
        return v, w if a * b * c >= 0 else -w

    for (a, b, c, x, y, z), w in C.items():
        i = abs(a)
        j = label(a, b, c)
        k = label(a, x, y)
        d[i][j] += w
        q[i][j, k] += w
    return d, q


def solve(M, p):
    A = [list(map(F, row)) + [F(w)] for row, w in zip(M, p)]
    for i, r in enumerate(A):
        assert r[i] > 0
        h = r[i]
        r[:] = [x / h for x in r]
        for j, s in enumerate(A):
            if i == j:
                continue
            s[:] = [x - s[i] * y for x, y in zip(s, r)]
    return [s[-1] for s in A]


def check(A, n):
    d, q = A
    tot = sum(sum(x.values()) for x in d.values())
    c = (n - 2 * (n - 1) * F(sum(d[1].values()), tot)) / 256
    e = {}
    for i in (0, 2, 4):
        L = sorted(j for j in d[i] if (j[0] + j[1]) % 2 == 1)
        p = [d[i][j] for j in L]
        M = [[F(q[i][j, k] * (n - 3) + int(j == k) * d[i][j], n - 2) for k in L] for j in L]
        u = solve(M, p)
        e[i] = F(n - 1, tot) * (sum(d[i].values()) - sum(x * y for x, y in zip(p, u)))
    return c, 1 + e[0] + e[4], e[2]


def info(A, n):
    c, r, e = check(A, n)
    low = r + e / 3
    print(n, "lower", float(c), "upper", float(low), "all", float(r + e), "0+4", float(r))
    return c, r, e


def boundary(A):
    a, b = 100, 2500
    while b - a > 1:
        m = (a + b) // 2
        c, r, e = check(A, m)
        if c > r + e / 3:
            b = m
        else:
            a = m
    return b


if __name__ == "__main__":
    for p in sys.argv[1:]:
        data = read(p)
        A = part(data)
        b = boundary(A)
        info(A, b - 1)
        c, r, e = info(A, b)
        assert c > r + e / 3
        info(A, 2160)
        info(A, 2500)
        print("PASS universal inequality separates at", b, "lines by", float(c - r - e / 3))
