"""Exact finite part of the midpoint-rotation proof. Standard Python 3.10+."""

from fractions import Fraction as F
from math import isqrt


def conv(a, b, n):
    out = [0] * (n + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[: n + 1 - i]):
                if y:
                    out[i + j] += x * y
    return out


def block(p, n):
    """Count in 8 coordinates of parity p, indexed by squared norm divided by 4."""
    a = [0] * (4 * n + 1)
    for j in range(p, isqrt(4 * n) + 1, 2):
        a[j * j] = 2 if j else 1
    v = a
    for _ in range(6):
        v = conv(v, a, 4 * n)
    f = conv(v, a, 4 * n)
    m = conv(v, [8 * x * i * i for i, x in enumerate(a)], 4 * n)
    assert all(not x or i % 4 == 0 for i, x in enumerate(f))
    return f[::4], m[::4]


def sigma(i):
    return sum(j**3 for j in range(1, i + 1) if i % j == 0)


def trace_check(n=255):
    e, x = block(0, n)
    o, y = block(1, n)
    for m in range(1, n + 1):
        a = sigma(m // 2) if m % 2 == 0 else 0
        b = sigma(m // 4) if m % 4 == 0 else 0
        assert e[m] == 16 * (sigma(m) - 2 * a + 16 * b)
        assert o[m] == 256 * (a - b)
        assert e[m] >= 12 * m**3 and (m % 2 or o[m] >= 32 * m**3)
    print("Both eight-dimensional series agree with divisor sums through", n)
    res = []
    for m in range(2, n + 1):
        M = 4 * m
        ss = vv = count = 0
        for i in range(m + 1):
            j = m - i
            w = e[i] * o[j]
            if not w:
                continue
            count += w
            X, Y = x[i] * o[j], e[i] * y[j]
            A, B = 4 * i, 4 * j
            if m % 2:
                A, B, X, Y = B, A, Y, X
            s = 32 * (15 * Y - X) + w * (
                -4 * M * (15 * B - A) + 14 * M * M + 14 * (A - B) ** 2
            )
            v = 4 * (w * (15 * B - A) * M - (15 * Y - X)) + 7 * w * A * B
            ss += s
            vv += v
        assert ss > 0 and vv > 0
        if m >= 8:
            assert 4 * count >= m**7
        res.append((m, F(ss, 32 * M * M * count), F(vv, 4 * M * M * count)))
    print("Checked positive sums for", len(res), "shells")
    print("Lowest normalized scalar", *min((s, m) for m, s, v in res))
    print("Lowest normalized vector", *min((v, m) for m, s, v in res))
    assert F(8, 5) ** 16 < 2048
    assert 2048 * (F(7, 10) * 8 * 32 + 20 * 64) < 3_000_000 < F(7, 36) * 256**3
    print("Numerical comparisons for the tail hold")


def bit(x):
    return x.bit_count() & 1


def chi(x):
    return 1 - 2 * bit(x)


def form_check():
    """Direct restricted Walsh matrices at each nonzero linear part and either sign."""
    rows = [(l, s) for l in range(1, 16) for s in range(16) if bit(l & s)]
    assert len(rows) == 120
    # Normalized covariance 63 K/80 = (56 I + 8 W - J) / 64.
    W = [
        [
            56 * (i == j) + 8 * chi((l & t) ^ (k & s)) - 1
            for j, (k, t) in enumerate(rows)
        ]
        for i, (l, s) in enumerate(rows)
    ]
    for k in range(16):
        for sig in [1, -1] if k else [1]:
            t = next(t for t in range(16) if chi(k & t) == sig)
            L = [chi((k & s) ^ (t & l)) for l, s in rows]
            a = [[0] * 16 for _ in range(16)]
            for i, (l, _) in enumerate(rows):
                for j, (r, _) in enumerate(rows):
                    a[l][r] += L[i] * L[j] * W[i][j]
            scalar = sum(map(sum, a))
            assert scalar >= 0
            if k and sig < 0:
                assert scalar == 0
            for l in range(1, 16):
                for r in range(1, 16):
                    if k:
                        target = (
                            7 * (l == r) + 7 * (l == r == k) + 8 * sig * (l ^ r == k)
                        )
                    else:
                        target = 15 * (l == r) - chi((l ^ r) & t)
                    assert a[l][r] == 64 * target
    print("31 compressed quadratic forms checked against the 120 by 120 Walsh matrix")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    form_check()
    trace_check()
