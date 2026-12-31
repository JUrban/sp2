"""Cubic sign tests for the longer linear tapers. Standard library only."""

from fractions import Fraction as Q

rows = [
    ("2/7", 46, "1.006"),
    ("3/10", 46, "1.010"),
    ("1/3", 49, "1.023"),
    ("4/11", 51, "1.038"),
    ("2/5", 53, "1.060"),
    ("4/9", 57, "1.211"),
    ("1/2", 61, "1.493"),
    ("2/3", 79, "2.691"),
]


def check(f, l, r, depth=0):
    """Convex hull of degree-three Bernstein coefficients on [l,r]."""
    a, b, c, d = [f(l + (r - l) * Q(i, 3)) for i in range(4)]
    y = 27 * b - 8 * a - d
    z = 27 * c - a - 8 * d
    t = min(a, d, (2 * y - z) / 18, (2 * z - y) / 18)
    if t > 0:
        return 1, t
    m = (l + r) / 2
    assert depth < 16 and min(a, d) > 0
    i, x = check(f, l, m, depth + 1)
    j, y = check(f, m, r, depth + 1)
    return i + j, min(x, y)


def prove(h, n, L):
    g = Q(h) / 4
    K = Q(L)
    c = g / (1 + g)
    b = (1 + c) / (1 + 15 * c)
    a = Q(207, 500)
    assert 0 < g < 1 and 2 * c <= b and (a + 1) ** 2 < 2 and K > 1
    obj = (2 * b - c) / 15 - c * b * b
    assert obj > 0 and (1 - c) * (1 + b) ** 2 // obj == n
    tau = (1 - g) ** 2 / (1 + g)

    def f(m, t):
        x = g * m - 1
        return (m + K) * (K - 1 - x) + (t / 16 + (x - t) / n) * (m + a * K) ** 2

    lo = 1 / g
    mid = (1 + tau) / g
    assert lo < mid < n
    p, v = check(lambda x: f(x, g * x - 1), lo, mid)
    q, w = check(lambda x: f(x, tau), mid, Q(n))
    nd = Q(10**6) * min(v, w) // 1
    assert nd > 0
    print(h, n, L, p, q, nd)


if __name__ == "__main__":
    print("width count budget intervals_left intervals_right lower_in_millionths")
    for row in rows:
        prove(*row)
    print("PASS")
