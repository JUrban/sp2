"""Rational bounds for the moment estimates. Standard Python."""

from fractions import Fraction as Q
from functools import lru_cache

A = Q(11, 103)
K = Q(93, 50) ** 2
D = Q(1, 1000)


def log_lower(x):
    z = (x - 1) / (x + 1)
    n = 10
    s = 2 * sum(z**i / i for i in range(1, 2 * n, 2))
    if z < 0:
        s += 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z * z))
    return s


@lru_cache(None)
def g(x):
    if not x:
        return Q(1, 2)
    s = (x - log_lower(1 + x)) / (x * x)
    return Q(-((-s * 10**10) // 1), 10**10)


def test(bound, volume=None, D=D):
    if volume:
        cap = log_lower(volume / 16) / 8 - Q(1, 2000)
    stack = [(Q(0), 1 - 1 / bound, Q(0), Q(1), 0)]
    total = depth = 0
    while stack:
        i, j, b, c, m = stack.pop()
        u = j
        v = bound * (1 - i) - 1
        w = bound * (1 - j) - 1
        # Maximal u+v in the rectangle occurs at i.
        t = (v + i) * c - i
        a = min((v + i) * min(j * c, v * (1 - b)), (bound - 1) ** 2 / (4 * bound))
        e = g(-u) * (1 - b) + b * g(w)
        if volume:
            ok = a * (e - A / v) < cap
        else:
            e += D
            # 1 - 9*e*T/5 + J(variance), J decreasing up to a.
            assert 1 + e * (a / 2 - 9 - 9 * t / 10) < 0
            s = 1 + a * e / 2
            ok = 9 * e * (a * e + t * s / 5) < s * s
        if ok:
            total += 1
            depth = max(depth, m)
            continue
        assert m < 48, (i, j, b, c)
        if m % 2:
            p = (b + c) / 2
            stack.extend([(i, j, b, p, m + 1), (i, j, p, c, m + 1)])
        else:
            p = (i + j) / 2
            stack.extend([(i, p, b, c, m + 1), (p, j, b, c, m + 1)])
    print(
        "Squared ratio",
        bound,
        "base volume",
        volume,
        "boxes",
        total,
        "max depth",
        depth,
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for x, y, z in [
        (Q(21, 20), Q(6, 5), Q(35, 100)),
        (Q(6, 5), Q(2), Q(3, 100)),
        (Q(2), Q(31, 10), Q(3, 1000)),
        (Q(31, 10), K, D),
    ]:
        assert z * (x - 1) ** 2 / (16 * (x * x + 1)) > Q(1, 39999)
        test(y, D=z)
    for k, v in ((Q(31, 20), Q(128, 5)), (Q(36, 25), Q(64, 3)), (Q(8, 5), Q(256, 9))):
        test(k * k, v)
