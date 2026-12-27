"""Final comparison for the marked contact argument. Integer arithmetic."""

from heights import table
from contacts import Q, x, c
from verify import sturm
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "weighted"))
from weights import costs, D


def rows():
    assert Q(334, 100) * 89 < 305 and 299 + Q(334, 100) * 89 < 650
    assert 41 + 4319 * Q(11, 1000) < 89 and Q(334, 100) * Q(11, 1000) < 1
    assert (354, 30500) in table and (364, 65000) in table
    assert 8 / ((1 + c) ** 2 - 8) < 12
    assert all(D.mark(d) <= Q(87, 1000) * (4320 - d) for d in range(1, 4321))
    # Each applicable expression increases in U.
    for _, q, s, w, p, z in costs:
        assert (
            w
            + 1189
            - 87
            - 3000
            - 8 * max(0, p - 375)
            + Q(2135, 10**4) * (Q(35, 100) * 4020 + 198 - Q(2, 100) * 8640)
            > 0
        )
        assert z > 0
    prev = 0
    g = x * (x * x - 1) * (x * x - 4) / 720
    for X, H in table:
        if X > 364:
            break
        T = Q(X, 100)
        t = g(T) / (T + Q(2828, 1000))
        loss = 270 * (Q(234, 100) - 16 * t)
        base = int((loss * 100).floor())
        if X == 354:
            assert base > 334 * 89
        # The saved amount at an extreme partner with parameter in [c+1,3].
        surplus = 540 * ((x * x - 8) * t - (x - Q(283, 100)) * g)
        extra = int(surplus(1 + c).floor())
        assert extra >= 0
        sturm(surplus - extra, 1 + c, 3)
        yield X, prev, base, extra
        prev = H


# Return highest integer U compatible with these relaxed necessary conditions.
def last(n, X, prev, V, l, m, a):
    # All incidences are divided by U. A and B have denominator 18000.
    delta = 4320 - n
    low = (1000 * (l - 41) + 10) // 11 + 1
    hi = n
    if V > 0:
        hi = min(hi, (100 * delta - prev) * n // V, (432000 - V) * delta // V)
    if low > hi or (100 * delta - prev) * n < hi * V:
        return 0
    A = max(0, (1250 * n - 4077000) * l - 5247 * a)
    B = 146 * (4077000 * m + 5247 * a)
    C = 1250 * l * l

    def allowed(u):
        return (
            B >= C * u
            and (100 * n * delta >= V * u)
            and 25 * A * A * u <= 243 * (100 * n * delta - V * u) * (B - C * u)
        )

    if not allowed(low):
        return 0
    if not allowed(hi):
        ok = low
        no = hi
        while no > ok + 1:
            t = (ok + no) // 2
            if allowed(t):
                ok = t
            else:
                no = t
        hi = ok
    if (100 * delta - prev) * n < hi * V:
        return 0
    return hi


def score(t, u, m, V, options):
    n = 4320 - t
    d = t + u
    scale = 10**9
    # Round up each upper bound for the joint term, in units of 10^-9.
    best = 10**30
    for _, q, s, w, p, z in options:
        v = (s + q * t) * 10**7 + (6 * t * t + w * u) * 10**6 + z * m * u * 10**5
        num, den = (8 * u * (u - t), d) if p >= 375 else ((216000 - V) * u, 27000)
        v += ((375 - p) * num * 10**6 + den - 1) // den
        best = min(best, v)
    count = (35 * n + 19800 + 80 * m) * u + 2 * (n - u) * d
    total = best + (530 * t + 87 * (4320 - d) + 1189 * u) * 10**6 + 2135 * count
    total += ((6620 * n * t + (2108 * m - 12960000) * u) * 10**6 + 4319) // 4320
    assert total * 900 < (36800 + 189) * t * scale, (t, u, m, V, total / (t * scale))
    return Q(total, t * scale)


def verify():
    worst = Q(0)
    cases = 0
    for X, prev, base, extra in rows():
        options = [p for p in costs if p[0] >= X]
        k = 0
        for ell in range(45, 89):
            m = ell + 1
            for j in range(11):
                V = base - 334 * m + 100 * extra * j
                a = 1511 + 204 * (j + 1)
                for t in range(1, 300):
                    u = last(4320 - t, X, prev, V, ell, m, a)
                    if u:
                        assert t > 1
                        k += 1
                        val = score(t, u, m, V, options)
                        if val > worst:
                            worst = val
                            where = (X, ell, j, t, u)
        cases += k
        print(
            "Through",
            X,
            "earlier cost",
            prev,
            "loss",
            base,
            "extra",
            extra,
            "intervals",
            k,
            flush=True,
        )
    print(cases, "nonempty intervals, maximum price", worst, "at", where)


if __name__ == "__main__":
    verify()
