"""Quarter distances outside odd part one. Standard library integer comparisons."""

from functools import cache
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import isqrt

grid = tuple(Q(2**i, 2) for i in range(7))
unit = 2**56
target = Q(159, 10)


@cache
def eta(a):
    assert a >= 0
    j, r = divmod(a, 3)
    return Q(9, 16) ** j * (1, Q(3, 4), Q(5, 8))[r]


def units(x):
    z = x * unit
    assert z.denominator == 1
    return int(z)


@cache
def rows(h):
    out = []
    for xs in combinations_with_replacement(grid, h + 1):
        ps = []
        p = 0
        for x in xs:
            p += units(x)
            ps.append((units(2 * x), p))
        cost = units((sum(1 / x for x in xs) + 1 / xs[0]) / 4)
        out.append((tuple(ps), cost))
    return out


@cache
def best(h, K, S, cap):
    # Units of 1/unit, after multiplying all masses by sqrt(R).
    U = [units(S * Q(1, 2**j) * eta(K - j)) for j in range(h + 1)] + [0]
    A = min(U[0], cap)
    mx = 0
    for ps, cost in rows(h):
        if A + cost <= mx:
            continue
        possible = A
        for j, (whole, part) in enumerate(ps, 1):
            possible = min(possible, max(whole, part + U[j]))
            if possible + cost <= mx:
                break
        mx = max(mx, cost + possible)
    return mx


def check(D):
    R = {5: 5, 12: 3, 24: 6}[D]  # multiply by sqrt(R)
    w = 2 if D == 24 else 1
    cut = int(D != 5)
    S = 256 >> cut
    assert S * S * D == R * 256**2
    cap = isqrt((64 * unit) ** 2 * R // 25) + 1
    assert 25 * cap**2 >= (64 * unit) ** 2 * R and 32 * unit >= cap
    vals = []
    coarse = 0
    for n, m, h in product(range(9), repeat=3):
        K = max(n + m + h, 3 * n - cut, n + 2 * m - cut)
        debt = units(w * (Q(n + m, 2) + Q(5 + w, 4)))
        cheap = debt + units(1 + Q(h, 2)) + min(cap, units(S * eta(K)))
        if Q(cheap, unit) ** 2 < R * target**2:
            coarse += 1
            continue
        v = Q(debt + best(h, K, S, cap), unit)
        assert v * v < R * target**2
        vals.append((v, n, m, h))
    print("determinant", D, "coarse", coarse, "refined", len(vals))
    if vals:
        v, n, m, h = max(vals)
        print(" largest refined, times sqrt", R, v, "at n m h", n, m, h)


if __name__ == "__main__":
    for d in (5, 12, 24):
        check(d)
    print("all totals below", target)
