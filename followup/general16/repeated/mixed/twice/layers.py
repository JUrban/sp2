"""Mixed denominator 2m (m odd), either band orientation.
Exact determinant and layer tests outside reduced determinants 1 and 2.
Python 3.9+ with standard library only, assertions enabled.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt
from pathlib import Path
import runpy

half = runpy.run_path(str(Path(__file__).resolve().parents[2] / "half" / "half.py"))
T = Q(15999, 1000)
stats = Counter()


@cache
def inv(n):
    return Q(10**9, isqrt(10**18 * n))


@cache
def cap(n, cut=False):
    """Row bound for a layer with reduced squared covolume n, n>=3.
    Omit scale one when cut, including on odd-index layers.
    """
    assert n >= 3 and n % 4
    c = 1 + (n % 2 == 0)
    if n > 405:
        return ((128 if cut or n % 4 != 1 else 256) + 5 + 5 * c) * inv(n)
    best = Q(4 + 5 + 5 * c)
    for r in range(9):
        R = c * (1 + Q(r, 2))
        for g in range(int(cut), 6):
            if n * 4**g % 4 > 1:
                continue
            for t in range(9):
                if half["B"](n, r, g, t) + 1 + Q(t, 2) + R <= best:
                    continue
                F = half["inner"](n, r, g, t)
                if r:
                    U = min(F + R, max(F + c * (Q(r, 2) + Q(5, 8)), c * (r + 1) + R))
                else:
                    F = max(F, c)
                    U = F + Q(c * c) / F
                best = max(best, U)
    return best * inv(n)


def concave(a, b, base, cost):
    return min((x - base) * (T - x) for x in (a, b)) > cost


def prime(k):
    return all(k % d for d in range(2, k))


def solve(n, h, k, a, b, W, cost, C, cut):
    assert prime(k)
    hp = gcd(h, k**2)
    R = Q(k - 1, k)
    A = (1 + (n % 2 == 0)) * inv(n)
    V = max(271 * inv(n) / (k * 17), *(cap(n * (k * j) ** 2, cut) for j in range(3, 17, 2)))
    stack = [(a, b)]
    count = 0
    while stack:
        x, y = stack.pop()
        count += 1
        assert count < 500, (n, h, k, x, y)
        d = T - y
        gap = cost / d
        f = x - gap
        if f > W:
            continue
        L = hp * min(gap, A * R)
        if x > W:
            L = min(L, hp * A * A * R**2 / (x - W))
        if f > V and L + C / (k * (f - V)) < d:
            continue
        mid = (x + y) / 2
        stack.extend([(x, mid), (mid, y)])
    return count


def five(k, a, b, W, cost, C):
    # At index nine use <=24 reduced labels (including non-elementary groups).
    assert k in (3, 9)
    cost = min(cost, Q(16, 15))
    assert b > Q(27, 2) and concave(Q(27, 2), b, W, cost)
    # Hence F<13.5, D>2.49 and the first layer has mass >8.5.
    assert T - Q(27, 2) > Q(249, 100)
    assert a - cost / Q(249, 100) > Q(17, 2)
    # For index three, all exterior labels compatible with the layer
    # have mass <0.3. Apply again to produce a proper intersection.
    assert Q(2, 3) * inv(5) < Q(3, 10)
    assert Q(17, 2) - C / (3 * Q(219, 100)) > 8 > 266 * inv(5) / 15
    # Thus an index-nine layer has mass >8. Finish with its proper layers.
    assert Q(8, 3) * inv(5) + C / (9 * (8 - 271 * inv(5) / 27)) < Q(249, 100)


def main():
    # c_4 <= 6. Write x=sin(t), only need x in [0,1/3].
    for j in range(1000):
        x, y = Q(j, 3000), Q(j + 1, 3000)
        assert 32 * y * (1 - x**2) * (1 - 2 * x**2) ** 2 < 6
    assert (T - Q(15, 2)) ** 2 * 1041 > 271**2
    phase = Counter()
    for n in range(3, 1041):
        if not n % 4:
            continue
        w = n if n % 2 else n // 2
        for h in range(1, w + 1, 2):
            if w % h or any(h % i**3 == 0 for i in range(3, 11, 2)):
                continue
            u = w // h
            cut = n == h == 9
            a = T - (7 if n % 2 else Q(15, 2)) * inv(u)
            b = cap(n, cut)
            if a > b:
                continue
            assert b < T
            stats["intervals"] += 1
            C = 6 * inv(h) / u
            assert concave(a, b, 0, C), (n, h)
            assert concave(a, b, 271 * inv(n) / 41, C), (n, h)
            for k in range(3, 41, 2):
                stats["tests"] += 1
                W = cap(n * k * k, cut)
                hk = gcd(h, k * k)
                cost = 6 * hk * inv(hk) / w
                if prime(k):
                    cost = min(cost, Q(2 * (k - 1) * hk, k * w))
                if concave(a, b, W, cost):
                    continue
                phase[k] += 1
                if n == 5 and k in (3, 9):
                    five(k, a, b, W, cost, C)
                    stats["det five"] += 1
                else:
                    nodes = solve(n, h, k, a, b, W, cost, C, cut)
                    stats["prime"] += 1
                    stats["bisection nodes"] += nodes
    print("second tests by index", sorted(phase.items()))
    print("counts", sorted(stats.items()))
    print("mass upper in millionths for n=5,405", [int(cap(i) * 10**6) + 1 for i in (5, 405)])
    print("odd parts w>=3 excluded, T =", T)


if __name__ == "__main__":
    main()
