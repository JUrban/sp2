"""Force more than 15.6 on one odd row. All arithmetic here is exact."""

from fractions import Fraction as Q
from pathlib import Path
import runpy
from itertools import product

half = runpy.run_path(str(Path(__file__).resolve().parents[3] / "half" / "half.py"))


def root(d):
    if d == 9:
        return Q(41, 5)
    if d == 25:
        return 5
    if d == 49:
        return 4
    if d in (81, 121, 169, 100):
        return 3
    if d in (225, 289, 361, 441, 529, 324, 484, 676, 400):
        return 2
    return half["root"](d)


def layers():
    assert Q(403, 2) / 25 < Q(43, 5)
    half["B"].__wrapped__.__globals__["root"] = root
    for k in range(3, 25, 2):
        n = k * k
        bound = Q(23, 2) if k == 3 else Q(107, 10) if k == 5 else Q(97, 10) if k <= 9 else Q(43, 5)
        best = Q(14)
        arg = None
        for r in range(9):
            R = 1 + Q(r, 2)
            for g in range(6):
                for t in range(9):
                    if half["B"](n, r, g, t) + 1 + Q(t, 2) + R <= best:
                        continue
                    F = max(half["inner"](n, r, g, t), Q(1))
                    if r:
                        U = min(F + R, max(F + Q(r, 2) + Q(9, 32), 4 + Q(r, 2) + R))
                    else:
                        U = F + 1 / F
                    if U > best:
                        best = U
                        arg = (r, g, t)
        print("k, maximum in scaled units, parameters", k, best, arg)
        assert best < k * bound, (k, best, bound)


def e7():
    weights = (1, 2, 3, 4, 3, 2, 1, 2)
    assert sum(weights) == 18
    edges = [(i, i + 1) for i in range(6)] + [(3, 7)]
    r = min(
        sum(a * b for a, b in zip(weights, Y))
        for Y in product((0, 1), repeat=8)
        if all(Y[i] + Y[j] for i, j in edges)
    )
    assert r == 8
    for a, b in [(4, 224), (16, 96)]:
        assert a * (32 + b - 2) ** 2 < 255 * 32**2 and a * (32 + b) ** 2 >= 255 * 32**2


def test():
    # Obstruction on one odd layer, then a smaller one inside it.
    T = Q(15999, 1000)
    lo = Q(8999, 1000)
    hi = Q(78, 5)
    small = Q(43, 5)
    c = Q(11, 4)
    assert (c - 1) ** 2 > 3

    def check(a, z, L):
        assert min((x - z) * (T - x) for x in (a, hi)) > L

    check(lo, 0, 6)
    check(lo, small, c)
    for k, Z in zip((3, 5, 7, 9), (Q(23, 2), Q(107, 10), Q(97, 10), Q(97, 10))):
        R = Q(k - 1, k)
        check(12, Z, 2 * R if k != 9 else 2)
        if k != 9:
            for a, b in [(lo, 10), (10, 12)]:
                d = T - b
                W = a - 2 * R / d
                assert W > 6 / (k * (d - R))
                assert W - c / (k * (d - R)) > small
    # Index nine initially, or as the intersection.
    d = T - 12
    W = min(small, lo - 2 / d)
    assert W - 6 / (9 * (d - Q(8, 3))) > Q(403, 2 * 27)
    print("first, second and third tests passed")


if __name__ == "__main__":
    e7()
    layers()
    test()
