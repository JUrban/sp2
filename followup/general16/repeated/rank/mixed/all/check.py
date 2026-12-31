"""Exact determinant and occupancy comparisons for arbitrary mixed rank two."""

from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod

START = Q("12.76")
TARGET = Q("15.999")


def components(b):
    for n in range(1, b):
        yield ("A" + str(n), n, n * (n + 1), n + 1)
    if b >= 4:
        yield ("D4", 4, 24, 4)
    if b == 8:
        for n in range(5, 9):
            yield ("D" + str(n), n, 2 * n * (n - 1), 4)
        yield ("E6", 6, 72, 3)


def multisets(pool, budget=16):
    yield ()
    for i, t in enumerate(pool):
        if t[1] <= budget:
            for tail in multisets(pool[i:], budget - t[1]):
                yield (t,) + tail


def determinants():
    # .bit_count() needs Python 3.10+ for this optional check.
    words = [i for i in range(32) if i.bit_count() % 2 == 0]
    assert len(words) == 16
    assert all(
        min((i ^ j).bit_count() for i, j in combinations(T, 2)) == 2 for T in combinations(words, 3)
    )
    print("D5 fraction at most 2/16")
    cases = []
    print("det, b, minimum, maximum, full-rank root system determinants")
    for d in range(1, 257):
        if d % 4 >= 2 or d in (1, 4, 16, 64, 256):
            continue
        b = max(n for n in range(17) if START**2 * n**2 * d < 256**2)
        m = 1 + isqrt(255 // d)
        if b < m:
            continue
        if d in (20, 21, 24, 25) or 68 <= d <= 100:
            cases.append(d)
            continue
        assert 1 <= b <= 8
        minimum = isqrt(32**2 * 255 // d) - 32
        if (minimum + 32) ** 2 * d < 32**2 * 255:
            minimum += 1
        assert (minimum + 31) ** 2 * d < 32**2 * 255 <= (minimum + 32) ** 2 * d
        top = 0
        dets = []
        for system in multisets(list(components(b))):
            n = sum(r[2] for r in system)
            top = max(top, n)
            if n >= minimum:
                assert sum(r[1] for r in system) == 16
                det = prod(r[3] for r in system)
                assert det % d
                dets.append(det)
        print(d, b, minimum, top, sorted(dets))
    print("remaining through 256", cases)


def upper(F, V, k):
    assert k in (2, 4)
    h = k // 2
    xi = Q(1, 2) if k == 2 else Q(49, 80)
    assert xi**2 * k**2 >= h * (k - 1)
    return xi / V + 2 * h * (k - 1) ** 2 / (k**2 * V**2 * F)


def bounds():
    for delta, v, p, a, end in (
        (20, Q("4.472"), 5, 4, Q("14.312")),
        (68, Q("8.246"), 3, 2, Q("15.524")),
        (257, Q(16), 2, 1, Q("15.6")),
    ):
        assert 0 < v and v**2 < delta
        if delta < 257:
            assert end * v * a > 256
        if delta == 20:
            assert (3 * 5) ** 2 < 256
        f = START
        print("range", delta)
        for _ in range(2):
            B2 = 3 * upper(f, v, 2) if a >= 2 else Q(0)
            B4 = 6 * upper(f, v, 4) if a >= 4 else Q(0)
            assert v * f > Q(256, p)
            Y = Q(9, 2) / (v * f - Q(256, p))
            f = Q(int(1000 * (TARGET - B2 - B4 - Y)), 1000)
            print("F times 1000 exceeds", int(1000 * f))
            if f >= end:
                break
        assert f >= end
    print("all comparisons passed")


if __name__ == "__main__":
    determinants()
    bounds()
