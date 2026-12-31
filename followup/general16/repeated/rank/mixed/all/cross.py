"""Independent check of determinant ranges in the fourteen-projection paper."""

from math import ceil, isqrt
from fractions import Fraction


def roots():
    # Keep D5 at price 6, D6, D7, E6 at prices 6, 7, 7 as in oddall.
    # This avoids using the strengthened D5 argument of the present paper.
    pool = [(j, j * (j + 1), j + 1, j + 1) for j in range(1, 16)]
    pool += [(j, 2 * j * (j - 1), 4, j + (j == 5)) for j in range(4, 17)]
    pool += [(6, 72, 3, 7), (7, 126, 2, 10), (8, 240, 1, 16)]
    allowed = []
    for d in range(1, 405):
        if d % 4 >= 2 or d in (1, 4, 16, 64, 256):
            continue
        # The split plane would leave an odd determinant, so at even
        # determinant the discarded mass is at most 3.
        bound = 12999 if d % 4 == 0 else 12760
        den = max(j for j in range(1, 18) if (j - 1) ** 2 * d < 256)
        if (bound * den) ** 2 * d > 256000**2:
            continue
        # DP on ranks, storing the largest count for each determinant.
        counts = [{1: 0}] + [{} for _ in range(16)]
        for idx, bag in enumerate(counts):
            for disc, size in bag.items():
                for j, r, mult, cost in pool:
                    if j + idx > 16 or (bound * cost) ** 2 * d > 256000**2:
                        continue
                    dest = counts[idx + j]
                    dest[disc * mult] = max(dest.get(disc * mult, 0), size + r)
        for i, bag in enumerate(counts):
            if any(
                (r + 32) ** 2 * d >= 32**2 * 255 and (i < 16 or isqrt(disc // d) ** 2 * d == disc)
                for disc, r in bag.items()
            ):
                allowed.append(d)
                break
    assert (12760**2) * 405 > 256000**2
    print(len(allowed), "determinants left, including", sum(u <= 256 for u in allowed), "up to 256")
    return allowed


def intervals(allowed):
    # Test all possible F by inequalities in the determinant itself.
    scale = 10**7
    tested = 0
    worst = Fraction(100)
    for d in allowed:
        v = Fraction(isqrt(scale**2 * d), scale)
        a = ceil(16 / v)
        assert a in (1, 2, 4)
        assert (a - 1) ** 2 * d < 256 <= a**2 * d
        p = min(k * ceil(16 / (v * k)) for k in range(2, 10) if not (a % k == 0))
        assert p <= 10
        for k in range(2, 10):
            assert (ceil(16 / (v * k)) - 1) ** 2 * k**2 * d < 256
        for j in range(1276, 1560):
            if (j * a) ** 2 * d > 25600**2:
                break
            f = Fraction(j, 100)
            y = f + Fraction(1, 100)
            assert f * v * p > 256
            y += Fraction(9 * p, 2) / (p * f * v - 256)
            if a >= 2:
                y += 3 * (1 / (2 * v) + 1 / (2 * d * f))
            if a >= 4:
                assert 245**2 > 6 * 100**2
                y += 6 * (Fraction(245, 400) / v + 9 / (4 * d * f))
            gap = 16 - y
            assert gap > Fraction(1, 1000)
            worst = min(worst, gap)
            tested += 1
    print(tested, "density intervals, least proved slack against 16 in .000001", int(worst * 10**6))


if __name__ == "__main__":
    intervals(roots())
