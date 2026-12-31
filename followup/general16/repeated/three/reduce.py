"""Check the determinant reduction, component counts and D5 argument exactly."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


def split_scale(d):
    a = 1
    while d % 4 == 0:
        a *= 2
        d //= 4
    return a


def bounds(d, h):
    delta = d * 3**h
    a = split_scale(d)
    m = 1 + isqrt(255 // delta)
    # Downward for the target, upward for the low-label bound.
    scale = 10**6
    t = Q(4095 * isqrt(scale**2 * delta), 4096 * 16 * scale)
    e = Q(a * (isqrt(scale**2 * 3**h) + 1), 256 * scale)
    u = Q(1, m)
    z = Q(1, 3 * ((m + 2) // 3))
    if t - 11 * e / 4 >= u:
        return "size"
    if t > u and t - 11 * e / 4 > z and 3 * (t - u) * (t - 11 * e / 4 - z) ** 2 > 4 * u * e**2:
        return "second"
    if delta == a * a:
        return "grid"
    if d == 1:
        return "dual"
    k = {8: 7, 12: 6, 29: 4, 32: 4, 36: 4}[delta]
    assert t - 11 * e / 4 > Q(1, k)
    return "components"


def test():
    assert 4096 * 16 < 20 * (4095 - 704)
    stats = Counter()
    left = []
    for delta in range(1, 400):
        if delta % 4 in (2, 3):
            continue
        for h in range(3):
            if delta % 3**h:
                continue
            d = delta // 3**h
            stage = bounds(d, h)
            stats[stage] += 1
            if stage != "size":
                left.append((delta, h, stage))
    print("Pairs", sum(stats.values()), sorted(stats.items()))
    for stage in ("second", "components", "dual", "grid"):
        print(stage, [(d, h) for d, h, s in left if s == stage])


def roots():
    # Dimension, root count, reciprocal bound from an explicit clique.
    data = [(n, n * (n + 1), n + 1) for n in range(1, 17)]
    data.extend((n, 2 * n * (n - 1), n) for n in range(4, 17))
    data.extend([(6, 72, 2), (7, 126, 2), (8, 240, 2)])
    for k, target, dets in [(7, 144, [8]), (6, 96, [12]), (4, 48, [29, 32, 36])]:
        cap = [0] * 17
        for rank in range(1, 17):
            cap[rank] = cap[rank - 1]
            for a, r, c in data:
                if a > rank:
                    continue
                b = 8 if (a, r) == (5, 40) else 2 * a
                if k <= max(c, 1 + Q(r, b)):
                    continue
                cap[rank] = max(cap[rank], cap[rank - a] + r)
        assert cap[16] == target
        # The independent degree-57 certificate with sqrt(255) is enough.
        assert (32 + target) ** 2 * max(dets) < 255 * 32**2
        print("If fraction exceeds 1/" + str(k), "at most", target, "roots")

    # Maximum subset of the 40 D5 roots with all products nonpositive.
    R = []
    for i, j in combinations(range(5), 2):
        for a, b in product([1, -1], repeat=2):
            v = [0] * 5
            v[i], v[j] = a, b
            R.append(v)
    allowed = []
    for x in R:
        allowed.append(
            sum(1 << j for j, y in enumerate(R) if sum(a * b for a, b in zip(x, y)) <= 0)
        )

    def search(mask, size, best):
        best = max(best, size)
        while size + mask.bit_count() > best:
            pick = mask & -mask
            mask -= pick
            best = search(mask & allowed[pick.bit_length() - 1], size + 1, best)
        return best

    assert search((1 << 40) - 1, 0, 0) == 8
    print("D5 maximum", 8)


if __name__ == "__main__":
    test()
    roots()
