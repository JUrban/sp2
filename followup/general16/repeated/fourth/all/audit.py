"""Independent exact check for the other quarter grids.

Generate dyadic group types directly. Bracket discarded masses by intervals.
Use rational bounds on square roots and a recursive path down the price tree.
"""

from functools import lru_cache
from fractions import Fraction as R
from itertools import product
from math import isqrt

p = R(1, 2)
price = tuple(p * 2**j for j in range(7))
target = R(113, 10)


@lru_cache(None)
def fraction(bits, max8=99):
    return max(
        R(9, 16) ** a * R(5, 8) ** b * R(3, 4) ** (bits - 3 * a - 2 * b)
        for a in range(min(max8, bits // 3) + 1)
        for b in range((bits - 3 * a) // 2 + 1)
    )


@lru_cache(None)
def paths(h, k, volume, cap, common, amin=R(0)):
    # In units of one inner price. The independent character length may fall
    # by one on each prescription. Enumerate the lists recursively, bounding
    # the price contribution of all completions before pruning.
    avail = tuple(volume * fraction(k - i) * p**i for i in range(h + 1)) + (R(0),)
    ceiling = min(avail[0], cap)
    limit = h if common else h + 1
    assert ceiling <= max(price)
    best = 0

    def step(i, start, P, cost, A, heavy):
        nonlocal best
        if i == limit:
            best = max(best, A + cost + (p / heavy if common else 0))
            return
        for ix in range(start, len(price)):
            x = price[ix]
            term = 1 / (4 * x)
            extra = i == 0 and not common
            future = (limit - i + int(extra)) * term
            if cost + future + A + (p / heavy if common else 0) <= best:
                break
            charge = P + x
            y = charge + avail[i + 1]
            if not common:
                y = max(y, 2 * x)
            hh = max(heavy, (amin - charge) * p ** (h - i - 1)) if common else 0
            step(i + 1, ix, charge, cost + term * (1 + int(extra)), min(A, y), hh)

    step(0, 0, R(0), R(0), ceiling, amin * p**h)
    return best


def oddpart():
    # Multiply all masses by sqrt(r), so inner prices have scale 1.
    for det, r, volume, w in ((5, 5, 256, 1), (12, 3, 128, 1), (24, 6, 128, 2)):
        assert det * volume**2 == r * 256**2
        lower = R(isqrt(r * 10**10), 10**5)
        upper = lower + R(1, 10**5)
        assert lower**2 < r < upper**2
        cap = upper * R(64, 5)
        goal = lower * R(159, 10)
        refined = 0
        for n, m, h in product(range(9), repeat=3):
            corr = int(det != 5)
            k = max(n + 2 * m - corr, 3 * n - corr, h + n + m)
            above = w * ((n + m) * p + R(3, 4) + (R(3, 4) if w == 1 else 1))
            if min(cap, volume * fraction(k)) + above + 1 + h * p < goal:
                continue
            val = above + paths(h, k, volume, cap, False)
            assert val < goal, (det, n, m, h, val)
            refined += 1
        print("D", det, "refined", refined, "all below 159/10", flush=True)


@lru_cache(None)
def bracket(r, base, first, top):
    # Units of one outer price. Test all intervals of width 1/1000 starting
    # from the crude upper bound, returning the first surviving right endpoint.
    extra = R(1, 4) if top else p
    alpha = R(1, 4) if top else (p if r else 1)
    simple = (r + 1) * p + extra
    for b in range(int(simple * 1000), 0, -1):
        a = R(b - 1, 1000)
        z = R(b, 1000)
        accept = base - z
        if accept <= max(1, (r + 1) * p):
            return z
        for j in range(first + 1):
            if a > (r + 1 + j) / R(4) + extra:
                continue
            required = a - R(r + j, 4)
            if (accept - j * p) * required <= alpha * 2 ** (r - j):
                return z
    return R(0)


@lru_cache(None)
def above8(n, m, top):
    a = bracket(n, target, top, True)
    return a + bracket(m, target - a, m, False)


def eight():
    # Use outer units, so divide the normalized inner path bound by two.
    uncut = []
    rows = []
    for n, m, h in product(range(8), repeat=3):
        k = max(3 * n, n + 2 * m, 1 + n + m + h) - 1
        out = above8(n, m, n)
        if min(8, 64 * fraction(k)) + out + (1 + h * p) * p < target:
            continue
        val = out + p * paths(h, k, 128, 16, False)
        if val < target:
            uncut.append(val)
            continue
        rows.append((n, m, h))
        if (n, m) == (3, 3):
            low = 2 * (target - out) - (1 + h * p)
            assert low > 0 and h > 0
            val = out + p * paths(h, k, 128, 16, True, low)
        else:
            assert n >= 2 and k >= 3
            lo = above8(n, m, n - 2) + p * paths(h, k, 128, 16, False)
            cap = max(1 + 64 * fraction(k - 1), 128 * fraction(k, 1))
            hi = out + p * paths(h, k, 128, min(16, cap), False)
            val = max(lo, hi)
        assert val < target, (n, m, h, val)
    print("D 8 refined ranks", rows)
    print("other refined totals below", R(1 + int(10000 * max(uncut)), 10000))
    print("all below 113/10 in outer units")


if __name__ == "__main__":
    oddpart()
    eight()
