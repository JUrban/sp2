"""Independent enumeration using uncompressed ranks and integer price units."""

from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import product

t = F(1599, 100)
q = F(1, 4)
a = 1 - q
b = F(2, 3)
d = F(5, 8)
e = F(1, 32)
hcap = F(312, 25)
allr = range(9)


# Keep the raw endpoint product of (h,g,c) on the inside and (s,e,p)
# outside, maximizing for each prefix length, without the monotonicity substitution.
@lru_cache(None)
def inner(m, h):
    ans = [F(0)] * (h + 1)
    for c in range(h + 1):
        for g in range(c, m + 1):
            if not m <= h + g - c <= 8:
                continue
            for j in range(h + 1):
                for x in range(min(c, j) + 1):
                    if h - j < c - x:
                        continue
                    y = c - x
                    bound = 2 ** (8 - j) * a ** (h - j - g + x) * d ** (g - c) * b**y
                    ans[j] = max(ans[j], bound)
    return tuple(ans)


def outer(n, m):
    ans = defaultdict(int)
    for p in range(m, 9):
        for s in range(n + 1):
            for z in range(s + 1):
                if z + p < n or z + p > 8:
                    continue
                l = max(0, n - s - (p - m))
                v = a ** (p + n - s) * b ** (s - z) * d**z
                ans[l] = max(v, ans[l])
    return ans


@lru_cache(None)
def prices(n):
    if n == 0:
        return ((),)
    return tuple(
        (v,) + y for y in prices(n - 1) for v in (1, 2, 4, 8, 16, 32) if not y or v <= y[0]
    )


@lru_cache(None)
def cuts(h):
    if h == 0:
        return [((0,), 0)]
    ans = []
    for p in prices(h + 1):
        # store group masses and prices in units of 1/128
        debt = sum(64 // x for x in p)
        if h >= 2:
            debt += 32 // p[0]
        u = [0]
        for x in p:
            u.append(u[-1] + 64 * x)
        ans.append((tuple(u), debt))
    return ans


@lru_cache(None)
def end(h, w):
    den = 25 * 2**75 * 3**25

    def unit(v):
        assert (v * 128 * den) % 1 == 0
        return int(v * 128 * den)

    values = tuple(map(unit, w)) + (0,) * (h > 0)
    cap = unit(hcap)
    mx = 0
    for prefixes, debt in cuts(h):
        possible = min(cap, min(px * den + val for px, val in zip(prefixes, values, strict=True)))
        mx = max(mx, possible + den * debt)
    return F(mx, 128 * den)


def sumprice(n, m, l):
    Y = t - F(n, 2) - a
    val = []
    for j in range(n + 1):
        for exceptional in range(1 + int(j < n)):
            # Use n-j non-half-price slots and reserve one slot
            # with price at least two when exceptional.
            C = n - j - exceptional
            T = F(j, 2) + C * q + exceptional * q / 2 + q * 2 ** (n - j) / (Y - F(j, 2))
            assert T <= F(n, 2) + e - exceptional * q
            X = t - T - F(m, 2) - a
            z = max(0, l - exceptional)
            for i in range(m + 1):
                # Try every way to distribute the z losses.
                for k in range(z + 1):
                    if i < k or m - i < z - k:
                        continue
                    E = (
                        F(i - k, 2)
                        + q * k
                        + q * (m - i - z + k)
                        + q * (z - k) / 2
                        + q * 2 ** (m - i) / (X - F(i, 2))
                    )
                    val.append(T + E)
    s = max(val)
    assert s <= F(m + n, 2) - l * q + 2 * e
    return s


if __name__ == "__main__":
    hi = (F(0),)
    seen = paid = 0
    for n, m in product(allr, repeat=2):
        for l, v in outer(n, m).items():
            price = None
            for h in allr:
                w = tuple(v * x for x in inner(m, h))
                crude = min(w[0], hcap) + F(n + m + h, 2) + 3 * a
                seen += 1
                if crude < t:
                    continue
                paid += 1
                if price is None:
                    price = sumprice(n, m, l)
                val = price + end(h, w)
                assert val < t
                hi = max(hi, (val, n, m, h, l))
    print("raw rank maxima", seen, "after crude mass check", paid)
    print("largest full bound", *hi)
    print("all below", t)
