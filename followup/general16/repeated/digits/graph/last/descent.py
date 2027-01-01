"""Integer proof by downward induction on lattice determinants.

All masses except sine costs are stored in thousandths. Costs c(k)
are stored in units of 1/3000. No external files or solvers.
"""

from math import isqrt
from fractions import Fraction as Q
import sys

if not __debug__:
    sys.exit("Run with assertions enabled")

m = 31960
limit = 52**2
cut = 5000


def capacity(n, d):
    """Ceiling of n / sqrt(d)."""
    return isqrt((n * n - 1) // d) + 1


def ceilbound(d):
    k = 1 + isqrt(255 // d)
    if d in (8, 12, 17):
        return {8: 8, 12: 6, 17: 5}[d]
    if 29 <= d <= 40:
        return 4
    if 65 <= d <= 87:
        return 3
    return k


def costs():
    c = {2: 3000, 3: 3465, 4: 4245, 5: 5112}
    assert Q(c[3], 3000) ** 2 >= Q(4, 3)
    assert Q(c[4], 3000) ** 2 >= 2
    # c^2 >= 8/(5-sqrt(5))
    v = Q(c[5], 3000) ** 2
    assert 5 * v > 8 and (5 * v - 8) ** 2 >= 5 * v * v
    out = {}
    for d in range(1, limit + 1):
        if d % 4 >= 2:
            continue
        w = 0
        for k in range(2, isqrt(d) + 1):
            t, r = divmod(d, k * k)
            if r == 0 and t in out:
                w = max(w, c.get(k, 1000 * k) + out[t])
        out[d] = w
    return out


price = costs()


def ok(h, y, M, C):
    # h > M. Test h*y/(3*10^6) >= 1 + (2 + sqrt(v))^2.
    if h <= M or y <= 0:
        return False
    if 3 * M <= 2 * h:
        p, q = 9, 2
    else:
        p, q = h * h, M * (h - M)
    v = p * (C - h)
    z = q * h
    assert v >= 0 and z > 0
    d = (h * y - 15000000) * z - 3000000 * v
    return d >= 0 and d * d >= 16 * v * z * 3000000**2


def table(b):
    out = {}
    counts = [0, 0, 0]
    for d, c in reversed(price.items()):
        C = capacity(256000, d)
        n = max(2, ceilbound(d))
        cap = min(b, C, capacity(512000, d * n * n))
        y = 3 * (m - b) - c
        u = min(cap, capacity(192000, d)) if y >= 0 else cap
        M = max([cut] + [out[d * k * k] for k in range(2, isqrt(limit // d) + 1)])
        if M < u and ok(u, y, M, C):
            a = M
            while a + 1 < u:
                h = (a + u) // 2
                if ok(h, y, M, C):
                    u = h
                else:
                    a = h
            assert ok(u, y, M, C)
            counts[2] += 1
        else:
            counts[int(u < cap)] += 1
        out[d] = u
    return out, counts


if __name__ == "__main__":
    assert limit * cut**2 >= 256000**2
    a = 10250
    print("b Hmax H1 H4 H9 H16 H25 H64 cap high energy")
    for b in (12000, 16000, 22000, 26000, 27200, 27700, 27900, 27960, 28960):
        H, count = table(b)
        print(b, max(H.values()), *[H[d] for d in (1, 4, 9, 16, 25, 64)], *count)
        if b < 28960:
            assert max(H.values()) < a, (b, a, max(H.values()))
            a = b
        else:
            assert a == 27960 and max(v for d, v in H.items() if d not in (1, 4, 16)) <= 25600
            print("Other maximum", max(v for d, v in H.items() if d not in (1, 4, 16)))
    print("Determinants per row", len(H))
