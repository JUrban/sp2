"""Simultaneous character and vacancy tests. Every bound uses rational arithmetic."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import ceil

S = 2**28 * 3**9
delta = Q(1, 200)
target = 16 - delta
half = Q(1, 2)
quarter = Q(1, 4)
three = Q(3, 8)
hiD = Q(15, 32)
hiE = Q(7, 16)
thresholds = [0, Q(64, 5), Q(32, 3), Q(8)]
grid = [Q(2**i, 2) for i in range(6)]


def initial(m):
    return Q(m, 2) + Q(1, 40)


def full(m, g, h, c):
    b = max(2 * m, m + h + g - c)
    return 256 * Q(5, 8) ** g * Q(3, 4) ** (b - 2 * g)


def free(m, g, h, c, u, a):
    # Mass on avoiding a representatives.
    if a > h:
        return Q(0)
    out = 0
    for b in range(max(0, c + a - h), min(a, c) + 1):
        v = Q(13, 18) ** (c - b) * Q(3, 4) ** (h - a - c + b)
        if u:
            v -= Q(1, 3 if c else 2) * Q(1, 2 ** (h - a))
        out = max(out, 2 ** (8 - a) * Q(3, 4) ** m * Q(5, 6) ** (g - c) * v)
    return out


@cache
def multisets(n):
    rows = []
    for xs in combinations_with_replacement(grid, n):
        sums = [0]
        codes = [0]
        for x in xs:
            sums.append(sums[-1] + int(S * x))
            codes.append(codes[-1] + int(S / (4 * x)))
        rows.append((tuple(sums), tuple(codes)))
    return rows


@cache
def inner(m, g, h, c, u, kernel=False, extra=False):
    """Return pairs of minimum E and resulting upper R, largest R first."""
    assert not (kernel and extra)
    n = h + u
    L = min(n, h - m + g + 1 + u)
    top = initial(m)
    base = full(m, g, h, c)
    fs = []
    for j in range(n + 1):
        v = free(m, g, h, c, u, j)
        if extra:
            v *= Q(2, 3)
        v = min(v, base * Q(2, 3) ** j)
        if kernel and j == h:
            v = min(v, thresholds[h])
        fs.append(ceil(v * S))
    ans = {}
    minF = ceil((target - top) * S)
    if fs[0] + S * (2 * n + 1) // 4 < minF:
        return ()
    for prefix, codes in multisets(n):
        debt = codes[-1] + (codes[1] // 2 if u else 0)
        if not extra:
            debt -= (codes[-1] - codes[L]) // 2
        if fs[0] + debt < minF:
            continue
        bound = min(i + j for i, j in zip(fs, prefix))
        if bound + debt >= minF:
            ans[debt] = max(ans.get(debt, 0), bound + debt)
    out = []
    record = -1
    for d, ceiling in sorted(ans.items(), reverse=True):
        if ceiling > record:
            out.append((target - Q(ceiling, S), Q(d, S)))
            record = ceiling
    return tuple(out)


@cache
def outer(m, g, h, c, u, r):
    # First group the sites compatible with a heaviest class.
    U = full(m, g, h, c)
    F = target - initial(m)
    a = F - r
    ceilings = [min(U * Q(3, 5) ** max(0, j - m + g), free(m, g, h, c, u, 0)) for j in range(m + 1)]
    best = 0
    for prefix, codes in multisets(m):
        if any(t + Q(z, S) < a for t, z in zip(ceilings, prefix)):
            continue
        heavy = max((F - Q(z, S)) / 2 ** (m - j) for j, z in enumerate(prefix))
        heavy = max(heavy, a / 2**g)
        best = max(best, Q(codes[-1], S) + quarter / heavy)
    return min(best, initial(m))


def candidates():
    for m in [3, 4, 5]:
        for g in range(1, m + 1):
            for h in range(m - g, 9):
                for c in range(max(0, h + g - 8), min(h - m + g, g) + 1):
                    for u in range(1 + (h > 0)):
                        yield (m, g, h, c, u)


def prices():
    for m in range(3, 6):
        lines = [key for key in candidates() if key[0] == m]
        print("m", m, "tuples", len(lines))
        for g in range(1, m + 1):
            ks = [k for k in lines if k[1] == g]
            to = initial(m)
            R = max((r for k in ks for t, r in inner(*k, extra=True)), default=None)
            if R is not None:
                assert target - to - R > Q(40, 3)
            R0 = max((r for k in ks for t, r in inner(*k)), default=0)
            print(" g", g, "aligned fractional R", R, "R", R0, "A >=", target - to - R0)


def side(p, A):
    return max(0, ((1 - p) * A - 8) / (1 - Q(9, 4) * p))


def one(p, A):
    v = min(A / 2, side(p, A))
    return quarter * (1 / v + 1 / (A - v)) if v else 16


def low(m, g, A, e0, low_p):
    v = min(side(low_p, A), A - 8) if low_p == three else side(low_p, A)
    x = next(x for x in grid if x >= v)
    cap = min(
        (2 * m + 3) / (8 * x),
        (2**g - 1) * (max(one(low_p, A), one(0, A)) if low_p == three else one(low_p, A)),
    )
    if x > half:
        e = Q(1, 40) if e0 >= Q(m, 2) - Q(1, 5) else 2**g * quarter / A
        cap = min(cap, e + (Q(m, 2) - e0 + e) / (2 * x - 1))
    return cap


def roots(g, lattice):
    if lattice == "D":
        return ([Q(0)] if g == 1 else []) + [three] + [hiD, half]
    return [quarter] + [hiE, half]


def choose_r(tiers, E):
    for need, r in tiers:
        if need <= E:
            return r


def box(key, lattice, q, d0, d1, z0, z1):
    """Empty box returns a reason. None denotes a box still to check."""
    m, g, h, c, u = key
    ker = bool(1 <= h <= 3 and c and not u and q < half)
    tiers = inner(*key, kernel=ker)
    e0 = d0 + z0
    e1 = min(d1 + z1, initial(m))
    if e1 < e0:
        return "exterior"
    while True:
        r = choose_r(tiers, e1)
        if r is None:
            return "inner"
        next_e = min(e1, outer(*key, r))
        if next_e < e0:
            return "outer"
        if next_e == e1:
            break
        e1 = next_e
    d1 = min(d1, e1 - z0)
    z1 = min(z1, e1 - d0)
    A = target - e1 - r
    B2 = delta + d1 + Q(7, 16) * (e1 - d1) + three * r
    B3 = 3 * (delta + d1) + Q(5, 4) * (e1 - d1) + r
    if q * A / 6 > B2:
        return "run"
    if q == quarter and A > Q("14.4") - side(q, A) / 32:
        return "factor"
    if g == 1:
        if q < hiE:
            if d0 > one(q, A):
                return "one"
            if q * (A / 6 + side(q, A) / 12) > B2:
                return "fractional"
        if q == 0 and Q(240, 1024) * (A - 8) > delta + d1 + (e1 - d1 + r) / 2:
            return "zero"
        if d0 and q * (A - 2 / d0) / 2 > B2:
            return "one pair"
    lo, hi = (three, hiD) if lattice == "D" else (quarter, hiE)
    mass = low(m, g, A, e0, lo)
    if q < hi:
        if mass < d0:
            return "low"
    else:
        bound = 1 - Q(1, 2**g)
        highcost = A * hi / 2 - B2
        if max(0, d0 - mass) * highcost > bound:
            return "high"
        allcost = d0 * highcost - min(d1, mass) * (hi - lo) * A / 2
        if highcost < 0:
            allcost += (d1 - d0) * highcost
        if lattice == "D":
            allcost -= min(d1, mass, one(0, A)) * lo * A / 2
        if allcost > bound:
            return "combined"

    if lattice == "D":
        # The opposing half used in the exceptional test.
        allow = (
            A <= Q("12.91")
            or (A - Q("6.051")) * (1 + q / 6) + Q(7, 25) * (r + z0 - 1 / (A - 8)) <= 8
        )
        minimum = 0 if allow else (three if three * (10 * A - 128) <= B3 else hiD)
    else:
        minimum = quarter if A <= Q(40, 3) else hiE
    z = ceil(2 * z0)
    w = 0 if u else min(Q(256, 2 ** (h + z)), full(m, g, h, c) * Q(2, 3) ** (h + z) * Q(9, 10) ** c)
    if ker:
        w = min(w, thresholds[h])
    unpaid = max(0, A - w)
    if minimum * unpaid > B3:
        return "odd"
    if q * A / 3 + Q(2, 3) * minimum * unpaid > B3:
        return "extra"
    if q * A / 6 + max(0, minimum + q - half) * unpaid / 6 > B2:
        return "overlap"
    return None


def search(k, lat, q, width=Q(1, 512)):
    m, g, h, c, u = k
    stack = [(Q(0), initial(m), Q(0), Q(m - g, 2), 0)]

    while stack:
        d0, d1, z0, z1, t = stack.pop()
        why = box(k, lat, q, d0, d1, z0, z1)
        if why:
            yield t, why, ()
        elif max(d1 - d0, z1 - z0) <= width:
            yield t, "open", (d0, d1, z0, z1)
        elif d1 - d0 > z1 - z0:
            x = (d0 + d1) / 2
            stack.extend([(d0, x, z0, z1, t + 1), (x, d1, z0, z1, t + 1)])
        else:
            x = (z0 + z1) / 2
            stack.extend([(d0, d1, z0, x, t + 1), (d0, d1, x, z1, t + 1)])


def run(width=Q(1, 512), stop=True):
    counts = Counter()
    tally = Counter()
    seen = set()
    for k in candidates():
        for lat in ["D", "E"]:
            for q in roots(k[1], lat):
                for level, why, v in search(k, lat, q, width):
                    counts[why] += 1
                    m, g, h, c, u = k
                    tally[m, g] += 1
                    if why == "open" and (k, lat, q) not in seen:
                        seen.add((k, lat, q))
                        print("OPEN", k, lat, q, "dz box", *[str(x) for x in v], flush=True)
                        if stop:
                            break
    print(sorted(counts.items()))
    print(sorted(tally.items()))
    return seen


if __name__ == "__main__":
    prices()
    assert not run()
