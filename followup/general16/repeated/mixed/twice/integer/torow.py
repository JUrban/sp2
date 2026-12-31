"""Test the large row. Binary capacities have the 2/3 factor throughout.
Vacancy and phase-operator estimates use actual masses. Adapted from cover.py.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import ceil

S = 2**30 * 3**11 * 25
scale = Q(2, 3)
delta = Q(2, 5)
target = 16 - delta
half = Q(1, 2)
quarter = Q(1, 4)
three = Q(3, 8)
hiD = Q(15, 32)
hiE = Q(7, 16)
thresholds = [0, Q(64, 5), Q(32, 3), Q(8)]
grid = [Q(2**i, 2) for i in range(7)]


def initial(m, wide=False):
    return scale * (Q(m + 1, 2) + (Q(1, 4) if wide else 0))


def full(m, g, h, c):
    b = max(2 * m, m + h + g - c)
    return scale * 256 * Q(5, 8) ** g * Q(3, 4) ** (b - 2 * g)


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
    return out * scale


@cache
def multisets(n):
    rows = []
    for xs in combinations_with_replacement(grid, n):
        sums = [0]
        codes = [0]
        for x in xs:
            sums.append(sums[-1] + int(S * scale * x))
            codes.append(codes[-1] + int(S * scale / (4 * x)))
        rows.append((tuple(sums), tuple(codes)))
    return rows


@cache
def inner(m, g, h, c, u, kernel=False, extra=False, wide=False):
    """Return pairs of minimum E and resulting upper R, largest R first."""
    assert not (kernel and extra)
    n = h + u
    L = min(n, h - m + g + 1 + u)
    top = initial(m, wide)
    fs = []
    for j in range(n + 1):
        v = free(m, g, h, c, u, j)
        if extra:
            v *= Q(2, 3)
        if kernel and j == h:
            v = min(v, thresholds[h])
        assert (v * S).denominator == 1
        fs.append(int(v * S))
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


def candidates(allm=False):
    for m in range(9) if allm else range(1, 6):
        for g in range(0 if allm else 1, m + 1):
            for h in range(m - g, 9):
                for c in range(max(0, h + g - 8), min(h - m + g, g) + 1):
                    for u in range(1 + (h > 0)):
                        yield (m, g, h, c, u)


def prices():
    worst = {}
    for key in candidates(True):
        m, g, h, c, u = key
        for extra in (False, True):
            for need, r in inner(*key, extra=extra, wide=True):
                assert m <= 5
                lower = target - initial(m, True) - r
                assert lower > Q(40, 3)
                worst[m] = min(worst.get(m, 16), lower)
    print("preliminary lower A by rank", *sorted(worst.items()))
    for m in range(6):
        assert scale * 2**m / (4 * (target - initial(m, True))) < half


def side(p, A):
    return max(0, ((1 - p) * A - 8) / (1 - Q(9, 4) * p))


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
    r = choose_r(tiers, e1)
    if r is None:
        return "inner"
    d1 = min(d1, e1 - z0)
    A = target - e1 - r
    B2 = delta + d1 + Q(7, 16) * (e1 - d1) + three * r
    B3 = 3 * (delta + d1) + Q(5, 4) * (e1 - d1) + r
    if q * A / 6 > B2:
        return "run"
    if q == quarter and A > Q("14.4") - side(q, A) / 32:
        return "factor"
    if q == 0 and Q(240, 1024) * (A - 8) > delta + d1 + (e1 - d1 + r) / 2:
        return "zero"
    lo, hi = (three, hiD) if lattice == "D" else (quarter, hiE)
    x = next(x for x in grid if x * scale >= min(side(lo, A), A - 8))
    mass = scale * (2 * m + 3) / (8 * x)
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
            allcost -= min(d1, mass, Q(1, 10)) * lo * A / 2
        if allcost > bound:
            return "combined"

    if lattice == "D":
        # The opposing half used in the exceptional test.
        allow = (
            A <= Q("12.91")
            or (A - Q("6.051")) * (1 + q / 6) + Q(7, 25) * (r + z0 - 1 / (A - 8)) <= 8
        )
        minimum = 0 if allow else three
    else:
        minimum = quarter if A <= Q(40, 3) else hiE
    z = ceil(2 * z0 / scale)
    w = 0 if u else full(m, g, h, c) * Q(2, 3) ** (h + z) * Q(9, 10) ** c
    if ker:
        w = min(w, thresholds[h])
    unpaid = max(0, A - w)
    if q * A / 3 + Q(2, 3) * minimum * unpaid > B3:
        return "extra"
    if q * A / 6 + max(0, minimum + q - half) * unpaid / 6 > B2:
        return "overlap"
    return None


def search(k, lat, q, width=Q(1, 512)):
    m, g, h, c, u = k
    stack = [(Q(0), initial(m), Q(0), scale * Q(m - g, 2), 0)]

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


def run():
    counts = Counter()
    cases = tup = 0
    depth = 0
    for k in candidates():
        tup += 1
        for lat in ["D", "E"]:
            for q in roots(k[1], lat):
                cases += 1
                for level, why, v in search(k, lat, q, Q(1, 512)):
                    assert why != "open", (k, lat, q, v)
                    counts[why] += 1
                    depth = max(depth, level)
    print("rotation tuples, cases, depth, cells", tup, cases, depth, sum(counts.values()))
    print("reasons", sorted(counts.items()))


def aligned():
    cases = 0
    bounds = {}
    for m in range(6):
        for h in range(m, 9):
            for u in range(1 + bool(h)):
                z = scale * m / 2
                r = choose_r(inner(m, 0, h, 0, u), z)
                if r is None:
                    continue
                cases += 1
                a = target - z - r
                B3 = 3 * delta + r + Q(5, 4) * z
                assert Q("14.051") + 2 * r / 3 + 17 * z / 24 + 1 / (3 * (a - 8)) < target
                assert three * (10 * a - 128) > B3
                assert three * a > B3
                # A nonempty common even kernel forces a universal label.
                if u:
                    continue
                if m == h:
                    r = min(r, m * scale / 4)
                a = target - z - r
                B3 = 3 * delta + r + Q(5, 4) * z
                w = a - B3 / hiE
                if m == 0 and h == 1:
                    w = max(w, a - 2 * (delta + three * r) / hiE)
                assert w > scale * 8
                i = h + m
                if i <= 4:
                    assert w > 8
                    if i == 2:
                        assert w >= Q(32, 3)
                    if i == 1:
                        assert w >= Q(64, 5)
                    bounds[m, h] = w
    print("aligned cases", cases)
    for k, v in sorted(bounds.items()):
        print("mass exceeds", k, v)
    assert Q(17, 32) * (target - scale / 2) > 8


if __name__ == "__main__":
    prices()
    run()
    aligned()
