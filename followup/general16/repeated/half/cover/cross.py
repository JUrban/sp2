"""Independent check in (total exterior, aligned) coordinates.

No imported code or certificates. Enumerate the actual lengths of the price
lists. Instead of the rearrangement formula, sum over all remaining words
after sorting the weights on the two overlapping sets of coordinates.
"""

from fractions import Fraction as F
from collections import Counter
from math import ceil
from functools import lru_cache
from itertools import product


def memo(fn):
    return lru_cache(None)(fn)


P = F(3199, 200)
s = F(3, 4)
t = F(2, 3)
limit = {1: F(64, 5), 2: F(32, 3), 3: F(8)}
prices = tuple(F(1 << j, 2) for j in range(6))
log = Counter()


def lists(n, start=0, past=()):
    if len(past) == n:
        yield past
        return
    for i in range(start, len(prices)):
        yield from lists(n, i, past + (prices[i],))


@memo
def word_sum(r, d, u, c):
    # d directions independent even modulo all the rotations.
    # r paired coordinates run through an affine permutation.
    values = [t ** sum(bits) for bits in product(range(2), repeat=r)]
    total = 0
    values.sort(reverse=True)
    for a in product(range(2), repeat=d):
        other = [F(1, 2) ** sum(a) * z for z in values]
        if u and not any(a):
            other[0] = t if c else F(1, 2)
            other.sort(reverse=True)
        total += sum(x * y for x, y in zip(values, other))
    return total / F(2 ** (d + r))


@memo
def charts(m, h, g, c, u):
    bounds = []
    for a in range(h + 1):
        possible = []
        for r in range(c + 1):
            # c-r common dimensions were removed by the conditions.
            d = h - a - r
            if d < 0 or c - r > a:
                continue
            val = F(2 ** (8 - a)) * s**m * F(5, 6) ** (g - c)
            possible.append(val * word_sum(r, d, u, c))
        bounds.append(max(possible))
    return bounds + [F(0)]


@memo
def inner(k, flavor):
    m, h, g, c, u = k
    answer = {}
    # Flavor 0 ordinary, 1 fractional aligned witness, 2 small kernel bound.
    cap = charts(*k)
    if flavor == 1:
        cap = [x * t for x in cap]
    if flavor == 2:
        cap = [min(z, limit[h]) if j == h else z for j, z in enumerate(cap)]
    earliest = P - F(m, 2) - F(1, 40)
    allowance = h - m + g + 1 + int(u)
    if cap[0] + F(h + u, 2) + F(1, 4) < earliest:
        return ()

    # Try all actual lengths. Stop a branch when even the largest possible
    # tail cannot restore feasibility. Sorted costs are prefix sums.
    def grow(n, j, first, remain, bound, paid, debit):
        if j == n:
            if debit + bound >= earliest:
                answer[debit] = max(answer.get(debit, 0), bound + debit)
            return
        for ip in range(first, len(prices)):
            x = prices[ip]
            c0 = F(1, 4) if j < allowance or flavor == 1 else F(1, 8)
            if j == 0 and u:
                c0 += F(1, 8)
            d = debit + c0 / x
            a = min(bound, cap[j + 1] + paid + x)
            if d + a + F(remain - 1, 4) / x >= earliest:
                grow(n, j + 1, ip, remain - 1, a, paid + x, d)

    for n in range(int(h > 0), h + u + 1):
        grow(n, 0, 0, n, cap[0], F(0), F(0))
    return sorted(((d, P - top) for d, top in answer.items()), reverse=True)


def potential(k):
    m, h, g, c, u = k
    # At least m+h-g-c order-two factors besides g of order four.
    return F(256) * F(5, 8) ** g * s ** (m + h - g - c)


@memo
def outer(k):
    m, h, g, c, u = k
    f = P - F(m, 2) - F(1, 40)
    cap = potential(k)
    va = [cap * F(3, 5) ** max(0, g - m + j) for j in range(m + 1)]
    vv = []
    for n in range(m + 1):
        for row in lists(n):
            seen = F(0)
            a = f / 2**m
            entry = f - cap
            for j, x in enumerate(row, 1):
                seen += x
                a = max(a, (f - seen) / 2 ** (m - j))
                entry = max(entry, f - seen - va[j])
            upper = F(1, 4) / a + sum(1 / (4 * x) for x in row)
            vv.append((entry, upper))
    return tuple(vv)


@memo
def possible(k, mode):
    # Project the two lists to possible intervals of E at each upper R.
    m, h, g, c, u = k
    out = []
    for debit, lo in inner(k, mode):
        hi = max((e for b, e in outer(k) if b <= debit), default=F(-1))
        if hi >= lo and hi >= 0:
            out.append((debit, lo, hi))
    return tuple(out)


def low_limit(k, small, A, e):
    m, h, g, c, u = k
    if small == F(1, 4):
        v = (12 * A - 128) / 7  # ((3/4)A-8) * 16/7
    else:
        v = min(4 * A - F(256, 5), A - 8)
    x = next(x for x in prices if x >= v)
    val = F(2 * m + 3, 8) / x
    if x > F(1, 2):
        bad = F(2**g, 4) / A
        val = min(val, (F(m, 2) + 2 * x * bad - e) / (2 * x - 1))
    return val


def prove(k, D16, q, E0, E1, Z0, Z1):
    m, h, g, c, u = k
    smallH = c > 0 and not u and h <= 3 and q < F(1, 2)
    if E1 < Z0:
        return True
    minimum = max(E0, Z0)
    # Choose the largest allowed debit and a common upper bound for
    # all intervals intersecting this box.
    rows = [
        (d, min(E1, y)) for d, x, y in possible(k, 2 if smallH else 0) if x <= E1 and y >= minimum
    ]
    if not rows:
        return True
    R = max(d for d, e in rows)
    top = max(e for d, e in rows)
    a = P - top - R
    d1 = top - Z0
    d0 = max(F(0), minimum - Z1)
    assert a >= F("12.9")
    H = F(1, 200) + top + F(3, 8) * R - F(9, 16) * Z0
    J = F(3, 200) + 3 * top + R - F(7, 4) * Z0
    if a * q > 6 * H:
        return True
    if q == F(1, 4) and a > F(72, 5) - (12 * a - 128) / 224:
        return True
    if q == 0 and 15 * (a - 8) > 64 * (F(1, 200) + top + (R - Z0) / 2):
        return True

    low, high = (F(3, 8), F(15, 32)) if D16 else (F(1, 4), F(7, 16))
    lmax = min(d1, low_limit(k, low, a, minimum))
    if q <= low:
        if lmax < d0:
            return True
    else:
        zmax = min(lmax, F(1, 10)) if D16 else 0
        # The least possible linear charge fills zero characters first,
        # then low characters. Minimize over the possible D interval.
        allowed = 1 - F(1, 2**g)
        if (d0 - lmax) * max(0, a * high / 2 - H) > allowed:
            return True

        def exact(d):
            L = min(d, lmax)
            return a / 2 * ((d - L) * high + (L - min(zmax, d)) * low) - H * d

        ends = [d0, d1] + [x for x in (lmax, zmax) if d0 < x < d1]
        if min(map(exact, ends)) > allowed:
            return True

    if D16:
        price = F(0)
        if a > F("12.91"):
            above = a - F("6.051")
            if above * (1 + q / 6) + F(7, 25) * (R + Z0 - 1 / (a - 8)) > 8:
                price = low
    else:
        price = high if 3 * a > 40 else low
    w = potential(k) * t ** (h + ceil(2 * Z0)) * F(9, 10) ** c
    if u:
        w = 0
    elif smallH:
        w = min(w, limit[h])
    unpaid = max(0, a - w)
    return (
        3 * J < q * a + 2 * price * unpaid or 6 * H < q * a + max(0, q + price - F(1, 2)) * unpaid
    )


def verify(k, D16, q):
    # Ternary splitting of E or Z. No sample points.
    m, h, g, c, u = k
    todo = [(F(0), F(m, 2) + F(1, 40), F(0), F(m - g, 2), 0)]
    depth = leaves = 0
    while todo:
        a, b, v, w, t0 = todo.pop()
        if prove(k, D16, q, a, b, v, w):
            leaves += 1
            depth = max(depth, t0)
            continue
        assert t0 <= 22, (k, D16, q, a, b, v, w)
        if b - a >= w - v:
            step = (b - a) / 3
            todo.extend((a + i * step, a + (i + 1) * step, v, w, t0 + 1) for i in range(3))
        else:
            step = (w - v) / 3
            todo.extend((a, b, v + i * step, v + (i + 1) * step, t0 + 1) for i in range(3))
    return depth, leaves


def main():
    nd = ne = cases = tup = deep = 0
    for m in [5, 4, 3]:
        for g in range(m, 0, -1):
            rr = set()
            for h, c, u in product(range(9), range(9), [False, True]):
                if u and not h:
                    continue
                if c > min(g, h) or h + g - c > 8 or h + g - c < m:
                    continue
                k = m, h, g, c, u
                tup += 1
                for debit, _ in inner(k, 1):
                    assert P - F(m, 2) - F(1, 40) - debit > F(40, 3)
                for debit, _ in inner(k, 0):
                    rr.add(debit)
                for D16, possibleq in [(False, [8, 14, 16]), (True, [0, 12, 15, 16])]:
                    for i in possibleq:
                        if i == 0 and g > 1:
                            continue
                        cases += 1
                        depth, n = verify(k, D16, F(i, 32))
                        if D16:
                            nd += n
                        else:
                            ne += n
                        deep = max(deep, depth)
            print("m", m, "g", g, "max R", max(rr))
    print(
        "checked",
        tup,
        "tuples",
        cases,
        "root cases",
        "D leaves",
        nd,
        "E leaves",
        ne,
        "max depth",
        deep,
    )


if __name__ == "__main__":
    main()
