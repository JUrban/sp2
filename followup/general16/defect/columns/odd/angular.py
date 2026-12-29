"""Three radii with odd squared length. Primary calculation in FLINT and Arb."""

import sys, json
from math import comb
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx

here = Path(__file__).resolve().parent
ann = here.parents[3] / "solo16/annulus"
sys.path.insert(0, str(ann / "six"))
sys.path.insert(0, str(ann / "wide"))
from verify import basis, expansion, sturm, x
from ends import area, data as old

ctx.prec = 144
S = (11, 13, 15)
rec = json.loads((here / "angular.json").read_text())
table = rec["Q"]
assert len(table) == 3 and all(len(row) == 4 for row in table)


def polyn(row, scale):
    return sum(Q(w, scale * 64**j) * x ** (2 * j) for j, w in enumerate(row))


func = {s: polyn(row, 10**14) for s, row in zip(S, table, strict=True)}


def price(s, u):
    return max(0, func[s](u)) if s in S else Q(0)


def upper_area(s):
    d = A(s).sqrt()
    r = A("3.38")
    a = (2 - (d - r) ** 2) / (2 * r * d)
    assert 0 < a < 1
    z = A(0)
    for j in range(5):
        coefficient = Q(1)
        for k in range(j):
            coefficient *= Q(2 * k - 13, 4 * (k + 1))
        z += 4 * A(coefficient) * a**j / ((15 + 2 * j) * (17 + 2 * j))
    return A(2) ** 20 * A(2).sqrt() * d * r * a**8 * a.sqrt() * z / (A.pi() * comb(14, 7))


def radial():
    B = basis(1, 6)
    b = [1, 0, Q(765, 11), 0, 680, 0, Q(15504, 11)]
    for s in S:

        def cost(f):
            terms = P([a * (16 * s) ** (j // 2) for j, a in enumerate(f)])
            coeff = expansion(terms)
            assert all(v == 0 for v in coeff[1::2])
            err = Q(0)
            for l in (2, 4, 6):
                g = sum(c * Q(4, 5) ** (i // 2) for i, c in enumerate(B[l]))
                d = comb(l + 15, 15) - comb(l + 13, 15)
                err += coeff[l] ** 2 / (b[l] * d * g**2)
            return coeff[0], err

        c, e = cost(func[s])
        a, b0 = cost(polyn(old[(s - 10) * 16], 10**12))
        lo = area(A(s), "3.38")
        hi = upper_area(s)
        assert lo > 0 and hi > lo
        assert A(c) < 2200 * lo
        assert A(c) - A(e) / (24 * 4320 * lo) > A(a) - A(b0) / (24 * 4320 * hi)
        print("Dominates old row at", s)


def caps():
    for a, top, level in [(6, 5000, 80), (8, 290, 98)]:
        row = rec[str(a)]
        base = json.loads(
            (ann / ("segments/caps.json" if a == 6 else "paired/count.json")).read_text()
        )
        base = base[0] if a == 6 else base
        assert len(row) == len(base) and base[0] == 10000 and min(base) >= 0
        assert all(w or not b for w, b in zip(base, row))
        y = P([0])
        value = Q(0)
        for k, (b, w, L) in enumerate(zip(row, base, basis(1, len(row) - 1), strict=True)):
            if w:
                y += Q(b, 10**7) * sum(c * x**l / (4 * a) ** (l // 2) for l, c in enumerate(L))
                value += Q(b * b * (4 * a if k % 2 else 1), 10**10 * w)
        assert (
            Q(sum(base), 10000) * A(top) * (A(row[0]) / 10**7 + A(value).sqrt())
            < 4320 * 1000 * level
        )
        start = Q(4899, 1000) if a == 6 else Q(5657, 1000)
        assert start**2 > 4 * a
        sturm(y, -start, Q(a - 12, 2))
        for s in [4, 6, 8, 10, 11, 12, 13, 14, 15]:
            assert y(Q(a + 4 - s, 2)) * top > 10**6 * price(s, s + 4 - a)
        print("Cap cost below", level, "thousandths for squared norm", a)
    for s in S:
        assert price(s, s) < Q(85, 10000)


def upper(f, lo, hi):
    # Bernstein on the indicated interval for the polynomial in the raw product
    y = f(lo + x * (hi - lo))
    d = y.degree()
    return max(sum(y[j] * Q(comb(k, j), comb(d, j)) for j in range(k + 1)) for k in range(d + 1))


W = json.loads((ann / "coefficients.json").read_text())
assert W["a_1000"] == 965
weights = W["W_10000"]
assert min(weights) == weights[0] == 0


def transfer(s, u):
    # s a lower bound on squared length, u an upper bound on absolute projection variable
    d = A(s).sqrt()
    p = (A(u) / (2 * d) - A(".965")).max(A(0))
    h = 2500000 * (-A("5.44") * d).exp() / (d**7 * d.sqrt())
    return A(".275001") * h * sum(c * p**j for j, c in enumerate(weights)) / 10000


def lines():
    def test(a, lo, hi, discrete, depth=0):
        use = [j for j in [-1, 0, 1] if a + 4 * j * j + j * lo in S] if discrete else [0]
        if not use:
            return 0
        assert all(j == 0 or lo == hi for j in use)
        val = A(2) / 10**12
        for j in use:
            s = a + 4 * j * j + j * lo
            val += A(upper(func[s], lo + 8 * j, hi + 8 * j)) if lo < hi else A(func[s](lo + 8 * j))
        for j in [-3, -2, -1, 1, 2, 3]:
            t = a + 4 * j * j + min(j * lo, j * hi)
            if t >= 16:
                val += transfer(t, max(abs(8 * j + lo), abs(8 * j + hi)))
            else:
                assert discrete
        if val < (A(".000248") if a == 8 else 0):
            return 1
        assert not discrete and depth < 24, (a, lo, hi, val)
        mid = (lo + hi) / 2
        return test(a, lo, mid, False, depth + 1) + test(a, mid, hi, False, depth + 1)

    count = 0
    for a in [8, 10, 11, 12, 13, 14, 15]:
        for b in range(5):
            if a + 4 - b in [7, 9]:
                continue
            count += test(a, Q(b), Q(b), True)
    print("Complete progressions, isolated", count)
    for a in [13, 15]:
        print("Complete progressions, intervals at", a, test(a, Q(0), Q(a - 12), False))


def broken():
    for a in range(10, 16):
        for j, b in [(1, 15), (2, 28)]:
            fee = 4320 * area(A(a), "2.90") * b / 1000
            if a in S:
                for k in range(32):
                    assert A(upper(func[a], Q(k, 8), Q(k + 1, 8))) < fee
            for u in range(-4, 5):
                assert A(price(a, u) + j * price(a + 4 - u, 8 - u)) < fee
    print("Near and omitted terms passed")

    def far(a, l, h, dep=0):
        # t=distance squared to the unoccupied site
        if (a + 4 - h) ** 2 > 16 * a:
            return 0
        t = A(l).union(A(h))
        fee = (
            28 * area(A(a), "2.90")
            + 8 * area(t, "1.55")
            + 140 * area(t, "2.30")
            + 60 * area(t, "2.45")
        )
        if A(upper(func[a], a + 4 - h, a + 4 - l)) < 4320 * fee / 1000:
            return 1
        assert dep < 25, (a, l, h, fee)
        m = (l + h) / 2
        return far(a, l, m, dep + 1) + far(a, m, h, dep + 1)

    for a in S:
        print("Far terms at", a, far(a, Q(1), Q(a)))
    result = Q(17 + 80 + 147 + 28 + 15 + 8 + 140 + 60, 1000) + Q(5 * 55 * 66 * 41, 1000 * 4320)
    assert result * (1 + Q(1, 10**13)) < Q(68, 100)
    print("Total endpoint upper bound before reversal", result)


if __name__ == "__main__":
    assert __debug__
    radial()
    caps()
    lines()
    broken()
