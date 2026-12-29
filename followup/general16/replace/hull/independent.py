"""Independent replay with Python integers. Run python3 -IS independent.py.

Use Gegenbauer sums in place of three-term recurrences, and dyadic
rectangles in place of the search trapezoids. No other module of this
project is imported.
"""

from pathlib import Path
from math import factorial as fac, comb, prod, lcm
from fractions import Fraction as F
import json
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")


def blocks(deg):
    # coefficients of the modular forms divided out of the three sums
    if deg == 0:
        return [(-1, 1, 0), (-1, 0, 1)]
    if deg < 8:
        return [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    i = (deg - 8) // 2
    b = 24 * i - 16
    c = 88 - 16 * 24 * i + 24 * i + 576 * comb(i, 2)
    if i < 2:
        return [(-b, 1, 0), (-c, 0, 1)]
    d = -8 + 24 * (i - 2)
    return [(b * d - c, -d, 1)]


def gegen(n, m):
    # n! C_n^(m/2) with the other variable at power i
    for i in range(n // 2 + 1):
        top = (-1) ** i * fac(n) * prod(m + 2 * h for h in range(n - i))
        bot = fac(i) * fac(n - 2 * i) * 2**i
        assert top % bot == 0
        yield n - 2 * i, i, top // bot


@lru_cache(None)
def basis(n, j, D):
    H = {}
    for a, h, k in gegen(n - j, 14 + 2 * j):
        for b, f, t in gegen(j, 13):
            for i in range(f + 1):
                p = a + 2 * i, b
                H[p] = H.get(p, 0) + k * t * D ** (h + f - i) * comb(f, i) * (-1) ** i
    return H


@lru_cache(None)
def convert(n, i, lo, hi):
    # Signed integer controls, scaled up by n!
    return [
        fac(k)
        * fac(n - k)
        * sum(
            comb(i, j) * lo ** (i - j) * hi**j * comb(n - i, k - j)
            for j in range(max(0, k - n + i), min(i, k) + 1)
        )
        for k in range(n + 1)
    ]


def initial(D, J, data):
    P = [[0] * J for _ in range(15)]
    pos = 0
    for n in range(0, 15, 2):
        for c in blocks(n):
            for j in range(min(n + 1, J)):
                scale = data[pos] * c[D // 2 - 2] * ({4: 4320, 6: 61440, 8: 522720}[D] if n else 1)
                pos += 1
                for (a, b), v in basis(n, j, D).items():
                    assert a + b <= n and (a + b) % 2 == 0
                    P[a][b] += scale * v
    assert pos == len(data)
    T = [
        [sum(z * convert(J - 1, j, -3, 3)[b] for j, z in enumerate(row)) for b in range(J)]
        for row in P
    ]
    return [
        [sum(T[i][b] * convert(14, i, 0, 3)[k] for i in range(15)) for b in range(J)]
        for k in range(15)
    ]


def split(row):
    # de Casteljau at one half, keeping the input denominator times 2^n
    n = len(row) - 1
    L = []
    R = []
    while row:
        L.append(row[0] << n)
        R.append(row[-1] << n)
        row = [a + b for a, b in zip(row, row[1:])]
        n -= 1
    return L, R[::-1]


S = 1 << 34


def region(box, D):
    l, r, u, v = box
    cu, du = 2 * u / (1 + u * u), (1 - u * u) / (1 + u * u)
    cv, dv = 2 * v / (1 + v * v), (1 - v * v) / (1 + v * v)
    reach = (r / 2 if D == 4 else max((D - 4) / l + l, (D - 4) / r + r) / 2 if l else F(4)) + F(
        1, 200
    )

    def test(a, b, z):
        t = lcm(a.denominator, b.denominator, z.denominator)
        A, B, C = int(a * t), int(b * t), int(z * t) * S
        return lambda x, y, h: A * (x if A >= 0 else y) + B * h > C

    # Inputs give the two ends of the first interval and the lower end of the second.
    # If a fixed vector has strictly positive projection on the endpoint directions,
    # its smallest projection on their short circular arc is attained at one of them.
    first = test(1, 0, reach)
    end1 = test(cu, du, r * (cu + F(1, 100)))
    end2 = test(cv, dv, r * (cv + F(1, 100)))
    # At any fixed coordinate pair the smallest dot product on that arc might
    # be negative. Use independent componentwise bounds for the tilted test.
    near = test(4 * l + cu, min(du, dv), 2 * D)
    far = test(4 * l + cu, 1 if u <= 0 <= v else max(du, dv), 2 * D)

    def outside(x, y, h, k):
        if x * x + max(h, -k, 0) ** 2 > D * S * S:
            return True
        if (near if h >= 0 else far)(x, y, h):
            return True
        return first(x, y, h) and end1(x, y, h) and end2(x, y, h)

    return outside


def check_one(box, D, J, data):
    outside = region(box, D)
    stack = [(0, 3 * S, -3 * S, 3 * S, initial(D, J, data), 0)]
    total = depth = 0
    while stack:
        x, y, h, k, T, s = stack.pop()
        total += 1
        depth = max(depth, s)
        if outside(x, y, h, k) or all(max(row) < 0 for row in T):
            continue
        assert min(y - x, k - h) >= 2, (box, D, x, y, h, k)
        if y - x > k - h:
            l, r = zip(*(split(row) for row in zip(*T)))
            m = (x + y) // 2
            assert x + y == 2 * m, (box, D, x, y, h, k)
            stack.append((x, m, h, k, list(zip(*l)), s + 1))
            stack.append((m, y, h, k, list(zip(*r)), s + 1))
        else:
            l, r = zip(*(split(row) for row in T))
            m = (h + k) // 2
            assert h + k == 2 * m, (box, D, x, y, h, k)
            stack.append((x, y, h, m, l, s + 1))
            stack.append((x, y, m, k, r, s + 1))
    return total, depth


def one(z):
    box, record = z
    a, b, u, v = box
    if record == ["outside"]:
        assert a * a + F(1, 16) + min(a * e / (1 + e * e) for e in [u, v]) > 3 and u >= 0
        return 0, 0
    J, _, _, data = record
    assert J in (6, 8) and all(type(i) is int for i in data)
    nums, ds = zip(*(check_one(box, D, J, data) for D in (4, 6, 8)))
    return sum(nums), max(ds)


def main(jobs):
    rows = []
    for t in Path(__file__).with_name("data.jsonl").read_text().splitlines():
        p, *z = json.loads(t)
        q = tuple(map(F, p))
        a, b, u, v = q
        assert F(0) <= a < b <= F(7, 4) and F(-1, 192) <= u < v <= F(1)
        rows.append((q, z))
    cuts = sorted({F(0), F(7, 4)} | {j for (a, b, u, v), z in rows for j in (a, b)})
    for l, r in zip(cuts, cuts[1:]):
        y = F(-1, 192)
        for u, v in sorted((u, v) for (a, b, u, v), z in rows if a <= l and b >= r):
            assert u == y
            y = v
        assert y == 1
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(jobs) as pool:
            result = list(pool.map(one, rows))
    else:
        result = [one(x) for x in rows]
    n, d = zip(*result)
    print("Parameter regions", len(n), "excluded directly", n.count(0))
    print("Dyadic rectangles visited", sum(n), "maximum depth", max(d))
    print("PASS")


if __name__ == "__main__":
    import sys

    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
