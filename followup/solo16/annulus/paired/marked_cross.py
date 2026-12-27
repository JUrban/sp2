"""Independent check using explicit ultraspherical coefficients and substitutions."""

from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import combinations_with_replacement
from pathlib import Path
import json

D = json.loads(Path(__file__).with_name("marked.json").read_text())
assert D["n"] == 3 and D["d"] == 6 and D["denom"] == 10**14
assert D["target"] == 216124000 and D["price"] == 1000
A = D["M"]
V = D["V"]
K = D["denom"]


def schur(w, n):
    assert len(w) == n and all(len(r) == n for r in w)
    assert w == [list(row) for row in zip(*w)]
    while w:
        assert w[0][0] > 0
        w = [[a - F(r[0] * b, w[0][0]) for a, b in zip(r[1:], w[0][1:])] for r in w[1:]]


assert len(A) == 7
schur([[216124 * K // 100] + V] + [[v] + row for v, row in zip(V, A[0])], 9)
for i in range(1, 7):
    schur(A[i], 8 - i % 2)

# A polynomial dictionary is indexed by powers of the two arguments.
one = {(0, 0): F(1)}
x = {(1, 0): F(1)}
y = {(0, 1): F(1)}


def add(*args):
    ans = {}
    for t in args:
        for i, v in t.items():
            ans[i] = ans.get(i, 0) + v
    return {i: v for i, v in ans.items() if v}


def mul(*args):
    t = one
    for p in args:
        if not isinstance(p, dict):
            p = {(0, 0): F(p)}
        s = {}
        for (i, j), v in t.items():
            for (k, l), w in p.items():
                a = (i + k, j + l)
                s[a] = s.get(a, 0) + v * w
        t = s
    return t


def feature(p, a, j):
    if a >= 0:
        return [one if i == a else {} for i in range(j % 2, 8)]
    group = [
        {},
        {},
        {},
        {},
        {},
        one,
        add(mul(2, p, p), mul(-1)),
        add(mul(8, p, p, p, p), mul(-8, p, p), one),
    ]
    if j % 2:
        return [mul(p, q) for q in group[1:]]
    return group


def zonal(j, t, u):
    # C_j^(13/2) divided by C_j^(13/2)(1), homogenized
    def coeff(i):
        z = prod(F(13 + 2 * l, 2) for l in range(j - i))
        return (
            (-1) ** i
            * z
            * 2 ** (j - 2 * i)
            / (factorial(i) * factorial(j - 2 * i) * comb(12 + j, j))
        )

    assert sum(coeff(i) for i in range(j // 2 + 1)) == 1
    return add(*(mul(coeff(i), *([t] * (j - 2 * i) + [u] * i)) for i in range(j // 2 + 1)))


def negative(a, b, d):
    diag = d == 4
    p = mul(a) if a >= 0 else x
    q = mul(b) if b >= 0 else (x if diag else y)
    t = add(mul(F(d, 4)), mul(F(-1, 32), p, q))
    u = mul(add(one, mul(F(-1, 32), p, p)), add(one, mul(F(-1, 32), q, q)))
    ans = {}
    for j in range(7):
        l = feature(p, a, j)
        r = feature(q, b, j)
        f = add(*(mul(-A[j][i][h], v, w) for i, v in enumerate(l) for h, w in enumerate(r)))
        ans = add(ans, mul(zonal(j, t, u), f))
        if j == 0 and diag:
            ans = add(
                ans,
                mul(-K * (F(101, 100) if a < 0 else 1)),
                *(mul(-2 * z, v) for z, v in zip(V, l)),
            )
    return ans


def substitute(poly, dim, l=0, r=1):
    # Substitute (l+r*t)/(1+t) and clear the denominator.
    n = max(a[dim] for a in poly)
    out = {}
    for a, v in poly.items():
        i = a[dim]
        for j in range(i + 1):
            t = comb(i, j) * l ** (i - j) * r**j
            if not t:
                continue
            for k in range(n - i + 1):
                u = list(a)
                u[dim] = j + k
                h = tuple(u)
                out[h] = out.get(h, 0) + t * v * comb(n - i, k)
    return out


def test(poly):
    m, n = map(max, zip(*poly))

    def positive(f):
        return min(f.values()) > 0 and len(f) == (m + 1) * (n + 1)

    if positive(substitute(substitute(poly, 0), 1)):
        return 1
    h = F(1, 2)
    for i in range(2):
        f = substitute(poly, 0, i * h, i * h + h)
        if not n:
            assert positive(f)
        else:
            for j in range(2):
                assert positive(substitute(f, 1, j * h, j * h + h))
    return 4 if n else 2


def main():
    pieces = 0
    for a in range(-1, 5):
        pieces += test(negative(a, a, 4))
    for a, b in combinations_with_replacement(range(-1, 5), 2):
        for d in range(-2, 3):
            if a == -1 and b == 3 and abs(d) == 2:
                continue
            if a == -1 and b == 4 and d:
                continue
            if a >= 0 and (d - F(a * b, 8)) ** 2 > (4 - F(a * a, 8)) * (4 - F(b * b, 8)):
                continue
            pieces += test(negative(a, b, d))
    print("Explicit harmonic formula and Schur complements passed")
    print("Positive coefficients on", pieces, "substitution domains")
    for N in range(2161):
        a = 216124 - 100 * N
        assert a <= (124 if N == 2160 else 224 * (2160 - N))


if __name__ == "__main__":
    main()
