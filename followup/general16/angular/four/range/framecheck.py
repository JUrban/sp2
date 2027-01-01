"""Exact endpoint-polynomial tests for a truncated moment functional."""

import sys
from functools import cache
from math import lcm


from law import Law, combine, moment, product
from descent import exact, indices


def small(L, strict=True):
    Y = L.Y
    N = L.N
    t, u, v = L.vars[:3]
    R = combine

    def series(n, d, x, F):
        # (n-2)_h times the normalized polynomial, homogenized by F.
        P, G = {}, {0: 1}
        for h in range(d + 1):
            yield G
            if h < d:
                H = R({}, product(x, G), 2 * h + n - 2)
                H = R(H, product(F, P), -h * (h + n - 3))
                P, G = G, H

    a = 1
    for h, G in enumerate(series(16, L.d, {t: 1}, {0: 1})):
        assert a == sum(G.values())
        z = a * Y[0] + (N - 1) * moment(Y, G)
        assert z > 0 if strict else z >= 0
        a *= 14 + h
    F = product({0: 1, 2 * t: -1}, {0: 1, 2 * u: -1})
    Z = {0: 1}
    worst = L.norm
    for h, G in enumerate(series(15, L.d // 2, {v: 1, t + u: -1}, F)):
        # Diagonal term has t=u and v=1.
        J = range((L.d - 2 * h) // 2 + 1)
        A = [
            [moment(Y, Z, (i + j) * t) + (N - 2) * moment(Y, G, i * t + j * u) for j in J]
            for i in J
        ]
        worst = min(worst, L.test(("triple", h), A))
        Z = product(Z, {0: 13 + h, 2 * t: -13 - h})
    print("pairs through", L.d, "triples through", L.d // 2, "pivot >=", worst, flush=True)


def weighted(L):
    # For every degree pattern in the four unnormalized cross-products,
    # compute its mixed moments with the two edge products t and u.
    t, b, c, d, e, u = L.vars
    N = L.N
    basis = [(0, b, t, c), (b, d, c, e)]

    # For the overlap, the second edge has product b, not u.
    def terms(k):
        a, b, c, d = basis[k]
        return [{a: 1, b: s, c: r, d: s * r} for r, s in [(1, 1), (1, -1), (-1, 1), (-1, -1)]]

    V = [terms(0), terms(1)]

    @cache
    def get(k, p):
        if not any(p):
            return {0: 1}
        j = next(i for i, h in enumerate(p) if h)
        q = list(p)
        q[j] -= 1
        return product(get(k, tuple(q)), V[k][j])

    @cache
    def mixed(p):
        a, h, j, z = p
        P = get(0, p)
        Q = get(1, p)
        R = {}
        cap = L.d - sum(p)
        for k in range(cap + 1):
            for l in range(cap + 1 - k):
                # Before normalizing the frames, the same-edge cross
                # products are 2(1+t), 0, 0, 2(1-t).
                same = 0
                if h == 0 and j == 0:
                    same = sum(c * L.Y[t * (k + l + w)] for w, c in signs(a, z)) << (a + z)
                val = 2 * same + 4 * (N - 2) * moment(L.Y, P, t * k + b * l)
                val += (N - 2) * (N - 3) * moment(L.Y, Q, t * k + u * l)
                R[k, l] = val
        return R

    return mixed


@cache
def signs(a, b):
    # coefficients of (1+t)^a(1-t)^b
    assert min(a, b) >= 0
    P = {0: 1}
    for _ in range(a):
        P = product(P, {0: 1, 1: 1})
    for _ in range(b):
        P = product(P, {0: 1, 1: -1})
    return tuple(P.items())


def make(p, q, d, mixed):
    E = exact(p, q)
    m = p + q
    J = indices(p, q)
    r = len(J)
    w = (d - m) // 2 + 1
    den = lcm(*(x.denominator for row in E for f in row for x in f.values()))
    A = [[0] * (w * r) for _ in range(w * r)]
    for k, i in enumerate(J):
        for l, j in enumerate(J):
            for (a, b, c, h), coef in E[k][l].items():
                e = (a, b, c, h)
                s = sum(e)
                assert s <= m
                r1 = p - i - a - b
                r2 = q + i - c - h
                r3 = p - j - a - c
                r4 = q + j - b - h
                assert all(x >= 0 and x % 2 == 0 for x in (r1, r2, r3, r4))
                val = coef.numerator * (den // coef.denominator) << (m - s)
                Q = mixed(e)
                for t, u in signs(r1 // 2, r2 // 2):
                    for v, y in signs(r3 // 2, r4 // 2):
                        mul = val * u * y
                        for g in range(w):
                            row = A[k * w + g]
                            for f in range(w):
                                row[l * w + f] += mul * Q[t + g, v + f]
    return A


def frames(L, detail=False):
    mixed = weighted(L)
    worst = None
    count = 0
    for m in range(L.d1 + 1):
        for q in range(m // 2 + 1):
            p = m - q
            if not indices(p, q):
                continue
            A = make(p, q, L.d, mixed)
            low = L.test(("global", p, q), A)
            count += 1
            if detail:
                print(p, q, len(A), low, flush=True)
            worst = low if worst is None else min(worst, low)
    print(
        "frames",
        count,
        "blocks",
        mixed.cache_info().currsize,
        "powers, pivot >=",
        worst,
        flush=True,
    )


if __name__ == "__main__":
    for path in sys.argv[1:]:
        w = Law(path)
        small(w)
        frames(w)
