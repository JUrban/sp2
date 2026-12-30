"""Uniform gap after contact. Exact polynomial expansion and bisection."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from itertools import combinations_with_replacement as comb
from math import comb as binomial, lcm
import numpy as np
from pathlib import Path
import sys, json

assert __debug__ and sys.argv[2:] in ([], ["interval"], ["cost"])
extended = bool(sys.argv[2:])
cost = sys.argv[2:] == ["cost"]
ctx = fmpq_mpoly_ctx.get(("r", "u", "v"))
r, u, v = ctx.gens()
one = 1 + 0 * r


def read(z, d, l):
    h = 7
    n = 6 + 4 * (l - 1)
    M = []
    assert min(z[:7]) > 0
    for _ in range(d + 1):
        a = [[None] * n for i in range(n)]
        for i, j in comb(range(n), 2):
            a[i][j] = a[j][i] = z[h]
            h += 1
        assert all(fmpq_mat([b[:i] for b in a[:i]]).det() > 0 for i in range(1, n + 1))
        M.append(a)
    assert h == len(z)
    return z[:7], M


D = [-4, -2, -1, 0, 1, 2]


def col(x, i, l):
    g = [0 * one] * 6
    tail = [0 * one] * (4 * (l - 1))
    if i >= 4:
        g[D.index(int(x[(0, 0, 0)]))] = one
    else:
        t = (x - D[i]) / (D[i + 1] - D[i])
        g[i] = 1 - t
        g[i + 1] = t
        C = [one, 2 * t - 1]
        while len(C) < l - 1:
            C.append(2 * C[-1] * C[1] - C[-2])
        tail[i * (l - 1) : (i + 1) * (l - 1)] = [4 * t * (1 - t) * w for w in C[: l - 1]]
    a = [w - Q(h, 4319) for w, h in zip(g, [1, 280, 1024, 1710, 1024, 280]) if h != 1710] + [
        one / 30
    ]
    return a + tail, g + tail


def zonal(t, b, n, d):
    L = [one, t]
    while len(L) <= d:
        k = len(L) - 1
        L.append(((2 * k + n - 2) * t * L[-1] - k * b * L[-2]) / (k + n - 2))
    return L


def poly(b, M, l, key):
    V = [
        D[i] + t * (D[i + 1] - D[i]) if i < 4 else one * (2 if i == 4 else D[i - 5])
        for t, i in zip([r, u, v], key)
    ]
    W = [col(x, i, l) for x, i in zip(V, key)]
    val = 0 * one
    for i in range(3):
        x, y, z = [V[(i + j) % 3] for j in range(3)]
        C = zonal((4 * x - y * z) / 16, (1 - y * y / 16) * (1 - z * z / 16), 15, len(M) - 1)
        val += sum(v * (a + Q(1, 4320)) for v, a in zip(b, zonal(x / 4, one, 16, 7)[1:]))
        for k, F in enumerate(M):
            a, c = [W[(i + j) % 3][int(k > 0)] for j in [1, 2]]
            prod = [sum(s * w for s, w in zip(a, row)) for row in F]
            L = sum(s * w for s, w in zip(c, prod))
            H = sum(s * w for s, w in zip(a, prod))
            val += (1 + 3 * k * k) * (C[k] * L + (1 - y * y / 16) ** k * H / 4319)
    return val / 3, 32 - 2 * (x * x + y * y + z * z) + x * y * z


def keys():
    yield from comb(range(4), 3)
    for k in comb(range(4), 2):
        yield k + (4,)
    if extended:
        yield (3, 4, 4)
    for i in [-2, 2] if extended else [-2, 0, 1, 2]:
        yield (D.index(i) + 5, 4, 4)


def control(P, deg=None):
    if deg is None:
        deg = tuple(max(0, int(t)) for t in P.degrees())
    A = np.zeros(tuple(m + 1 for m in deg), dtype=object)
    for k, val in P.to_dict().items():
        A[k] = val
    for i, m in enumerate(deg):
        C = np.array(
            [[Q(binomial(k, j), binomial(m, j)) for j in range(m + 1)] for k in range(m + 1)],
            dtype=object,
        )
        A = np.moveaxis(np.tensordot(C, A, axes=([1], [i])), 0, i)
    return A


def ints(M):
    den = lcm(*(int(x.q) for x in M.flat if x))
    out = np.array([int(x * den) for x in M.flat], dtype=object).reshape(M.shape)
    assert all(x * den == n for x, n in zip(M.flat, out.flat, strict=True))
    return out


def halves(A, axis):
    B = np.moveaxis(A, axis, 0)
    L = []
    R = []
    while len(B):
        L.append(B[0] * (1 << (len(B) - 1)))
        R.append(B[-1] * (1 << (len(B) - 1)))
        B = B[1:] + B[:-1]
    return tuple(np.moveaxis(np.array(M), 0, axis) for M in [L, R[::-1]])


def separate(P, G):
    # A nonnegative multiple of G may be added before testing the sign.
    assert P.shape == G.shape
    a, b = 0, 1
    for p, g in zip(P.flat, G.flat, strict=True):
        if p >= 0:
            if g >= 0:
                return False
            if p * b > -g * a:
                a, b = p, -g
    # a/b is the least multiplier giving a weak sign when g<0.
    # Strict improvement is possible by continuity on this finite list.
    return all(p * b + a * g < 0 for p, g in zip(P.flat, G.flat, strict=True) if g >= 0)


def proof(P, G, m, d=0):
    if max(P.flat) < 0:
        return (1, 0, d)
    if max(G.flat) < 0:
        return (0, 1, d)
    if extended and separate(P, G):
        return (1, 0, d)
    assert m > 0 and d < 90
    axis = d % m
    left, right = halves(P, axis)
    a, b = halves(G, axis)
    j, h, c = proof(left, a, m, d + 1)
    k, t, e = proof(right, b, m, d + 1)
    return (j + k, h + t, max(c, e))


def estimates(b, M):
    for key in keys():
        T, G = poly(b, M, 3, key)
        if cost:
            T += guard(key)
            if key == (3, 4, 4):
                T += r * (1 - r) ** 2 / 1000
        yield key, T, G
    if cost:
        for i in [1, 2]:
            key = (i, 4, 4)
            x = -D[i] - r
            T, G = poly(b, M, 3, key)
            for rhs in [9 * x / 20, 2 * x * (2 - x), Q(2, 3) * one]:
                yield key, T + guard(key) - rhs, G


def guard(key):
    W = sum((t * (1 - t) * (D[i + 1] - D[i])) ** 2 for i, t in zip(key, [r, u, v]) if i < 4)
    return (one + 6 * W) / 40000000


def diagonal(M):
    c = [5159, 22505, 57882, 84466, 99832, 55029]
    for i in range(5):
        x = D[i] + r * (D[i + 1] - D[i]) if i < 4 else one * 2
        W = col(x, i, 3)
        F = 0 * one
        for k, B in enumerate(M):
            e = W[int(k > 0)]
            F += (
                (1 + 3 * k * k)
                * (1 - x * x / 16) ** k
                * sum(p * w * v for p, row in zip(e, B) for w, v in zip(row, e))
            )
        lower = Q(3, 4) + sum(
            Q(t, 1000) * (p + Q(1, 4319))
            for t, p in zip(c, zonal(x / 4, one, 16, 6)[1:], strict=True)
        )

        def positive(a, d):
            if min(a.flat) > 0:
                return 1
            assert d < 60
            return sum(positive(m, d + 1) for m in halves(a, 0))

        print("Diagonal", i, "leaves", positive(ints(control(F - lower)), 0))
    assert 4320**2 * 4320 * 4319 > 3 * 40000000 * 4321 * 670
    assert 4320**2 * 4320 > 4 * 4319 * 4321 * 670


def verify(path):
    z = list(map(Q, json.loads(Path(path).read_text())))
    b, M = read(z, 6 if extended else 5, 3)
    print(
        "Seven positive coefficients and",
        "seven" if extended else "six",
        "positive definite blocks",
        len(z),
    )
    count = leaves = outside = worst = 0
    if cost:
        diagonal(M)
    for key, T, G in estimates(b, M):
        assert all(max(k) <= (18 if extended else 16) for k in T.to_dict())
        p = ints(control(T))
        q = ints(control(G, [s - 1 for s in p.shape] if extended else None))
        if extended:
            assert all(all(i < n for i, n in zip(k, p.shape)) for k in G.to_dict())
        a, c, h = proof(p, q, sum(i < 4 for i in key))
        count += 1
        leaves += a
        outside += c
        worst = max(worst, h)
        print("Chart", key, "sign", a, "outside", c, "depth", h, flush=True)
    assert count == (39 if cost else 33 if extended else 34)
    print("PASS charts", count, "sign", leaves, "outside", outside, "depth", worst)


if __name__ == "__main__":
    verify(sys.argv[1])
