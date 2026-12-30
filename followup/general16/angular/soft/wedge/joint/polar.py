"""Exact construction of tensor Bernstein arrays."""

from math import comb
from itertools import combinations_with_replacement
from flint import fmpq as Q, fmpq_mat, fmpq_mpoly_ctx
import numpy as np
from pathlib import Path
import sys

assert __debug__
ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x
c = Q(1, 3)


def read(file):
    rows = iter(Path(file).read_text().splitlines())
    tag, *attr = next(rows).split()
    attr = list(map(int, attr))
    N, d, l = attr[:3]
    assert 500 < N <= 576 and 2 <= d <= 16 and 2 <= l <= 48
    den = attr[-1]
    assert den > 0

    def values(n):
        v = [Q(int(r), den) for r in next(rows).split()]
        assert len(v) == n
        return v

    def gram(n):
        M = [[0] * n for _ in range(n)]
        for (i, j), v in zip(combinations_with_replacement(range(n), 2), values(n * (n + 1) // 2)):
            M[i][j] = M[j][i] = v
        for i in range(1, n + 1):
            assert fmpq_mat([w[:i] for w in M[:i]]).det() > 0
        return M

    if tag == "ann":
        p, ph, clip, L, H, e = attr[3:-1]
        assert clip in [0, 1, 2] and 0 < L and 0 < H and Q(L, H) <= Q(3, 5) and 1 <= e <= 3
        v = values(ph + 5)
        prices = []
    else:
        assert tag == "simple"
        v = values(l)
        assert min(v) >= 0
        prices = []
        for _ in range(attr[3]):
            m, i, k, j, g = map(int, next(rows).split())
            assert m > 0 and g >= 0 and 0 <= k <= 3 and j >= 0 and (k != 3 or j >= 2)
            prices.append((m, i, k, j, Q(g, den * 500)))
    F = [gram(d + 1 - j) for j in range(d + 1)]
    B = [gram(p + 1) for _ in range(l + 1)] if tag == "ann" else []
    assert not list(rows)
    return attr, F, B, v, prices


def gang(t, k, n=15, P=1):
    g = [one, t]
    for j in range(1, k):
        g.append(((2 * j + n - 2) * t * g[-1] - j * P * g[-2]) * Q(1, j + n - 2))
    return g[: k + 1]


def basis(t, d):
    return [comb(d, j) * t**j * (1 - t) ** (d - j) for j in range(d + 1)]


def cheb(t, d):
    A = [one, t]
    for _ in range(1, d):
        A.append(2 * t * A[-1] - A[-2])
    return A[: d + 1]


def apply(a, b, M):
    return sum(x * sum(y * c for y, c in zip(b, row)) for x, row in zip(a, M))


def dot(v, w):
    return sum(u * r for u, r in zip(v, w))


def ann(data, no):
    attr, F, B, v, _ = data
    N, d, l, p, ph, clip, L, H, e, _ = attr
    r = Q(L, H)
    h = 2 * r / 9 + r * r / 9
    top = c + h

    def U(t, high):
        b = c if clip else top
        a = c * one if high and clip else t
        V = cheb((2 * a + 1 - b) * Q(1) / (1 + b), d)
        if clip == 2 and high:
            V = [x * (1 - (t - c) * (1 / h)) for x in V]
        return V

    def phi(t, high):
        z = (t - c) * (1 / h) if high else 0 * t
        a = c * one if high else t
        return dot(v, cheb((3 * a + 1) * Q(1, 2), ph) + [z**i for i in range(1, 5)])

    def chart(t, high):
        return c + t * h if high else -1 + (1 + c) * t

    if no < 4:
        hi = [i < no for i in range(3)]
        T = [chart(t, j) for t, j in zip([x, y, u], hi)]
        M = [U(t, j) for t, j in zip(T, hi)]
        s = 0
        for i, t in enumerate(T):
            z, a = T[i - 2], T[i - 1]
            V, W = M[i - 2], M[i - 1]
            K = gang(t - z * a, d, 14, (1 - z * z) * (1 - a * a))
            s += sum(r * apply(V, W, L) for r, L in zip(K, F)) - phi(t, hi[i])
        g = 1 - sum(t * t for t in T) + 2 * T[0] * T[1] * T[2]
        return s, g
    high = no - 4
    s = r * (x + y)
    t = c + u * (s * Q(1, 9) + s * s * Q(1, 36)) if high else chart(u, False)
    A = U(t, high)
    a, b = (1 - x) ** e, (1 - y) ** e
    D = sum((1 - t * t) ** k * apply(A, A, M) for k, M in enumerate(F))
    V, W = basis(x, p), basis(y, p)
    G = gang(t, l)
    B0 = sum(w * apply(V, W, M) for w, M in zip(G, B))
    V2 = sum(apply(V, V, M) for M in B)
    W2 = sum(apply(W, W, M) for M in B)
    T = (N - a - b) * phi(t, high) + (a + b) * Q(1, 2) * D + B0
    return (N - a) * (N - b) * T + Q(1, 2) * (a * (N - b) * V2 + b * (N - a) * W2), None


def tpolar(P, deg, scale=48):
    shape = tuple(n + 1 for n in deg)
    a = np.full(shape, None, dtype=object)
    a.fill(Q(0))
    for k, v in P.to_dict().items():
        a[k] = v
    for i, nn in enumerate(shape):
        n = nn - 1
        M = fmpq_mat([[Q(comb(k, j), comb(n, j)) for j in range(nn)] for k in range(nn)])
        B = np.moveaxis(a, i, 0)
        C = fmpq_mat(B.reshape(nn, -1).tolist())
        a = np.moveaxis(np.array((M * C).tolist(), dtype=object).reshape(B.shape), 0, i)
    return a


def qarray(A, strict=False):
    a = max(map(abs, A.flat))
    sc = 56 if strict else 50
    while (1 << sc) * a >= 1 << 60:
        sc -= 1
    assert sc >= 10
    return np.array([int((v * (1 << sc)).ceil()) for v in A.flat], np.int64).reshape(A.shape), sc


def output(A, G, out, extra=()):
    Ap, sc = qarray(A, True)
    if G is not None:
        Gp, sg = qarray(G, False)
    with open(out, "w") as f:
        print(*Ap.shape, int(G is not None), sc, *extra, file=f)
        print(*Ap.ravel(), file=f)
        if G is not None:
            print(*Gp.ravel(), file=f)
    print(out, Ap.shape, "scale", sc, "max", Ap.max(), flush=True)


def build(file, j, out):
    data = read(file)
    F, G = ann(data, j)
    ds = list(map(int, F.degrees()))
    A = tpolar(F, ds)
    output(A, tpolar(G, ds) if G is not None else None, out)


if __name__ == "__main__":
    build(sys.argv[1], int(sys.argv[2]), sys.argv[3])
