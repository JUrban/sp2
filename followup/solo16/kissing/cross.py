"""Independent check of the N=2161 inequalities by tensor boxes.

This implementation uses SymPy polynomial rings and NumPy integers.
It does not use any of the simplex code or its subdivisions.
"""

import json
from pathlib import Path
from math import comb, factorial
from itertools import product
import sys
import numpy as np
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from sympy import chebyshevt, gegenbauer, symbols, Rational, Poly

R, X, Y, Z = ring("X,Y,Z", QQ)
I = R.one
N = 2161
s = symbols("s")


def ok(v, *m):
    if not v:
        raise ArithmeticError(m)


def basis_transform(p):
    return [QQ.convert(c) for c in Poly(p, s).all_coeffs()]


def at(p, x):
    a = R.zero
    for c in p:
        a = a * x + c
    return a


chebs = [basis_transform(chebyshevt(k, s)) for k in range(11)]
scalar = []
for k in (2, 4, 6):
    p = gegenbauer(k, 7, s)
    scalar.append(basis_transform(p / p.subs(s, 1)))


def positive(B):
    # Successive symmetric elimination over Q.
    a = [[QQ(v) for v in row] for row in B]
    ok(a == list(map(list, zip(*a))))
    while a:
        ok(a[0][0] > 0)
        a = [[t - r[0] * h / a[0][0] for t, h in zip(r[1:], a[0][1:])] for r in a[1:]]


def vectors(a, g):
    # a is a signed cosine between the original 16D points.
    T = [at(p, 2 * a) for p in chebs]
    B = [at(p, R.zero) for p in chebs]
    D = [at(p, I / 2) for p in chebs]
    v0 = [T[k] - (855 * B[k] + 1024 * D[k] + 280 * I) / 2159 for k in (2, 4, 6, 8, 10)]
    v0.append(g * I - 280 * I / 2159)
    v1 = [v * (1 - g) for v in T[1::2]]
    v2 = T[0::2] + [g * I]
    v4 = T[0::2] if not g else [4 * D[k] - 3 * B[k] for k in (0, 2, 4, 6, 8, 10)]
    return [v0, v1, v2, v1, v4]


def kernel(a, b, c, ga, gb, B):
    t = c - a * b
    r = (1 - a * a) * (1 - b * b)
    f = [
        I,
        t,
        (15 * t * t - r) / 14,
        (17 * t**3 - 3 * r * t) / 14,
        (323 * t**4 - 102 * t * t * r + 3 * r * r) / 224,
    ]
    u = vectors(a, ga)
    v = vectors(b, gb)
    return sum(
        h * sum(x * sum(y * int(b) for b, y in zip(row, w)) for row, x in zip(A, r0))
        for A, h, r0, w in zip(B, f, u, v)
    )


def calculate(data, N=2161):
    ok(data["n"] == N and data["r"] == 5)
    B = data["M"]
    b = data["b"]
    ok(len(b) == 3 and all(type(x) == int and x > 0 for x in b))
    ok(len(B) == 5)
    for k, H in zip((6, 5, 7, 5, 6), B):
        ok(len(H) == k and all(len(row) == k and all(type(v) == int for v in row) for row in H))
        positive(H)

    def single(a, g):
        return (
            kernel(a, a, I, g, g, B)
            + sum(t * at(p, a) for p, t in zip(scalar, b))
            + sum(b) * I / (N - 1)
        )

    # Solve (N-2)q=(N-2)F+single+q at the exceptional triangle.
    L = I / 2
    q = ((N - 2) * kernel(-L, -L, -L, 1, 1, B) + single(L, 1)) / (N - 3)
    ok(q.is_ground and q[(0, 0, 0)] > 0)
    print("Integer matrices pass elimination, exceptional charge", q[(0, 0, 0)], flush=True)

    def ordered(a, b, c, r, s):
        return -(N - 2) * kernel(a, b, c, r, s, B) - single(a, r) - r * q

    def tri(a, b, c, r, s, t):
        return ordered(a, b, c, r, s) + ordered(b, c, a, s, t) + ordered(c, a, b, t, r)

    ok(not tri(-L, -L, -L, 1, 1, 1) + 3 * (N - 2) * q)

    # Use a signed triangle whose three mutual inner products are -1/2.
    def cycle(a, b, c, ma, mb, mc):
        x = tri(a, b, -L, ma, mb, 1) / (ma + mb + 1)
        y = tri(b, c, -L, mb, mc, 1) / (mb + mc + 1)
        z = tri(c, a, -L, mc, ma, 1) / (mc + ma + 1)
        return x + y + z

    end = cycle(R.zero, L, -L, 0, 1, 1)
    if N == 2161:
        ok(end.is_ground and end[(0, 0, 0)] > 0)
    else:
        ok(N == 2160 and not end)
    # The full product cube and two charts for its part with x+y+z <= 2.
    p = tri(X * L, Y * L, Z * L, 0, 0, 0)
    if N == 2160:
        return [
            p,
            p.compose({Z: -Z}),
            cycle(X * L, Y * L, -(X + Y) * L, 0, 0, 0),
            cycle(X * L, (1 - X) * L, -L, 0, 0, 1),
        ]
    v = (1 - X) * Y
    return [
        p,
        p.compose({Y: v, Z: -Z}),
        p.compose({X: 1 - X, Y: 1 - v, Z: -(X + v) * Z}),
        cycle(X * L, v * L, -(X + v) * L, 0, 0, 0),
        cycle(X * L, (1 - X) * L, -L, 0, 0, 1),
    ]


def tensor(p):
    # Raw monomial coefficients, then Bernstein conversion on each axis.
    d = tuple(map(int, p.degrees()))
    a = np.zeros(tuple(m + 1 for m in d), dtype=object)
    for i, c in p.clear_denoms()[1].items():
        a[i] = int(c)
    for axis, m in enumerate(d):
        if not m:
            continue
        L = np.array(
            [
                [comb(i, j) * factorial(j) * factorial(m - j) for j in range(m + 1)]
                for i in range(m + 1)
            ],
            dtype=object,
        )
        a = np.moveaxis(np.tensordot(L, a, axes=(1, axis)), 0, axis)
    scale = max(abs(int(a.min())), abs(int(a.max())))
    q = (a * 2**60 // scale).astype(np.int64)
    ok(q.max() <= 2**60 and q.min() >= -(2**60))
    return q.squeeze()


def split(p, k):
    t = np.ascontiguousarray(np.moveaxis(p, k, 0))
    n = t.shape[0]
    a = np.empty_like(t)
    b = np.empty_like(t)
    a[0] = t[0]
    b[-1] = t[-1]
    for j in range(1, n):
        t = np.right_shift(t[:-1] + t[1:], 1)
        a[j] = t[0]
        b[-1 - j] = t[-1]
    return np.moveaxis(a, 0, k), np.moveaxis(b, 0, k)


def verify(p):
    t = tensor(p)
    corners = tuple(slice(None, None, d - 1) for d in t.shape)
    stack = [(t, 0)]
    depth = count = 0
    while stack:
        b, k = stack.pop()
        if b.min() > 0:
            count += 1
            depth = max(k, depth)
            continue
        ok(k <= 135 and b[corners].min() > 0, "box sign not resolved", k)
        # Split an axis of large second differences. Widths need not be equal.
        i = max(
            range(t.ndim),
            key=lambda j: int(np.max(abs(np.diff(b, n=2, axis=j)))) if t.shape[j] > 2 else 0,
        )
        stack.extend((v, k + 1) for v in split(b, i))
    return t.shape, count, depth


def main(src):
    for i, p in enumerate(calculate(json.loads(src.read_text()))):
        print("Box", i, "sizes, count, depth", verify(p), flush=True)
    print("Independent box test PASS")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("lattice16.json"))
