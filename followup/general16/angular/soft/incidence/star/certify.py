"""A joint-neighborhood inequality for spherical codes in dimension 16."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from itertools import combinations_with_replacement
from math import comb, lcm
from pathlib import Path
import numpy as np
import sys
import json

assert __debug__
ctx = fmpq_mpoly_ctx.get(("r", "u", "v"))
r, u, v = ctx.gens()
one = r * 0 + 1
D = [-4, -2, -1, 0, 1, 2]
depth = 5
assert sys.argv[2:] in ([], ["switch"], ["positive"])
positive = sys.argv[2:] == ["positive"]
switch = sys.argv[2:] == ["switch"] or positive
z0 = [1, 280, 1024, 1710, 1024, 280]


def size(k):
    return (12 if k <= 3 else 11) + 3 * positive


def col(k, w):
    x, tag = w
    g = [0 * one] * 6
    a = b = c = 0 * one
    if tag == 0:
        g[D.index(int(x[(0, 0, 0)]))] = one
    if tag == 1:
        g[int(switch)] = one
        a = -x - 2 if switch else x + 4
    if tag == 2:
        g[2], g[3] = -x, 1 + x
        b = x * (1 + x)
    if tag == 3:
        g[3], g[4] = 1 - x, x
        c = x * (1 - x)
    if not k:
        L = [g[i] - Q(z0[i], 4319) for i in [0, 1, 2, 4, 5]]
    elif k <= 3:
        L = g[1:]
    else:
        L = [
            sum(g[i] * Q(D[i], 2) ** j for i in range(6))
            for j in range(5)
            if k + j <= 7 or (k + j) % 2 == 1
        ]
    y = 2 * a - 1
    if positive:
        t = 2 * x - 1
        return L + [
            a,
            a * y,
            a * (2 * y * y - 1),
            a * (4 * y**3 - 3 * y),
            b,
            b * x,
            b * (2 * x**2 - 1),
            c,
            c * t,
            c * (2 * t**2 - 1),
        ]
    return L + [a, a * y, a * (2 * y * y - 1), b, b * x, c, c * (2 * x - 1)]


def zonal(t, d, n, b=1):
    f = [t * 0 + 1, t]
    for k in range(1, d):
        f.append(((2 * k + n - 2) * t * f[-1] - k * b * f[-2]) / (k + n - 2))
    return f[: d + 1]


def vector(a, b, c):
    x, y, z = a[0], b[0], c[0]
    Y = zonal(x / 4, 6, 16)
    L = [p * (Y[k] + Q(1, 4319)) for k, p in [(2, 1), (4, 1), (6, 1)]]
    G = zonal((4 * x - y * z) / 16, depth, 15, (1 - y * y / 16) * (1 - z * z / 16))
    for k in range(depth + 1):
        e = col(k, b)
        f = col(k, c)
        W = [G[k] * b + Q(1, 4318) * (1 - y * y / 16) ** k * a for a, b in zip(e, f, strict=True)]
        for i, j in combinations_with_replacement(range(len(e)), 2):
            A = e[i] * W[j]
            if i != j:
                A += e[j] * W[i]
            L.append((1 + 3 * k * k) * A)
    return L


def cyclic(a, b, c):
    return [sum(t) / 3 for t in zip(vector(a, b, c), vector(b, c, a), vector(c, a, b), strict=True)]


def point(i):
    return i * one, 0


def gram(x, y, z):
    return 32 - 2 * (x * x + y * y + z * z) + x * y * z


def dots(key):
    if key == (7,):
        return [point(-4), (r, 3), (-r, 2)]
    if key == (8,):
        return [point(-4), point(2), point(-2)]
    b = [r, u, v]
    rows = []
    for i in key:
        if i <= 2:
            rows.append(point(i))
        else:
            t = b.pop(0)
            val = -t - 2 if switch and i == 3 else t + {3: -4, 4: -1, 5: 0}[i]
            rows.append((val, i - 2))
    # Reorder the inner magnitudes by a permutation of their (signed) labels.
    start = next((i for i in range(len(key)) if key[i] >= 4), len(key))
    prod = one
    for i in range(start, len(key)):
        x, j = rows[i]
        prod = prod * (x + int(j == 2))
        rows[i] = ((-prod if j == 2 else prod), j)
    return rows


def weight(w):
    x, t = w
    if t == 1:
        return -x - 2 if switch else x + 4
    if t == 2:
        return x * x * (1 + x)
    if t == 3:
        return x * x * (1 - x)
    return 0 * one


def charge(w):
    x, t = w
    if t == 2 and not positive:
        return -x * (-x - Q(2, 3)) * (3 - 5 * x)
    if t == 3:
        return 8 * x * (1 - x)
    return 0 * one


def form(z, key):
    w = dots(key)
    tri = sum(a * b for a, b in zip(z, cyclic(*w), strict=True))
    h = sum(map(weight, w))
    j = charge(w[2]) if key[:2] == (2, 2) else 0 * one
    return tri, h, j, gram(*(a for a, t in w))


def read(path):
    z = list(map(Q, json.loads(Path(path).read_text())))
    assert min(z[:3]) > 0
    j = 3
    for m in map(size, range(depth + 1)):
        A = [[None] * m for _ in range(m)]
        for i, k in combinations_with_replacement(range(m), 2):
            A[i][k] = A[k][i] = z[j]
            j += 1
        for t in range(1, m + 1):
            assert fmpq_mat([row[:t] for row in A[:t]]).det() > 0
    assert j == len(z)
    return z


def control(P):
    deg = tuple(max(0, int(t)) for t in P.degrees())
    A = np.zeros(tuple(m + 1 for m in deg), dtype=object)
    for k, val in P.to_dict().items():
        A[k] = val
    for i, m in enumerate(deg):
        C = np.array(
            [[Q(comb(k, j), comb(m, j)) for j in range(m + 1)] for k in range(m + 1)], dtype=object
        )
        A = np.moveaxis(np.tensordot(C, A, axes=([1], [i])), 0, i)
    return A


def keys():
    from itertools import product

    for n in range(4):
        for fixed in combinations_with_replacement([-2, 2, 3], 3 - n):
            for inner in product([4, 5], repeat=n):
                key = fixed + inner
                if switch and key in [(-2, -2, 3), (-2, 3, 3), (3, 3, 3), (2, 2, 3)]:
                    # Feasibility forces all variables in these charts to be -2.
                    continue
                yield key
    if switch:
        yield (7,)
        yield (8,)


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


def proof(P, G, m, d=0):
    if max(P.flat) <= 0:
        return (1, 0, d)
    if max(G.flat) < 0:
        return (0, 1, d)
    assert m > 0 and d < 64
    axis = d % m
    left, right = halves(P, axis)
    a, b = halves(G, axis)
    j, h, c = proof(left, a, m, d + 1)
    k, t, e = proof(right, b, m, d + 1)
    return (j + k, h + t, max(c, e))


def verify(path):
    z = read(path)
    print("Pair signs and six positive definite matrices", len(z))
    count = leaves = outside = worst = 0
    for key in keys():
        tri, w, j, gram_poly = form(z, key)
        claim = tri + w / Q(1500000) - j / Q(1000)
        if switch:
            claim = tri + w / Q(100000) - j * Q(7, 400)
        if positive:
            claim = tri + w / Q(10**7) - j / Q(9600)
        for t in (claim, gram_poly):
            assert all(0 <= p <= (18 if positive else 16) for multi in t.to_dict() for p in multi)
        P = ints(control(claim))
        G = ints(control(gram_poly))
        m = sum(i > 2 for i in key)
        a, b, d = proof(P, G, m)
        leaves += a
        outside += b
        worst = max(d, worst)
        count += 1
        print("Chart", key, "degrees", tuple(claim.degrees()), "leaves", a, b, "depth", d)
    assert count == (40 if switch else 42)
    print("PASS charts", count, "sign", leaves, "outside", outside, "depth", worst)


if __name__ == "__main__":
    verify(sys.argv[1])
