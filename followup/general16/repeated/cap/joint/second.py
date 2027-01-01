"""Independent power-basis verification of the signed inequalities.

Uses python-flint for rational polynomials and integer determinants.
No imports from the search or first proof program.
"""

import json
from itertools import product, combinations_with_replacement
from math import lcm, factorial
from functools import cache
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpz_mpoly_ctx, fmpz_mat

if not __debug__:
    raise SystemExit("enable assertions")
R = fmpq_mpoly_ctx.get(("x", "y", "z"))
Z = fmpz_mpoly_ctx.get(("x", "y", "z"))
X, Y, U = R.gens()
d = R.constant
# endpoints in fifths
ranges = [(-20, -19), (-19, -15), (-10, -5), (0, 5), (10, 10)]
dist = [6, 1, 0, 0, 0]
labels = [(0, -4, 1), (2, -2, 280), (2, -1, 1024), (3, 0, 1710), (3, 1, 1024), (4, 2, 280)]
with open("sixcap.json") as fp:
    raw = json.load(fp)
assert raw["degrees"] == [6, 3, 3]
scale = raw["scale"]
co = iter(raw["numerators"])
sph = [next(co) for _ in range(8)]
f, g = next(co), next(co)
weights = [next(co) for _ in range(16)]
assert min(sph + [f, g, scale]) > 0
K = []
for n in [16] * 4 + [15] * 2:
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            A[i][j] = A[j][i] = next(co)
    for k in range(1, n + 1):
        assert fmpz_mat([r[:k] for r in A[:k]]).det() > 0
    K.append(A)
assert next(co, None) is None


def C(T):
    # First-kind Chebyshev polynomials through six, by real parts.
    return [
        1,
        T,
        2 * T**2 - 1,
        4 * T**3 - 3 * T,
        8 * T**4 - 8 * T**2 + 1,
        16 * T**5 - 20 * T**3 + 5 * T,
        32 * T**6 - 48 * T**4 + 18 * T**2 - 1,
    ]


@cache
def V(i, var, k):
    t = (X, Y, U, d(-4), d(-2), d(-1), d(0), d(1), d(2))[var]
    if i == 4:
        if k <= 3:
            return [0] * 15 + [1]
        m = [-1, 4, -6, 4] if k == 4 else [1, -2, 0, 2]
        return [
            sum(a * b for a, b in zip(m, r))
            for r in zip(*(V(j, p, k) for j, p in [(2, 4), (2, 5), (3, 6), (3, 7)]))
        ]
    L = C(7 + 2 * t)[:4] if i <= 1 else [0] * 4
    N = C(3 + 2 * t)[:4] if i == 2 else [0] * 4
    P = C(2 * t - 1) if i == 3 else [0] * 7
    return L + N + P + ([0] if k < 4 else [])


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True) if a and b)


def scalar(a, b, k):
    return dot(a, [dot(row, b) for row in K[k]])


offset = [
    dot(row, [s[2] for s in labels])
    for row in zip(*(V(i, j + 3, 0) for j, (i, _, _) in enumerate(labels)))
]
assert sum(sph) + f + g + scalar(offset, offset, 0) == 4319 * scale


def rising(x, n):
    r = Q(1)
    for i in range(n):
        r *= x + i
    return r


def H(k, n, x, y):
    # y^k/2 times the normalized Gegenbauer via its finite sum.
    t = Q(n - 2, 2)
    return (
        sum(
            (-1) ** j
            * rising(t, k - j)
            * (2 * x) ** (k - 2 * j)
            * y**j
            / (factorial(j) * factorial(k - 2 * j))
            for j in range(k // 2 + 1)
        )
        * factorial(k)
        / rising(2 * t, k)
    )


def amplitude(t):
    return 17 * Q(1, 15) - 41 * t / 60 + 2 * t**2 / 15


def B(t):
    return 13 * t * t * (1 - t) / 500


def pair(i):
    t = X if i != 4 else d(2)
    w = dot(weights, V(i, 0, 0))
    p = scale + dot(sph, [H(k, 16, t / 4, 1) for k in (1, 2, 3, 4, 5, 6, 7, 9)]) + w * (6 - dist[i])
    p -= 2 * scalar(offset, V(i, 0, 0), 0)
    for k in range(6):
        v = V(i, 0, k)
        p += (1 - t * t / 16) ** k * scalar(v, v, k)
    if i < 2:
        j = (t - 2) * (t - 1) * t * (t + 1) * (t + 2)
        p -= f * j * t / 2880 + g * j * (t + (t * t - Q(103, 13)) * 419 / 5000) * 325 / 777618
    if i != 3:
        return [-w], [p]
    h = t * t * (1 - t * t) * (4 - t * t) * 3 / 4
    b = amplitude(t)
    p += 6 * scale * B(t)
    q = 4 * b * B(t) * scale**2 * h
    return [-w], [
        p,
        p**2 - q * 109 / 10,
        p**2 - q * b * 371 * (Q(379, 1000) + 69 * t / 100) ** 4 / 10,
    ]


@cache
def term(i, r, j, s, k):
    a = V(i, r, k)
    b = V(j, s, k)
    return scalar(a, b, k)


def tri(I):
    t = [d(2) if i == 4 else T for i, T in zip(I, (X, Y, U))]
    A = d(0)
    for r, s, l in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        a, b, c = t[r], t[s], t[l]
        i, j = I[r], I[s]
        # Multiply the cyclic sum by two.
        A -= dist[j] * dot(weights, V(i, r, 0)) + dist[i] * dot(weights, V(j, s, 0))
        for k in range(6):
            A += (
                2
                * term(i, r, j, s, k)
                * H(k, 15, (c - a * b / 4) / 4, (1 - a * a / 16) * (1 - b * b / 16))
            )
        if i == j == 4 and I[l] == 3:
            A += 2 * scale * B(c)
    return A


def lift(p):
    M = (p + d(0)).to_dict()
    e = lcm(*(int(v.denominator) for v in M.values()))
    return Z.from_dict({a: int(e * v) for a, v in M.items()})


def sub(P, i, A, B):
    # A and B have degree at most one in variable i. Evaluate B^n P(A/B).
    if not P:
        return P
    n = int(P.degrees()[i])
    if not n:
        return P
    parts = [{} for _ in range(n + 1)]
    for s, k in P.to_dict().items():
        parts[int(s[i])][s[:i] + (0,) + s[i + 1 :]] = k
    Q0 = Z.from_dict(parts[-1])
    power = Z.constant(1)
    for L in parts[-2::-1]:
        power *= B
        Q0 = Q0 * A + power * Z.from_dict(L)
    return Q0


def prove(polys, regions):
    L = list(map(lift, polys))
    G = Z.gens()
    assert len(regions) <= len(G)
    for i, (l, r) in enumerate(regions):
        L = [sub(p, i, l + r * G[i], 5 + 5 * G[i]) for p in L]
    cell = tuple((Q(l, 5), Q(r, 5)) for l, r in regions)
    stack = [(cell, L)]
    visits = 0
    while stack:
        W, P = stack.pop()
        visits += 1
        if any(all(v <= 0 for v in A.coeffs()) for A in P):
            continue
        if len(W) == 3:
            # Drop if x^2+y^2+z^2-xyz/2 is greater than 16 throughout.
            floor = sum(min(u * u, v * v) for u, v in W)
            if 2 * floor - max(i * j * k for i, j, k in product(*W)) > 32:
                continue
        i = max(range(len(W)), key=lambda i: W[i][1] - W[i][0])
        l, r = W[i]
        assert r - l > Q(1, 10**9) and visits < 30000, (W, visits)
        z = G[i]
        # Split at two fifths rather than the midpoint.
        mid = (3 * l + 2 * r) / 5
        for L0, A, B0 in [((l, mid), 2 * z, 5 + 3 * z), ((mid, r), 2 + 5 * z, Z.constant(3))]:
            stack.append((W[:i] + (L0,) + W[i + 1 :], [sub(p, i, A, B0) for p in P]))
    return visits


def main():
    np = nt = 0
    for i in range(5):
        for P0 in pair(i):
            np += prove(P0, [ranges[i]])
    print("Pair and multiplier boxes", np, flush=True)
    for I in combinations_with_replacement(range(5), 3):
        v = prove([tri(I)], [ranges[i] for i in I])
        print(I, v, flush=True)
        nt += v
    print("All triangle tests passed in", nt, "visits")


if __name__ == "__main__":
    main()
