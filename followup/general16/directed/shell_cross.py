"""Second exact shell check. Finite sums, Bernstein subdivision and quadratic maximization."""

from fractions import Fraction as R
import json, sys
from functools import cache
from pathlib import Path
from math import comb

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "cone"))
from second import (
    pos,
    dot,
    convert,
    integers,
    square,
    bivariate,
    line,
    at,
    plus,
    scale,
    zonal,
    table,
)

ell = R(7, 10000)
kap = -R(83, 9000)
assert 1 + 72 * kap == 480 * ell
N = 4320
T = 61440
c = R("1.875")
star = [R(3, 4) * a for a in [0, R("11.32"), 4, -R("14.15"), -5, R("2.83"), 1]]
even = [a if j % 2 == 0 else 0 for j, a in enumerate(star)]
full = plus(even, [0, R(3 * 480, 172), 0, R(-3 * 596, 172), 0, R(3 * 115, 172), 0, R(3, 172)])
for z in [star, even, full]:
    assert at(z, -4) + at(z, 4) == 4320 and all(not at(z, i) for i in range(-2, 3))


def negative(f, a, b):
    v = [at(f, a + (b - a) * R(i, 22)) for i in range(23)]
    return line(convert(integers([v])[0]))


def block(row):
    A, B, C, D, E, G = [[R(v, 10**17) for v in s] for s in row["shell"]]
    G[0] = (1 + sum(C) - 2 * T * C[0]) / (2 * N)
    for j in range(23):
        if j % 2:
            assert D[j] == E[j] == G[j] == 0
            pos([[A[j], 24 * B[j]], [24 * B[j], 24 * C[j]]])
        else:
            g = R(".006") if not j else 0
            pos([[A[j] + g, E[j] + g, B[j]], [E[j] + g, D[j] + g, G[j]], [B[j], G[j], C[j]]])

    def poly(t, w):
        return plus(*(scale(q, zonal(16, j, w, w == 24)) for j, q in enumerate(t)))

    f, g, h, r, s, w = [poly(a, v) for a, v in zip([A, B, C, D, E, G], [4, 24, 6, 4, 4, 24])]
    negative(g, R("-4.899"), R("-.875"))
    negative(h, -6, R(".125"))
    for v in (r, s):
        assert all(at(v, j) < (kap / 2 if abs(j) == 1 else 0) for j in range(-2, 3))
    for j in range(4):
        b = -kap if j == 3 else -ell if j == 2 else 0
        assert 2 * at(g, j) < b and 4 * at(w, j) < b
    assert max(at(h, j) for j in range(-5, 4)) < 0 and at(h, 4) < ell
    assert 2 * N * G[0] + 2 * T * C[0] - at(h, 6) == 1
    # Lower bound from tangent plane at U=0, P=N, |T|=T.
    diag = [at(f, 4), 2 * at(r, 4), at(h, 6)]
    M = [[A[0], E[0], B[0]], [E[0], D[0], G[0]], [B[0], G[0], C[0]]]
    Y = [0, N, T]
    w = [dot(t, Y) for t in M]
    return f, [d - 2 * v for d, v in zip(diag, w)], dot(w, Y)


def test(row):
    Z, H, low, high, mn, mx, k, L, *_ = row["parameters"]
    X = R(Z, 100)
    scale0 = row["denominator"]
    fuu, B, S = block(row)

    def to_r(t):
        return [R(z, scale0) for z in t]

    assert 4 <= k <= 5 and 4 <= L <= 5
    w = to_r(row["h"])
    a = to_r(row["lam"])
    assert len(w) == 3 and len(a) == 8 and min(w + a) >= 0
    mat = [list(map(to_r, A)) for A in row["matrices"]]
    assert len(mat) == L + 1
    for j, A in enumerate(mat):
        assert len(A) == k + 1 + (j == 0)
        pos(A)
    m = mat[0][0][0]
    lin = mat[0][0][1:]
    mat[0] = [u[1:] for u in mat[0][1:]]

    @cache
    def basis(t):
        z = 1 + 2 * (t - X) / (X - c)
        return [
            sum(comb(j, 2 * b) * z ** (j - 2 * b) * (z * z - 1) ** b for b in range(j // 2 + 1))
            for j in range(k + 1)
        ]

    @cache
    def project(t, j):
        return [dot(r, basis(t)) for r in mat[j]]

    @cache
    def prod(t, u):
        return [dot(project(t, j), basis(u)) for j in range(L + 1)]

    def K(t, u, v):
        b = -(4 * v + t * u) / 10
        g = (16 - t * t) * (16 - u * u) / 100
        return sum(
            prod(t, u)[j]
            * sum(q * b**i * g ** ((j - i) // 2) for i, q in enumerate(zonal(15, j, 1)) if q)
            for j in range(L + 1)
        )

    # Off-diagonal products. For each discrete third product interpolate on
    # the whole square and split only when a coefficient can still be positive.
    n = k + L
    xs = [c + (X - c) * i / n for i in range(n + 1)]
    cnt = 0
    for v in [-2, -1, 0, 1]:
        C = bivariate(integers([[K(t, u, v) for u in xs] for t in xs]))
        cnt += square(C, c, X, c, X, v)
    assert c < 6 - 2 * c < X
    zs = [c + (6 - 3 * c) * i / n for i in range(n + 1)]
    vs = [c + (6 - 3 * c) * i / L for i in range(L + 1)]
    ys = integers([[K(t, u, v) for t in zs for u in zs] for v in vs])
    for f in zip(*map(convert, zip(*ys))):
        assert max(map(max, bivariate([f[j : j + n + 1] for j in range(0, len(f), n + 1)]))) < 0

    kappa = [w[0], w[1] + R(4, N), w[2] + R("2.05") / N]
    p = plus(
        fuu,
        [-a[0]],
        *(scale(h, zonal(16, j, 4)) for j, h in enumerate(a) if j),
        *(scale(h, v) for h, v in zip(kappa, [star, even, full])),
    )
    for t in (-1, 0, 1, 2):
        assert at(p, t) < (kap if t == 1 else 0)
    assert 2 * n <= 22

    def cost(t):
        return at(p, -t) + 2 * dot(lin, basis(t)) + K(t, t, R(-4))

    line(convert(integers([[cost(c + (X - c) * i / 22) for i in range(23)]])[0]))
    # Fix u and maximize a quadratic on the integer range of contact deficits.
    assert B[2] == -1
    Uc = (
        R(".18")
        + B[0]
        - B[1]
        + m
        + sum(a[1:])
        - a[0]
        - dot(kappa, [at(z, -4) for z in [star, even, full]])
    )
    C0 = N * B[1] + S - T + N * (R(".009") - w[0] * H)
    C1 = -B[1] + N * sum(kappa) - R("41.439") + w[0] * H
    C2 = R(".006") - sum(kappa)
    j = int((-C1) // (2 * C2)) if C2 < 0 else -1

    def value(d):
        return C0 + C1 * d + C2 * d * d

    best = None
    for u in range(low, min(N - mn, high) + 1):
        m1 = min(N - u, mx)
        val = u * (Uc - R(".009") + a[0] * u)
        for t in {mn, m1, j, j + 1}:
            if mn <= t <= m1:
                score = value(t) + val
                if best is None or score > best[0]:
                    best = score, u, t
    assert best[0] < 0
    print(
        Z,
        H,
        low,
        high,
        "slack %.6f" % (-float(best[0])),
        best[1:],
        cnt,
        "subrectangles",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows = json.loads((home / "shell.json").read_text())
    for lo, hi, da, db, schedule in [
        (0, 130, 2, 420, [0, 2, 10]),
        (130, 3500, 2, 420, [1, 2, 10]),
        (3500, 4320, 2, 420, [3, 4, 5, 6, 7, 8, 9, 10]),
        (0, 4320, 420, 4320, [11]),
    ]:
        last = 200
        for i in schedule:
            Z, H, L, U, mn, mx, *_ = rows[i]["parameters"]
            assert L <= lo <= hi <= U and mn <= da <= db <= mx
            assert last < Z and (
                H == 0 or (mx <= 420 and 0 < H <= max(h for x, h in table if x <= last))
            )
            last = Z
        assert last == 400
    for row in rows:
        test(row)
