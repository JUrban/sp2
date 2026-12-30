"""Exact input for the continuous check of the marked mean-degree tests."""

import json, sys
from itertools import product
from pathlib import Path
from math import comb
from functools import lru_cache as memo
from flint import fmpq as Q, fmpq_poly as P, fmpq_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "link"))
from verify_rate import check, zonal, t
from verify_bands import cap

scale = 2**44
t1, t2, t3 = fmpq_mpoly_ctx.get(("t", "u", "v")).gens()


def turns(t, u, v):
    return [(t, u, v), (u, v, t), (v, t, u)]


def projection(y, z, s, d):
    a = 1 - y * y
    b = 1 - z * z
    R = a * b
    T = s - y * z
    L = [1 + T * 0, T]
    for j in range(1, d):
        L.append(((2 * j + 13) * T * L[-1] - j * R * L[-2]) / (13 + j))
    return L


def vector(t, i, d):
    x = (4 * t + 1) / 3
    L = [6 * i + 0 * t, 1 + 0 * t, x]
    for j in range(1, d):
        L.append(2 * x * L[-1] - L[-2])
    return L


def quad(A, X, Y):
    return sum(
        u * sum(w * v for w, v in zip(row, Y, strict=True)) for row, u in zip(A, X, strict=True)
    )


def dotrow(row, x):
    return sum(c * y for c, y in zip(row, x, strict=True))


def triple(m, A):
    d = len(A) - 1
    total = 0
    for (x, y, z), (_, i, j) in zip(turns(t1, t2, t3), turns(*m), strict=True):
        V = vector(y, i, d)
        W = vector(z, j, d)
        for H, g in zip(A, projection(y, z, x, d), strict=True):
            total += quad(H, V[: len(H)], W[: len(H)]) * g
    assert max(total.degrees()) <= d
    return total


def knots(a, c):
    D = (c - a) ** 2 / (2 - 2 * c)
    Y = 2 * a * a / (c + D) - 1
    T = [2 * a * a * j / (1 + (j - 1) * c) - 1 for j in range(1, 16)] + [Y]
    return sorted(
        set(
            T[:6]
            + T[10:]
            + [T[0] + (Q(1, 4) - T[0]) * i / 17 for i in range(18)]
            + [Q(j, 1000) for j in [-40, 135, 180, 196, 240, 310, 390, 450]]
            + [a]
        )
    )


def pieces(a, c, C, m, marked):
    # The moving common-neighbor cap, split at every knot.
    K = knots(a, c)
    assert len(K) == len(C)
    bounds = [(-Q(1), K[0], 0, 1), *cap(a, c)]
    if not m:
        prices = [(-Q(1), K[0], P([]))] + [
            (l, r, x + (y - x) * (t - l) / (r - l)) for l, r, x, y in zip(K, K[1:], C, C[1:])
        ]
    else:
        prices = [(a, c, P([marked]))]
    for x, y, R in prices:
        for l, r, u, v in bounds:
            base = max(x, l)
            end = min(y, r)
            if base < end or base == end == a == c == x == y == r == l:
                yield base, end, R * u, R * v, P([v]) if type(v) is int else v


@memo(None)
def convert(l, r, d):
    # coefficient of index i of (l+(r-l)X)^j
    return [
        [
            sum(
                comb(j, k) * comb(i, k) * l ** (j - k) * (r - l) ** k / comb(d, k)
                for k in range(min(i, j) + 1)
            )
            for j in range(d + 1)
        ]
        for i in range(d + 1)
    ]


def tensor(T, d, m, limits, n):
    V = T.to_dict()
    X = [V.get(i, Q(0)) for i in product(range(d + 1), repeat=3)]
    for j in range(3):
        h = (d + 1) ** (2 - j)
        S = convert(*limits[m[j]], d)
        for start in range(0, len(X), h * (d + 1)):
            for offset in range(start, start + h):
                sl = slice(offset, offset + h * (d + 1), h)
                v = X[sl]
                X[sl] = [dotrow(row, v) for row in S]
    return [(y * n * scale).ceil() for y in X]


def ordinates(p, l, r, d):
    assert p.degree() <= d
    w = p(l + t * (r - l))
    return [sum(w[k] * comb(i, k) / comb(d, k) for k in range(i + 1)) for i in range(d + 1)]


def majorize(T, l, r, target):
    # Return a tree of dyadic upper lines. At a knot either closed piece may be used.
    def make(h, j, pieces, lev):

        points = []
        branch = None
        jump = target
        for x, y, f, q in pieces:
            u = max(h, x)
            v = min(j, y)
            assert u <= v
            D = ordinates(q, u, v, 3)
            assert min(D) > 0
            coords = ordinates(t * q, u, v, 3)
            nums = ordinates(f, u, v, 3)
            start = (u, f(u) / q(u))
            end = (v, f(v) / q(v))
            if points:
                assert points[-1][0] == u
                amount = start[1] - points[-1][1]
                if abs(amount) > jump:
                    jump = abs(amount)
                    branch = (start, end) if amount > 0 else prev
            prev = (start, end)
            points.extend((a / d, b / d) for a, b, d in zip(coords, nums, D, strict=True))
        (x1, y1), (x2, y2) = branch or (points[0], points[-1])
        slope = (y2 - y1) / (x2 - x1) if x1 < x2 else Q(0)
        vals = [y - x * slope for x, y in points]
        intercept = max(vals)
        split = intercept - min(vals) > target and lev < 27 and h < j
        out.append(
            (
                int(split),
                ((intercept + slope * h) * scale).ceil(),
                ((intercept + slope * j) * scale).ceil(),
            )
        )
        if split:
            mid = (h + j) / 2
            make(h, mid, [p for p in pieces if p[0] <= mid], lev + 1)
            make(mid, j, [p for p in pieces if p[1] >= mid], lev + 1)

    out = []
    make(l, r, T, 0)
    return out


def verify(data, dest, precision):
    assert __debug__ and precision >= 3
    leg, side, N = (data[s] for s in ("leg", "side", "N"))
    c = 1 - Q(2000, 4000 + leg)
    a = Q(1, 2) - Q(side, 8000)
    assert 0 <= leg <= 40 and 0 <= side <= 40 and a <= c and N > 2
    unit = data["units"]
    assert unit > 0

    def decode(key):
        return [Q(x, unit) for x in data[key]]

    B = decode("B")
    C = decode("knots")
    eta = Q(data["eta"], unit)
    marked = Q(data["marked"], unit)
    assert min(B + C + [eta, marked]) >= 0
    G = data["G"]
    d = len(G) - 1
    assert 6 <= d <= 16 and 0 < len(B) <= 2 * d
    A = []
    for i, Z in enumerate(G):
        k = d + 2 - i + int(i == 0)
        assert len(Z) == k and all(len(r) == k for r in Z)
        A.append([[Q(dotrow(r, s), unit**2) for r in Z] for s in Z])
    rhs = A[0][0][0] + sum(B) + (N - 1) * eta
    print(
        "widths",
        leg,
        side,
        "N",
        N,
        "degree",
        d,
        "bound",
        rhs,
        "<",
        Q((rhs * 100000).floor() + 1, 100000),
    )
    target = {0: (6999, Q(513)), 2: (7031, Q(517)), 10: (7161, Q(2626, 5))}
    assert leg == side and N == target[leg][0] and rhs < target[leg][1]
    A[0] = [r[1:] for r in A[0]]
    # Keep the first row for the univariate edge part.
    row = A[0].pop(0)
    limits = [(-Q(1), a), (a, c)]
    cells = []
    for i in (0, 1):
        H = pieces(a, c, C, i, marked)
        X = list(H)
        assert X[0][0] == limits[i][0] and X[-1][1] == limits[i][1]
        assert all(x[1] == y[0] for x, y in zip(X, X[1:]))
        V = vector(t, i, d)
        F = zonal(t, B, 16) + i - eta - 2 * dotrow(row, V)
        for k, M in enumerate(A):
            Y = V[: len(M)]
            F += quad(M, Y, Y) * (1 - t * t) ** k
        leaves = 0
        for l, r, num, _, q in X:
            leaves += check(-q * F - num, l, r) + check(q, l, r)
        diag = [(s * scale).ceil() for s in ordinates(F, *limits[i], 2 * d)]
        print("part", i, "pair pieces", leaves, flush=True)
        for active in (0, 1):
            T = [(l, r, num - (N - 2) * active * charge, v) for l, r, num, charge, v in X]
            tree = majorize(T, *limits[i], Q(1, 10**precision))
            print("  active", active, "tree", len(tree), flush=True)
            cells.append((diag, tree))
    with open(dest, "w") as f:
        print(d, a.p, a.q, c.p, c.q, file=f)
        for diag, tree in cells:
            print(*diag, file=f)
            print(len(tree), file=f)
            for x in tree:
                print(*x, file=f)
        for i in range(4):
            m = (0,) * (3 - i) + (1,) * i
            out = tensor(triple(m, A), d, m, limits, N - 2)
            print(*out, file=f)
            print(
                "marked",
                i,
                "coefficients",
                len(out),
                "bits",
                max(abs(int(z)).bit_length() for z in out),
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(
        json.loads(Path(sys.argv[1]).read_text()),
        sys.argv[2],
        int(sys.argv[3]) if len(sys.argv) > 3 else 7,
    )
