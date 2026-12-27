"""Exact test for contact sets, the second shell and projected partners."""

import json, sys
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "cone"))
sys.path.insert(0, str(home.parent))
from cone import check as C
from cone.check import x, P, E, D, basis, sturm

c = Q(15, 8)
W, V = 4320, 61440
ell = Q(7, 10000)
kap = (480 * ell - 1) / 72
sigma = Q(6, 1000)
pen = Q(18, 100)
mark = Q(9, 1000)
ke = Q(4)
ko = Q(205, 100)
slope = Q(4154 - 11, 100)
assert Q(4899, 1000) ** 2 > 24


def read_shell(data):
    assert len(data) == 6 and all(len(r) == 23 and all(type(b) is int for b in r) for r in data)
    f, g, h, r, s, w = [[Q(v, 10**17) for v in col] for col in data]
    # Impose the affine equation by rational correction of the even cross term.
    w[0] += (1 + sum(h) - 2 * (W * w[0] + V * h[0])) / (2 * W)
    assert 2 * (W * w[0] + V * h[0]) - sum(h) == 1
    for j in range(23):
        if j % 2:
            assert r[j] == s[j] == w[j] == 0
            assert f[j] > 0 and f[j] * h[j] > 24 * g[j] ** 2
        else:
            a = 0 if j else sigma
            block = [[f[j] + a, s[j] + a, g[j]], [s[j] + a, r[j] + a, w[j]], [g[j], w[j], h[j]]]
            assert all(Matrix([row[:k] for row in block[:k]]).det() > 0 for k in (1, 2, 3))

    def poly(data, scale):
        return sum(a * p for a, p in zip(data, basis(scale, 22), strict=True))

    G, H = poly(g, 24), poly(h, 36)
    assert G(0) < 0 and G(1) < 0 and 2 * G(2) < -ell and 2 * G(3) < -kap
    assert H(1) < 0 and H(2) < 0 and H(3) < 0 and H(4) < ell
    sturm(-G, -Q(4899, 1000), 1 - c)
    sturm(-H, -6, 2 - c)
    for pol in (poly(r, 16), poly(s, 16)):
        assert pol(0) < 0 and 2 * pol(1) < kap and pol(2) < 0
    F = poly(w, 24)
    assert F(0) < 0 and F(1) < 0 and 4 * F(2) < -ell and 4 * F(3) < -kap
    B = W * r[0] + V * w[0]
    qP = 2 * B - 2 * sum(r)
    qU = 2 * (W * s[0] + V * g[0]) - sum(f)
    base = W * (2 * sum(r) - B) + V * (sum(h) - W * w[0] - V * h[0])
    return poly(f, 16), qP, qU, base


def check(row):
    X0, H, lo, hi, dmin, dmax, k, L, d, tol, convex, tan, bias = row["parameters"]
    assert all(type(v) is int for v in row["parameters"])
    assert 2 <= dmin <= dmax <= W and 0 <= lo <= hi <= W and 0 <= H
    assert 225 <= X0 <= 400 and 3 <= k <= 7 and 3 <= L <= 6 and 1 <= d <= 12
    assert row["denominator"] == C.unit and (dmax <= 420 or H == 0)
    X = Q(X0, 100)
    z = (2 * x - c - X) / (X - c)
    T = [P([1]), z]
    for j in range(1, k):
        T.append(2 * z * T[-1] - T[-2])
    M = C.matrices(row["matrices"], k, L)
    diag, count = C.kernel(M, T, c, X, d)
    h = [Q(t, C.unit) for t in row["h"]]
    a = [Q(t, C.unit) for t in row["lam"]]
    assert len(h) == 3 and len(a) == 8 and min(h + a) >= 0
    f, qP, qU, base = read_shell(row["shell"])
    p = sum(b * t(-x) for b, t in zip(a[1:], C.zonal[1:], strict=True)) - a[0] + f(-x)
    assert all(p(t) < (kap if t == -1 else 0) for t in C.faces)
    p += h[0] * D.R(-x) + (h[1] + ke / W) * Q(3, 4) * D.W + (h[2] + ko / W) * E.R(-x)
    sturm(-p - diag, c, X)
    mu = (Q(6318, 10), 2160, Q(19440, 43))
    offset = M[0][0, 0] + sum(a[1:]) - sum(b * v for b, v in zip(h, mu, strict=True))
    p1 = pen + qP - qU + offset - (ke * mu[1] + ko * mu[2]) / W
    p2 = sum(h) + (ke + ko) / W
    best = None
    for delta in range(dmin, dmax + 1):
        n = W - delta
        if n < lo:
            break
        fixed = base + (qP - slope) * delta + sigma * delta**2 + p2 * n * delta - h[0] * n * H
        for u in (lo, min(n, hi)):
            cost = fixed + mark * (n - u) + u * (p1 + (u - 1) * a[0])
            assert cost < 0, (float(cost), delta, u)
            if best is None or cost > best[0]:
                best = cost, u, delta
    assert best is not None
    print(
        "Covered",
        X0,
        H,
        lo,
        hi,
        dmin,
        dmax,
        "minimum slack %0.6f at" % (-float(best[0])),
        best[1:],
        count,
        "coefficients",
    )
    return count


def coverage(rows):
    # For every consecutive pair in levels, the root parameter lies in (a,b].
    # Include the single value 2 in the first interval.
    levels = sorted({200, 400, *[r["parameters"][0] for r in rows], *[x for x, v in C.table]})
    for a, b in zip(levels, levels[1:]):
        H = max([0] + [v for x, v in C.table if x <= a])
        active = [
            r["parameters"][2:6]
            for r in rows
            if r["parameters"][0] >= b and r["parameters"][1] <= H
        ]
        for delta in range(2, W + 1):
            u = 0
            for lo, hi, d0, d1 in sorted(active):
                if d0 <= delta <= d1 and lo <= u:
                    u = max(u, hi + 1)
            assert u > W - delta, (a, b, delta, u)
    print("All heights, contact deficits and unpaired counts covered")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:]:
        for t in sys.argv[1:]:
            print(t, flush=True)
            check(json.loads(Path(t).read_text()))
    else:
        rows = json.loads((home / "shell.json").read_text())
        coverage(rows)
        print(sum(map(check, rows)), "off-diagonal coefficients")
