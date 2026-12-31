"""Assemble the bivariate Chebyshev coefficient matrices in real balls."""

from nodes import *
import angles
import sampling

length = N + 5
ij6 = series.pairs
small = range(6)
rows = range(length)
order = [(i, j) for i in rows for j in range(i + 1)]
L = series.radius_degrees
optimized = 153


def cheb(x, n):
    v = [R(1), x]
    for _ in range(2, n):
        v.append(2 * x * v[-1] - v[-2])
    return v[:n]


def at(s, n):
    return cheb((ball(s).sqrt() - ball(center)) / ball(width), n)


def change(m):
    # Rows are Chebyshev degrees, columns are interpolation nodes.
    return Mat(
        [
            [(R((2 * i + 1) * j) / (2 * m)).cos_pi() * (1 if j == 0 else 2) / m for i in range(m)]
            for j in range(m)
        ]
    )


def angular_mix():
    values = json.loads((here / "angles.json").read_text())
    assert len(values) == optimized and sampling.Jphys == L == 22
    active = optimized + L
    a = [[[R(0)] * len(ij6) for _ in range(L + 1)] for d in range(active)]
    total = Mat(6, 6)
    for j, u in enumerate(values):
        t = list(map(ball, u))
        h = dict(zip(ij6, t, strict=True))
        angles.positive(h)
        total += Mat(angles.matrix(h))
        for l, p in enumerate(sampling.products(j)):
            for d, x in p.items():
                if x:
                    v = ball(x)
                    a[d][l] = [b + v * c for b, c in zip(a[d][l], t)]
    return Mat([[x for v in column for x in v] for column in a]), total


def harmonics():
    # The helper is shared with the six-node calculation, here on all N radii.
    ctx.prec = 400
    old = series.points, series.pairs
    try:
        series.points = [x * x for x in radii()]
        series.pairs = pairs
        data = series.radial_sampling(report=False)
    finally:
        series.points, series.pairs = old
    return data


def symmetric(values, n):
    return Mat([[values[max(i, j), min(i, j)] for j in range(n)] for i in range(n)])


def forms(workers):
    g = grid(workers)
    h = harmonics()
    ctx.prec = 226
    W = change(N)
    V = change(length)
    # Interpolate radial coefficients at N roots, then evaluate on length roots.
    th = [(R(2 * i + 1) / (2 * length)).cos_pi() for i in rows]
    W0 = Mat([cheb(x, N) for x in th]) * W
    cardinal = Mat([at(s, 6) for s in points]).inv()
    point = Mat([cheb(x, 6) for x in th]) * cardinal
    tab = point.tolist()
    product = [
        [tab[a][i] * tab[b][j] + (tab[a][j] * tab[b][i] if j != i else 0) for a, b in order]
        for i, j in ij6
    ]
    cols = []
    for l in range(L + 1):
        H = W0 * symmetric({ij: h[l, *ij] for ij in pairs}, N) * W0.transpose()
        scalar = [H[a, b] for a, b in order]
        cols.extend([[x * y for x, y in zip(row, scalar)] for row in product])
    mix, T = angular_mix()
    # Row d, packed triangular column (a,b), evaluated at roots.
    corrections = mix * Mat(cols)
    diag = cardinal * T * cardinal.transpose()
    print(
        "grid",
        N,
        "degrees through",
        last,
        "basis size",
        length,
        "mixed degrees",
        corrections.nrows(),
        flush=True,
    )
    yield diag
    for d in range(last + 1):
        D = symmetric({ij: R(g[ij][d]) / unit for ij in pairs}, N)
        A = W0 * D * W0.transpose()
        if d < corrections.nrows():
            A += symmetric({ij: corrections[d, k] for k, ij in enumerate(order)}, length)
        yield V * A * V.transpose()


if __name__ == "__main__":
    assert __debug__
    worker = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    v = forms(worker)
    D = next(v)
    print("trace", float(D.trace()))
    w = Mat([at(points[2], length)])
    for d, A in enumerate(v):
        assert all(t.rad() < R("1e-20") for t in A.entries())
        if d in [0, 1, 7, 10, 14, 100, 170, 220]:
            print(d, float((w * A * w.transpose())[0, 0]), float(A.trace()))
    print("PASS")
