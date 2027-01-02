"""Independent arithmetic checks of holes.tex. Python 3.10+, no dependencies.

Use an explicit binary quadratic form and test the covariance on each
extension graph. Construct all pair-square blocks from intersections of
sets of labels, without using the graph spectrum or the Walsh sum formulas
in the proof. Only the reduction to representatives is needed from the paper.
"""

from fractions import Fraction


Q = [((i >> 4) & (i & 15)).bit_count() % 2 for i in range(256)]
P = range(256)
D = [i for i in P if Q[i]]


def chi(h, x):
    return 1 - 2 * (Q[h] ^ Q[x] ^ Q[x ^ h])


# Z[sqrt(145)]


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def minus(x, y):
    return x[0] - y[0], x[1] - y[1]


def times(x, y):
    return x[0] * y[0] + 145 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def divide(x, y):
    z = times(x, (y[0], -y[1]))
    a = y[0] * y[0] - 145 * y[1] * y[1]
    result = z[0] // a, z[1] // a
    assert times(result, y) == x
    return result


def positive(pair):
    a, b = pair
    if a >= 0 and b >= 0:
        return bool(a + b)
    if a <= 0 and b <= 0:
        return False
    return (a > 0) == (a * a > 145 * b * b)


def rank_psd(data, rational=False):
    """Fraction-free Schur complements, with zero row tests."""
    m = [row.copy() for row in data]
    n = len(m)
    assert all(len(r) == n for r in data)
    assert all(m[i][j] == m[j][i] for i in range(n) for j in range(i))
    den = 1 if rational else (1, 0)
    zero = 0 if rational else (0, 0)
    rank = 0
    for i in range(n):
        diag = m[i][i]
        if diag == zero:
            assert all(m[j][i] == zero for j in range(i + 1, n))
            continue
        assert diag > 0 if rational else positive(diag)
        rank += 1
        for j in range(i + 1, n):
            row = m[j]
            a = row[i]
            for k in range(i + 1, j + 1):
                if rational:
                    div, rem = divmod(diag * row[k] - a * m[k][i], den)
                    assert rem == 0
                    row[k] = div
                else:
                    row[k] = divide(minus(times(diag, row[k]), times(a, m[k][i])), den)
        den = diag
    return rank


def independent_clique(xs):
    if not xs:
        return True
    z = xs[0]
    span = {0}
    for i, x in enumerate(xs[1:], 1):
        if (x ^ z) in span or any(not Q[x ^ y] for y in xs[:i]):
            return False
        span.update([y ^ x ^ z for y in span])
    return True


def marked():
    marks = []
    for j, (d, degree, low, n) in enumerate(
        [
            (256, 120, -8, 16),
            (120, 56, -4, 16),
            (56, 27, -3, 12),
            (27, 16, -2, 12),
            (16, 10, -2, 10),
            (10, 6, -2, 9),
        ]
    ):
        ext = [x for x in P if independent_clique(marks + [x])]
        assert len(ext) == d
        adj = [[int(independent_clique(marks + [x, y])) for x in ext] for y in ext]
        assert all(sum(row) == degree for row in adj)
        assert n - j - 1 == degree // (-low)
        # Covariance divided by the positive mean, scaled by d*(-low).
        cov = [
            [d * (adj[i][k] - low * (i == k)) + low * (n - j) for k in range(d)]
            for i in range(d)
        ]
        assert all(not sum(row) for row in cov)
        rank = rank_psd(cov, True)
        assert rank < d - 1
        print(
            "marks",
            j,
            "extensions",
            d,
            "degree",
            degree,
            "size",
            n,
            "covariance rank",
            rank,
        )
        marks.append(ext[0])
    for n, value in [(16, (6561, 4096)), (12, (19683, 16384)), (10, (32805, 32768))]:
        assert Fraction(3, 4) ** 8 * n == Fraction(*value) > 1


def pair_square():
    # Denominator 1344 after dividing through by the two-site moment
    p2 = (1344, 0)
    p3 = (36, 12)
    p4dep = (51, -3)
    p4ind = (31, 1)
    assert times((112, 0), p3) == times((3, 1), p2)
    assert times((2, 0), plus(p4dep, times((27, 0), p4ind))) == times((1, 1), p3)
    for h in (0, 1, 17):
        ds = [x for x in D if chi(h, x) == 1]
        m = []
        for v in ds:
            row = []
            for w in ds:
                a = b = 0
                for z in P:
                    if not all(t == 0 or Q[t] for t in (z, z ^ v, z ^ w, z ^ v ^ w)):
                        continue
                    size = len({0, v, z, z ^ w})
                    if size == 2:
                        g = p2
                    elif size == 3:
                        g = p3
                    elif v == w:
                        g = p4dep
                    else:
                        g = p4ind
                    s = chi(h, z)
                    a += g[0] * s
                    b += g[1] * s
                row.append((a, b))
            m.append(row)
        rank = rank_psd(m)
        print("pair character", h, "order", len(ds), "rank", rank)
        assert rank == {0: 85, 1: 56, 17: 63}[h]
        if h == 17:
            tangency = [(459, 0) if x == h else (-11, 2) for x in ds]
            for row in m:
                z = (0, 0)
                for x, y in zip(row, tangency):
                    z = plus(z, times(x, y))
                assert z == (0, 0)


def dual():
    # Scale the combination of two pair-square tests by 8*459**2.
    r = (-11, 2)
    L = times((7, 0), times(minus((459, 0), r), minus((459, 0), r)))
    coeffs = [
        plus(
            times(L, (x, 0)),
            times(
                (8, 0),
                plus(
                    (459**2 * y, 0),
                    plus(times((459 * z, 0), r), times((w, 0), times(r, r))),
                ),
            ),
        )
        for x, y, z, w in [
            (2, 2, 0, 126),
            (32, 0, 0, 8064),
            (56, -56, 0, 504),
            (-216, 0, -3024, 15120),
        ]
    ]
    dh = times((56, 0), coeffs[0])
    dg = minus((0, 0), coeffs[1])
    d = minus((0, 0), coeffs[2])
    assert positive(d)
    assert positive(plus(dg, times((4, 0), d)))
    assert not positive(plus(dg, times((3, 0), d)))
    assert times((27, 0), coeffs[2]) == coeffs[3]
    assert times((4, 0), dh) == times((3, 1), plus(times((1, 1), d), times((2, 0), dg)))
    print("dual coefficients", coeffs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    marked()
    pair_square()
    dual()
    print("All checks passed.")
