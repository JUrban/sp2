"""Two projections of the contact set. Rational sphere moments and Bernstein rectangles."""

from pathlib import Path
from math import comb, prod, isqrt
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as P, fmpq_mpoly_ctx
import sys, json

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "six"))
from verify import expansion, sturm, x

idx = [(k - 2 * j, 2 * j) for k in range(7) for j in range(k // 2 + 1)]
b = expansion(Q(3, 4) * (x + Q(283, 100)) * x * (x * x - 1) * (x * x - 4), 4)
assert b[0] == 1 and min(b) > 0
table = json.loads((home / "projections.json").read_text())
assert len(table) == 14 and all(len(r) == len(idx) for r in table)
rows = [[Q(t, 10**10) for t in r] for r in table]
u, v = fmpq_mpoly_ctx.get(("u", "v")).gens()
N = 4010
ranges = [148, 140, 136, 130, 120, 106, 100, 90, 80, 75, 60, 40]
levels = [66, 240, 400, 700, 1500, 3700, 6200, 10000, 15600, 19500, 27500]


def moment(i, j):
    if i % 2 or j % 2:
        return Q(0)
    return Q(
        prod(range(1, i, 2)) * prod(range(1, j, 2)) * 4 ** ((i + j) // 2),
        prod(range(16, 16 + i + j, 2)),
    )


def energy(l):
    # l consists of univariate polynomials in the length of the sum vector.
    a = [sum(t * moment(i + r, j + s) for t, (r, s) in zip(l, idx)) for i, j in idx]
    previous = a[0] ** 2
    loss = P([0])
    for degree in range(1, 7):
        terms = [(i, j) for i, j in idx if i + j <= degree]
        M = Matrix([[moment(i + r, j + s) for r, s in terms] for i, j in terms]).inv()
        total = sum(a[i] * a[j] * M[i, j] for i in range(len(terms)) for j in range(len(terms)))
        h = comb(degree + 15, 15) - (comb(degree + 13, 15) if degree >= 2 else 0)
        loss += h * (total - previous) / b[degree]
        previous = total
    return a[0], loss


def decompose(a):
    low = []
    high = []
    for row in a:
        left = []
        right = []
        while row:
            left.append(row[0])
            right.append(row[-1])
            row = [(i + j) / 2 for i, j in zip(row, row[1:])]
        low.append(left)
        high.append(right[::-1])
    return low, high


def check(a, d=0):
    if min(map(min, a)) > 0:
        return 1
    assert min(a[0][0], a[0][-1], a[-1][0], a[-1][-1]) > 0 and d < 64
    return sum(check(t, d + 1) for t in decompose(list(zip(*a))))


def positive(f):
    terms = f.to_dict()
    m, n = map(int, f.degrees())
    a = [
        [
            sum(
                t * Q(comb(k, i) * comb(l, j), comb(m, i) * comb(n, j))
                for (i, j), t in terms.items()
                if i <= k and j <= l
            )
            for l in range(n + 1)
        ]
        for k in range(m + 1)
    ]
    return check(a)


def tiny(lo, hi, c):
    # Use normalized orthogonal directions, varying s=sqrt(r) and z independently.
    mu, loss = energy([P([q]) for q in c])
    assert mu.degree() == loss.degree() == 0
    assert N * mu[0] > 8 and (N * mu[0] - 8) ** 2 > N * 420 * loss[0]
    pair = sum(t * (x / 2) ** i * ((16 - x * x) / 4) ** (j // 2) for t, (i, j) in zip(c, idx))
    sturm(4 - pair, lo, hi)
    assert c[0] < 0
    s = lo + (hi - lo) * u
    D = 16 - s * s
    count = 0
    for z, b0 in [(-2 * v, 1), (4 * v - 2, 2)]:
        f = sum(t * z**i * (s * z - 2 * b0) ** j * D ** (3 - j // 2) for t, (i, j) in zip(c, idx))
        count += positive(-f)
    if lo >= Q(1, 2):
        # z=-h/s, y=-h/sqrt(D), with 1<=h<=2s.
        h = 1 + (2 * s - 1) * v
        f = sum(t * (-h) ** (i + j) * s ** (6 - i) * D ** (3 - j // 2) for t, (i, j) in zip(c, idx))
        count += positive(-f)
        f = sum(t * x ** (6 - i) * (16 - x * x) ** (3 - j // 2) for t, (i, j) in zip(c, idx))
        sturm(-f, lo, hi)
    else:
        assert hi <= Q(1, 2)
    print("Short pair on", lo, hi, "covered by", count, "rectangles")


def up(a):
    K = 10**8
    u0 = Q(1 + isqrt(int((a * K**2).floor())), K)
    assert u0**2 > a
    return u0


def test(c, low, hi, H):
    def val(a, b):
        return sum(t * (a + b) ** i * (a - b) ** j for t, (i, j) in zip(c, idx))

    for a in range(3):
        for j in range(3):
            if (a + j) ** 2 <= 4 * hi:
                assert val(a, j) < 0
    for j in range(3):
        # One nonnegative product j and the other <= -1.
        t = j * (4 - hi / 2) / 4
        radius = up(hi * (16 - hi) * (4 - Q(j * j, 4)) / 16)
        lo = -t - radius
        end = min(-1, -t + radius)
        if lo <= end:
            sturm(-val(x, j), lo, end)
    if hi >= 1:
        y = (up(hi) - 1) * u
        positive(-val(-1 - y * (1 + v), -1 - y * (1 - v)))
    mu, loss = energy([t * x**i * (16 - x * x) ** (j // 2) for t, (i, j) in zip(c, idx)])

    def even(f):
        assert not any(list(f)[1::2])
        return P(list(f)[::2])

    pair = sum(t * (x / 2) ** i * (8 - x / 2) ** j for t, (i, j) in zip(c, idx))
    # Both special vectors contribute negatively on these intervals.
    sturm(-pair, low, hi)
    residual = N * even(mu)
    sturm(residual, low, hi)
    sturm(residual**2 - N * H * even(loss), low, hi)
    print("Pair test on", low, hi, "above", H)


if __name__ == "__main__":
    for c, l, r in zip(rows, [0, 25, 50], [25, 50, 64]):
        tiny(Q(l, 100), Q(r, 100), c)
    assert Q(64, 100) ** 2 > Q(40, 100)
    for c, low, hi, H in zip(rows[3:], ranges[1:], ranges, levels):
        test(c, Q(low, 100), Q(hi, 100), Q(H, 100))
