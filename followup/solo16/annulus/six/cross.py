"""Independent check by finite Gegenbauer sums and Bernstein subdivision.
Only the standard library is needed. The input is the table in the paper.
"""

from fractions import Fraction as R
from math import comb, factorial, prod
import json
from pathlib import Path


def plus(*polys):
    return [sum((p[i] for p in polys if i < len(p)), R(0)) for i in range(max(map(len, polys)))]


def mul(*polys):
    a = [R(1)]
    for p in polys:
        b = [R(0)] * (len(a) + len(p) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(p):
                b[i + j] += u * v
        a = b
    return a


def scale(c, p):
    return [c * x for x in p]


def at(p, x):
    val = 0
    for v in p[::-1]:
        val = x * val + v
    return val


def lin(roots):
    return mul(*([R(-r), 1] for r in roots))


def rise(x, j):
    return prod(x + i for i in range(j))


def zonal(d, j, D, cross=False):
    a = [R(0)] * (j + 1)
    for k in range(j // 2 + 1):
        m = j - 2 * k
        q = (
            rise(R(d - 2, 2), j - k)
            * (-1) ** k
            * 2**m
            / R(comb(d - 3 + j, j) * factorial(k) * factorial(m))
        )
        a[m] = q / (D ** (m // 2) if cross else D**m)
    return a


def invert(d, p, D=1):
    a = [R(0)] * len(p)
    for i in range(len(p) - 1, -1, -1):
        z = zonal(d, i, D)
        a[i] = p[i] / z[i]
        p = plus(p, scale(-a[i], z))
    assert not any(p)
    return a


def solve(A):
    n = len(A)
    assert len(A[0]) == n + 1
    for i in range(n):
        k = next(j for j in range(i, n) if A[j][i])
        A[k], A[i] = A[i], A[k]
        A[i] = [x / A[i][i] for x in A[i]]
        for k, r in enumerate(A):
            if k != i and r[i]:
                A[k] = [x - r[i] * y for x, y in zip(r, A[i])]
    return [r[-1] for r in A]


def cond(G):
    A, B, C = [
        [sum((u[j] * z[j][t] for j in range(t, 23)), R(0)) for t in range(23)]
        for u, z in zip(G, base)
    ]
    q = lambda f, t: at(f, t)
    diff = lambda f, t: at([j * a for j, a in enumerate(f)][1:], t)
    return (
        [q(A, s) for s in (-2, -1, 0, 1, 2)]
        + [q(B, s) for s in range(-3, 4)]
        + [diff(B, s) for s in (-3, -2)]
        + [q(C, s) for s in [-6] + list(range(-4, 5))]
        + [diff(C, s) for s in range(-4, 0)]
        + [8640 * G[1][0] + 122880 * G[2][0] - q(C, 6)]
    )


def bern(p, a, b):
    # Directly check nonnegativity on the interval with endpoint zeros allowed.
    n = len(p) - 1
    w = [
        sum(comb(j, k) * a ** (j - k) * p[j] for j in range(k, n + 1)) * (b - a) ** k / comb(n, k)
        for k in range(n + 1)
    ]
    return [sum(comb(i, j) * w[j] for j in range(i + 1)) for i in range(n + 1)]


def sign(p, a, b, strict=False):
    a, b = R(a), R(b)
    if strict:
        assert min(at(p, a), at(p, b)) > 0
    todo = [(bern(p, a, b), 0)]
    count = 0
    while todo:
        r, d = todo.pop()
        assert d < 50 and min(r[0], r[-1]) >= 0
        if strict:
            assert min(r[0], r[-1]) > 0
        if min(r) >= 0 and max(r) > 0:
            count += 1
            continue
        lo = []
        hi = []
        while r:
            lo.append(r[0])
            hi.append(r[-1])
            r = [(u + v) / 2 for u, v in zip(r, r[1:])]
        todo.extend([(lo, d + 1), (hi[::-1], d + 1)])
    print("Bernstein", a, b, count)


base = [[zonal(16, j, D, D == 24) for j in range(23)] for D in (4, 24, 6)]
ell = R(23, 100000)
kap = (480 * ell - 1) / 72
cut = R(127, 40)


def certificate():
    tab = json.loads(Path(__file__).with_name("table.json").read_text())
    assert len(tab) == 23 and all(len(r) == 3 for r in tab)
    unknown = [(i, j) for i in range(3) for j in range(23) if tab[j][i] is None]
    G = [[R(v or 0, 10**10) for v in col] for col in zip(*tab)]
    rhs = (
        [0, 0, 0, kap, 0]
        + [0] * 5
        + [-ell / 2, -kap / 2]
        + [0] * 2
        + [0] * 9
        + [ell]
        + [0] * 4
        + [1]
    )
    fixed = cond(G)
    cols = []
    for i, j in unknown:
        G[i][j] = 1
        cols.append([v - u for u, v in zip(fixed, cond(G))])
        G[i][j] = 0
    cols.append([v - u for u, v in zip(fixed, rhs)])
    assert len(cols) == 30
    for (i, j), v in zip(unknown, solve(list(map(list, zip(*cols))))):
        G[i][j] = v
    assert cond(G) == rhs
    for j, (u, v, w) in enumerate(zip(*G)):
        assert u > 0 and w > 0 and u * w > v * v * (24 if j % 2 else 1)
    print("23 Gram determinants positive")
    f, g, h = [plus(*(scale(u, p) for u, p in zip(row, z))) for row, z in zip(G, base)]
    p = at(f, -4)
    assert p > 0
    sign(scale(-1, f), -3, -2)
    sign(plus(scale(-1, f), [-p, -p / 3]), -cut, -3)
    sign(plus(scale(-1, f), [-3 * p, -p]), -4, -cut)
    assert R(4899, 1000) ** 2 >= 24
    # Cancel internal double roots before bisection. Endpoints are checked directly.
    for a, top, roots in [(-R(4899, 1000), g, [-3, -2]), (-6, h, [-4, -3, -2, -1])]:
        v = scale(-1, top)
        for r in roots * 2:
            out = []
            for z in v[::-1]:
                out.append(z + (r * out[-1] if out else 0))
            assert not out.pop()
            v = out[::-1]
        sign(v, a, -1 if top == g else 0)

    def val(n, m):
        u, v, w = [row[0] for row in G]
        return n * n * u + 2 * n * m * v + m * m * w - n * (at(f, 4) + p) - m * at(h, 6)

    # First differences of the quadratic at the reference numbers.
    c = val(4320, 61440)
    q = (val(4321, 61440) - val(4319, 61440)) / 2
    assert val(4320, 61441) - val(4320, 61439) == 2
    assert c < 0 and q - c / 2 < 37 and q - c - R(53, 12) * p < R("38.54")
    print("Linear coefficients", float(q - c / 2), float(q - c - R(53, 12) * p))
    return G


def single():
    b = invert(16, scale(R(3, 172), lin([-40, -3, -2, -1, 0, 1, 2])), 4)
    assert b[0] == 1 and min(b) > 0
    u = invert(16, lin([0, -2]), 2)
    assert 4319 * u[0] > 2 and (4319 * u[0] - 2) ** 2 > 4319 * sum(u[j] ** 2 / b[j] for j in (1, 2))
    t = lin([0, 1, 2, -R(18, 7), -1, -1])
    c = [[R(0)] * 7 for _ in range(7)]
    for j, v in enumerate(t):
        for i, w in enumerate(invert(16, [0] * j + [v], 2)):
            c[i][j] = w
    assert R(18, 7) ** 2 >= 4 * R(33, 20)
    p = plus(scale(4319, c[0][::2]), [-2 * v / 2**j for j, v in enumerate(t)])
    w = plus(*(scale(-4319 / b[i], mul(c[i], c[i])[::2]) for i in range(1, 7)))
    sign(p, R(1, 4), R(33, 20), True)
    sign(plus(mul(p, p), w), R(1, 4), R(33, 20), True)
    f = lin([0, 0, 1, -1, 2, -2])
    assert 3 * at(f, cut) < 2880 == at(f, 4)
    f = lin([R(4 * j - 9, 15) for j in range(5)])
    h = invert(15, f)
    assert min(h) > 0 and sum(h) < 1559 * h[0]
    assert kap < 0 and 30 * (1 + 64 * kap + 406 * ell) + 490 * kap < 5


def full():
    f = lin([0, 0, 1, -1, 2, -2])
    q = invert(16, [v * 12 ** (i // 2) for i, v in enumerate(f)])
    assert q[0] == 0 and q[4] == 255 and q[6] == R(8721, 11)
    assert 4 * at(f, R(3, 2)) + 12 * at(f, R(1, 2)) == -R(45, 4)
    for k in range(1, 5):
        d = 2 ** (2 * k - 2)
        n = 2 * d + 2 ** (k - 1) - 1
        size = 2 ** (8 - k)
        bound = 0
        for j, h in [(4, R(44, 1000)), (6, R(152, 1000))]:
            p = zonal(16, j, 1)
            same = 1 + (size // 4 - 4) * at(p, R(1, 2)) + (size - size // 4 + 3) * at(p, 0)
            orth = size // 4 * (at(p, R(1, 2)) + 3 * at(p, 0))
            frac = size * at(p, R(1, 4))
            norm = R(16, size) ** 2 * n * size * (same + (n - 1 - d) * orth + d * frac)
            assert norm >= 0
            bound += q[j] ** 2 * norm / h / R(45 * d, 4) ** 2
        assert bound < 164000
    H = scale(R(1, 1122 * factorial(10)), mul([-1, 3], lin(range(-6, 4))))
    assert at(H, 4) == R(1, 102) and at(H, 6) == 1
    assert max(at(H, R(j, 2)) for j in range(-9, 0, 2)) < R(56, 10**7) < R(1, 164000)
    h = invert(16, H, 6)
    assert min(h) > 0 and h[4] > R(44, 1000) and h[6] > R(152, 1000)
    value = h[0]
    for j in [8, 10]:
        p = zonal(16, j, 24, True)
        a = sum(2 * r * at(p, t) for t, r in enumerate([630, 1080, 378, 72]))
        p = zonal(16, j, 4)
        b = sum(8640 * r * at(p, t) for t, r in enumerate([855, 1024, 280, 0, 1]))
        assert b > 0
        value += h[j] * a * a / b
    assert value == R(1, 13056)
    print("Full contact case checked from monomial coefficients")


if __name__ == "__main__":
    full()
    certificate()
    single()
    print("Independent verification passed")
