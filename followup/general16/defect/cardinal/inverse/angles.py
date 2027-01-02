"""Independent exact tests for the three spherical bounds in inverse.tex.
Only Python's standard library. Run with assertions enabled.
"""

from fractions import Fraction as Q
from math import comb, isqrt, lcm

# Squared radii in units of .001. The lower endpoint of the first bin is 4.
ends = (
    4330,
    4420,
    4480,
    4540,
    4600,
    4660,
    4720,
    4780,
    4840,
    4850,
    4925,
    5000,
    5075,
    5150,
    5225,
    5250,
    5350,
    5450,
    5550,
    5700,
    6000,
)

# Upper triangular entries. Multiply by 5020/10^9.
blocks = (
    (1777, 10125, 57755),
    (2788342, 255398, 627899),
    (18439309, 2722981, 3501916),
    (79196682, 16865804, 13871240),
    (247509201, 71651612, 45001107),
    (599073384, 227020782, 129565233),
    (1158182292, 564616552, 333898020),
    (1823955753, 1131935745, 764273891),
    (2347329332, 1860657633, 1518437332),
    (2464810036, 2513001792, 2586184437),
    (2070185633, 2776141335, 3722835580),
    (1354105339, 2456796408, 4457443928),
    (647242463, 1676438936, 4342186558),
    (206558417, 823078894, 3279744863),
    (34340793, 246353242, 1767284208),
    (4056542, 46202623, 526237349),
)


def coefficients(u, v):
    x, y = Q(u - 5000, 1000), Q(v - 5000, 1000)
    out = [Q(5020, 10**9) * (a + b * (x + y) + c * x * y) for a, b, c in blocks]
    out[0] += 1
    return out


def gegen(n):
    """Normalized Gegenbauer polynomials in the power basis."""
    p = [[Q(1)], [Q(0), Q(1)]]
    for k in range(1, n):
        p.append(
            [
                ((2 * k + 14) * x - k * y) / (k + 14)
                for x, y in zip([Q(0)] + p[-1], p[-2] + [Q(0)] * 2)
            ]
        )
    assert all(sum(x) == 1 for x in p)
    return p


def bernstein(f, hi):
    """Integer multiples of Bernstein coefficients over [-1,hi]."""
    n = len(f) - 1
    w = [
        (1 + hi) ** j
        * sum((-1) ** (k - j) * comb(k, j) * f[k] for k in range(j, n + 1))
        / comb(n, j)
        for j in range(n + 1)
    ]
    d = lcm(*(x.denominator for x in w))
    w = [x.numerator * (d // x.denominator) for x in w]
    return [sum(comb(i, j) * w[j] for j in range(i + 1)) for i in range(n + 1)]


def leaves(b, depth=0):
    """Certify negativity by dyadic subdivision, returning the leaf count."""
    assert b[0] < 0 and b[-1] < 0 and depth < 40
    if max(b) < 0:
        return 1
    l, r = [], []
    for k in range(len(b) - 1, -1, -1):
        l.append(b[0] << k)
        r.append(b[-1] << k)
        b = [a + c for a, c in zip(b, b[1:])]
    return leaves(l, depth + 1) + leaves(r[::-1], depth + 1)


def first():
    assert 4000 < ends[0] and ends[-1] == 6000
    assert all(i < j for i, j in zip(ends, ends[1:]))
    assert all(a > 0 and a * c > b * b for a, b, c in blocks)
    n = len(blocks) - 1
    p = gegen(n)
    pairs = count = 0
    for i, u in enumerate(ends):
        for v in ends[: i + 1]:
            e = 10**11
            num = (u + v - 4000) ** 2
            den = 4 * u * v
            top = isqrt((num * e**2) // den) + 1
            assert top**2 * den > num * e**2
            a = coefficients(u, v)
            f = [sum(a[k] * p[k][j] for k in range(j, n + 1)) for j in range(n + 1)]
            count += leaves(bernstein(f, Q(top, e)))
            pairs += 1
    print(len(blocks), "positive blocks,", pairs, "angular intervals,", count, "pieces")
    return [sum(coefficients(u, u)) for u in ends]


def linear(f, t):
    """Gegenbauer coefficients after multiplication by z-t."""
    g = [-t * a for a in f] + [Q()]
    for k, a in enumerate(f):
        g[k + 1] += a * Q(k + 14, 2 * k + 14)
        if k:
            g[k - 1] += a * Q(k, 2 * k + 14)
    return g


def count(s, endpoint, roots):
    f = linear([Q(1)], 1 - 2 / s)
    if endpoint:
        f = linear(f, Q(-1))
    for x in roots:
        for i in range(2):
            f = linear(f, Q(x, 1000))
    assert min(f) > 0
    v = sum(f) / f[0]
    print("Cumulative through", s, "degree", len(f) - 1, "upper bound", int(v))
    return int(v)


def second():
    a = count(Q(36, 5), True, [-730, -541, -336, -119, 103, 322, 530])
    b = count(Q(31, 4), False, [-795, -635, -454, -256, -49, 162, 368, 563])
    assert 0 < a <= 885000 and a < b <= 1564000
    return a, b


if __name__ == "__main__":
    assert __debug__
    for e, x in zip(ends, first()):
        print(e, "diagonal at most", -(-x // 1))
    second()
