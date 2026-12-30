"""Independent test in binary symplectic coordinates, using SymPy."""

from itertools import combinations
import sympy as s

Q = s.Rational


def paired(a, b):
    return (((a & (b >> 2)) ^ ((a >> 2) & b)) & 3).bit_count() % 2


planes = [
    frozenset((a, b, a ^ b))
    for a, b in combinations(range(1, 16), 2)
    if a ^ b > b and not paired(a, b)
]
assert len(planes) == 15
flags = [(i, P) for i in range(1, 16) for P in planes if i in P]
iso = [(0, P) for P in planes]


def weight(x, y, real, third):
    a, P = x
    b, R = y
    if not a:
        if b:
            return weight(y, x, real, third)
        if P == R:
            return 3
        return Q(26003 if P & R else 24014, 10000)
    if not b:
        if P == R:
            return Q(21, 8)
        if a in R:
            return Q(17, 8)
        return Q(19314 if P & R else 16814, 10000)
    if paired(a, b):
        if real:
            if P & R:
                return Q(-305 if third else -415, 1000)
            return Q(-805 if third else -892, 1000)
        if P & R:
            return Q(19226 if third else 10984, 10000)
        return Q(15069 if third else 8235, 10000)
    if x == y:
        return 4 if real else Q(23, 6)
    if P == R or a == b:
        return 3
    if a in R or b in P:
        return Q(21, 20) if real else Q(18883, 10000)
    return -Q(2, 5) if real else Q(11922, 10000)


t = s.symbols("t")
Z = [s.S.One, t / 4]
for j in range(1, 7):
    Z.append(s.expand(((2 * j + 14) * (t / 4) * Z[-1] - j * Z[-2]) / (j + 14)))
J = t * (t * t - 1) * (t * t - 4)
M = s.Matrix([[p.coeff(t, k) for p in Z] for k in range(8)]).inv()


def coeffs(p):
    p = s.expand(p)
    return list(M * s.Matrix([p.coeff(t, k) for k in range(8)]))


C = coeffs(J)
assert C == [0, Q(16, 3), 0, Q(4000, 33), 0, Q(6528, 11), 0, 0]
for p, k in [(t * J, Q(4, 3)), ((t + 3) * J, Q(4, 3)), ((t + 4) ** 2 * J, Q(32, 3))]:
    v = coeffs(p)
    assert min(v) >= 0 and v[0] == k
    print("zonal", *v)
assert min(v) > 0

for real in (False, True):
    marks = flags if real else flags + iso
    for third in (False, True):
        A = s.Matrix([[30000 * weight(x, y, real, third) for y in marks] for x in marks])
        assert A == A.T
        c = (-A).charpoly().all_coeffs()
        assert min(c) >= 0
        print("real", real, "third", third, "positive eigenvalues", sum(1 for a in c if a > 0) - 1)
    pairs = set(
        (weight(x, y, real, False), weight(x, y, real, True))
        for x in flags
        for y in flags
        if paired(x[0], y[0])
    )
    assert len(pairs) == 2
    for a, b in sorted(pairs):
        H = s.expand(t * J + a * (C[1] * Z[1] + C[5] * Z[5]) + b * C[3] * Z[3])
        if real:
            G = s.cancel(H / t)
            assert G.subs(t, 0) < 0 and G.subs(t, -2) > 0
            assert not s.Poly(G, t).count_roots(0, 1)
            assert not s.Poly(G, t).count_roots(-2, -Q(21, 20))
        print("cross", a, b, H.subs(t, Q(1, 2)), H.subs(t, -Q(3, 2)))
        assert all(H.subs(t, u) < 0 for u in (Q(1, 2), -Q(3, 2)))
