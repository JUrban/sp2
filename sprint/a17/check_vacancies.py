"""Exact spherical polynomial checks in vacancies.md."""
from fractions import Fraction as F

ROWS = [
    (8, F(0), 0, [1, 1], 16),
    (12, F(1, 3), 0, [13, 112, 154], 257),
    (13, F(3, 7), 0, [-15, 951, 3655, 2941], 993),
    (14, F(3, 7), 0, [-10, 239, 1140, 1086], 1397),
    (15, F(3, 7), 0, [-15, 207, 1235, 1349], 1950),
    (16, F(1, 3), 0, [1, 16, 30], 752),
    (20, F(3, 7), 1, [-161, 264, 8344, 14352], 10419),
]


def product(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def check(n, s, exponent, p, bound):
    f = product(product(p, p), [-s, 1])
    if exponent:
        f = product(f, [1, 1])
    one = sum(f)
    # P_0 = 1, P_1 = t, recurrence normalized at 1.
    basis = [[F(1)], [F(0), F(1)]]
    for k in range(1, len(f)-1):
        poly = [F(0)] + [F(2*k+n-2, k+n-2)*x for x in basis[k]]
        for j, x in enumerate(basis[k-1]):
            poly[j] -= F(k, k+n-2)*x
        assert sum(poly) == 1
        basis.append(poly)
    for k in reversed(range(1, len(f))):
        coefficient = f[k] / basis[k][k]
        assert coefficient >= 0
        for j, x in enumerate(basis[k]):
            f[j] -= coefficient*x
    assert f[0] > 0 and not any(f[1:])
    assert one // f[0] == bound
    print(n, one / f[0], bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    for row in ROWS:
        check(*row)
