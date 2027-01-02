"""Small independent checks on the algebra in wall.tex. Python 3.10+."""

from fractions import Fraction as Fr
from itertools import product


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x * y for x, y in zip(v, w)) for w in transpose(b)] for v in a]


def minus(a, b):
    return [[x - y for x, y in zip(v, w)] for v, w in zip(a, b)]


def orientations():
    # Orthogonal rotations carrying a physical to a label vector.
    u = [[0, 0, 1], [1, 0, 0], [0, -1, 0]]
    t = [[Fr(3, 5), Fr(4, 5), 0], [-Fr(4, 5), Fr(3, 5), 0], [0, 0, 1]]
    s = minus(u, t)
    for k in product(range(-4, 5), repeat=3):
        v = [[x] for x in k]
        x = mul(s, v)
        z = mul(u, v)
        assert 2 * mul(transpose(x), z)[0][0] == mul(transpose(x), x)[0][0]
    # Nonorthogonal reciprocal basis. Take B expressed in turns.
    k = [[1, 1, 0], [0, 1, 1], [0, 0, 1]]
    ik = [[1, -1, 1], [0, 1, -1], [0, 0, 1]]
    b = [[0, 3, 4], [-3, 0, -8], [-4, 8, 0]]
    r = 104729
    a = [[Fr(x, r) for x in row] for row in mul(transpose(ik), mul(b, ik))]
    assert a == [[-x for x in row] for row in transpose(a)]
    # U' = U(I+A) to first order. Compute absolute-to-label difference.
    delta = minus(
        transpose(u),
        transpose(
            mul(u, [[int(i == j) + a[i][j] for j in range(3)] for i in range(3)])
        ),
    )
    got = mul(transpose(k), mul(delta, mul(u, k)))
    assert [[r * x for x in row] for row in got] == b
    print("projected change and skew reconstruction OK")


def median():
    # s*min(E,1/s+sqrt(E/s))^2 <= 4E follows on both sides
    # of sE=1. Verify the form after setting x=sqrt(sE).
    for i in range(1, 10001):
        x = Fr(i, 1000)
        assert min(x * x, 1 + x) ** 2 <= 4 * x * x
    a = Fr(4, 5)
    assert 3 - 4 * a < 0 and 1 - 2 * a < 0 and 1 - a > 0
    print("median estimates and side exponents OK")


def cuts():
    lo, hi = Fr(-71, 2), Fr(73, 2)
    for i, j in product(range(-10, 11), repeat=2):
        v, w = Fr(i, 10), Fr(j, 10)
        g = Fr(1, 9)
        period = 2 * (hi - lo) + 2 * g
        # First and second original slabs, then the inverted upper neighbor
        left, right = lo + v, hi + w
        low, high = lo - v, hi - w
        bot, top = 2 * hi - high + g, 2 * hi - low + g
        assert bot - right == left + period - top == g
        assert top - period == 2 * lo - low - g
        assert bot - period == 2 * lo - high - g
    for i in range(1, 10001):
        d = Fr(i, 10000)
        assert (2 - 2 * d) ** 2 + 16 * d > 4
    print("reflected cuts and vertical guard OK")


if __name__ == "__main__":
    orientations()
    median()
    cuts()
