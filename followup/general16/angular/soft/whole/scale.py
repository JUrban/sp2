"""How close does the mixed certificate come to the elementary linear-programming limit?"""

from fractions import Fraction as Q
from math import comb


def values(t):
    Z = [Q(1), t]
    for k in range(1, 23):
        Z.append(((14 + 2 * k) * t * Z[-1] - k * Z[-2]) / (14 + k))
    return Z


def solve(rows):
    for k in range(len(rows)):
        z = rows[k][k]
        rows[k] = [y / z for y in rows[k]]
        for j in range(len(rows)):
            if j == k:
                continue
            rows[j] = [y - rows[j][k] * v for y, v in zip(rows[j], rows[k])]
    return [r[-1] for r in rows]


def envelope(t):
    t2 = t * t
    m = Q(1)
    w = Q(0)
    for k in range(13):
        w += comb(12, k) * t2 ** (12 - k) * (1 - t2) ** k * m
        m *= Q(2 * k + 1, 2 * k + 15)
    return w


if __name__ == "__main__":
    assert __debug__
    centers = [-97421, -55958, -43613, -14942, 17639]
    X = [Q(a + i, 10**5) for i in [0, 1] for a in centers] + [Q(1, 2)]
    assert min(X) >= -1 and max(X) <= Q(1, 2)
    P = list(map(values, X))
    b = solve([[row[k] for row in P] + [Q(-1)] for k in [*range(1, 10), 12, 13]])
    assert min(b) > 0
    assert 1 + sum(b) > Q(831378083, 100000)
    assert all(1 + sum(c * w for c, w in zip(b, col)) >= 0 for col in zip(*P))
    assert sum(c * envelope(t) for c, t in zip(b, X)) < Q(4, 5)
    print("Pair test on the contact sphere must cost more than 8313.78083")
    print(
        "11 nonnegative masses, degrees 1 through 23 by recurrence and 24+ by an absolute majorant"
    )
