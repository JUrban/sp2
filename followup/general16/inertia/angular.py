"""Exact angular identities for the reciprocal shell argument. Python stdlib."""

from fractions import Fraction as Q


def zonal(d, x, b=1):
    """Normalized Gegenbauer Z_d(x sqrt(b)) divided by sqrt(b) if d is odd."""
    x = Q(x)
    h, k = Q(1), x
    if d == 0:
        return h
    for j in range(2, d + 1):
        a = x if j % 2 else x * b
        h, k = k, ((2 * j + 12) * a * k - (j - 1) * h) / (j + 13)
    return k


def solve(rows):
    a = [list(map(Q, r)) for r in rows]
    n = len(a)
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i])
        a[j], a[i] = a[i], a[j]
        a[i] = [x / a[i][i] for x in a[i]]
        for k in range(n):
            if k != i:
                a[k] = [x - a[k][i] * y for x, y in zip(a[k], a[i])]
    return [r[n] for r in a]


def interpolation(xs, ys, b=1):
    degrees = range(len(xs))
    # For b=2 the odd coefficients reported must be multiplied by sqrt(2).
    return solve(
        [[zonal(d, x, b) * (b if d % 2 else 1) for d in degrees] + [y] for x, y in zip(xs, ys)]
    )


def angular():
    x = [1 - Q(j, 4) for j in [0, *range(2, 9)]]
    plus = interpolation(x, [4320] + [0] * 7)
    minus = interpolation(x, [0] * 7 + [4320])
    assert plus[0] == minus[0] == 1
    assert min(plus) > 0 and all(abs(y) <= 7 * b for b, y in zip(plus, minus))
    for label, c in (("plus", plus), ("minus", minus)):
        assert sum(t * zonal(d, Q(3, 4)) for d, t in enumerate(c)) == 540
        print(label, *c)
    small = list(map(Q, ["1", "0", "45/11", "600/11", "0", "2040/11", "2584/11"]))
    assert all(c >= 0 for c in small) and sum(small) == 480 and small[0] == 1
    for j in [1, 2, 3, 4]:
        assert sum(t * zonal(d, 1 - Q(j, 2)) for d, t in enumerate(small)) == 0
    print("small", *small)
    cross = interpolation([Q(3 - j, 4) for j in range(1, 6)], [0, 1, 0, 0, 0], 2)
    assert cross[0] == Q(2, 9)
    ratio = 480 * sum(v * v * (2 if d % 2 else 1) / plus[d] for d, v in enumerate(cross))
    print("cross (odd degrees times sqrt(2))", *cross)
    print("cross expense", ratio, "< 174")
    assert ratio < 174
    # Degree at most six. Verify the expansion at seven points.
    x = [Q(j, 3) for j in range(-3, 4)]
    cap = interpolation(x, [(8 * t * t - Q(1, 4)) ** 2 * (8 * t * t - 2) for t in x])
    print("cap", *cap)
    assert cap[0] == Q(7, 96)
    ratio = sum(v * v / plus[d] for d, v in enumerate(cap) if d)
    print("cap norm squared", ratio, "< 64")
    assert ratio < 64
    # For y of squared length q and k uniform on the sphere of squared radius 2,
    # t=2 y.k has second, fourth and sixth moments q/2, 2 q^2/3, 4 q^3/3.
    q = 8
    print("moment test", Q(4 * q**3, 3) - 18 * Q(2 * q * q, 3) + 33 * Q(q, 2) - 16)
    assert Q(4 * q**3, 3) - 18 * Q(2 * q * q, 3) + 33 * Q(q, 2) - 16 > 0


def ideal(antipode):
    radii = [2224438, 3518950, 4379947, 5519036, 6909265, 8335134]
    deg = [2, 3, 5, 6, 7, 8]
    if antipode:
        radii.append(4 * radii[0])
        deg.append(11)
    u = [1 - Q(s, 2 * radii[0]) for s in radii]
    c = solve([[zonal(d, x) for d in deg] + [-1] for x in u])
    assert all(t >= 0 for t in c)
    assert all(1 + sum(t * zonal(d, x) for d, t in zip(deg, c)) == 0 for x in u)
    m = 1 + sum(c)
    print("ideal", antipode, "degrees", deg)
    print("coefficients (rounded)", *(round(float(t), 4) for t in c))
    print("ceiling (rounded)", round(float(m), 6))
    assert m < (5526 if antipode else 4869)


if __name__ == "__main__":
    assert __debug__
    angular()
    ideal(False)
    ideal(True)
