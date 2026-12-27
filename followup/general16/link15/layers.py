"""Delsarte coefficients and numerical inequalities in the covering lemma."""

from fractions import Fraction as Q


def multiply(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i + j] += x * y
    return out


def zonal(power):
    # Coefficients in t^power, on unit sphere in R^15.
    f = [Q(1)]
    for _ in range(power):
        g = [Q(0)] * (len(f) + 1)
        for j, z in enumerate(f):
            g[j + 1] += z * (j + 13) / (2 * j + 13)
            if j:
                g[j - 1] += z * j / (2 * j + 13)
        f = g
    return f


def test(R, roots, bound):
    f = [1]
    for root in roots:
        f = multiply(f, [-root, R])
    coef = [Q(0)] * len(f)
    for j, z in enumerate(f):
        for i, y in enumerate(zonal(j)):
            coef[i] += y * z
    assert min(coef) > 0 and sum(coef) == sum(f)
    assert sum(coef) / coef[0] == bound
    print(R, *(str(q) for q in coef), "bound", bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    c = Q(179, 100)
    a = c - 1
    assert 8 - c * c / 2 < min(2 * c * c, c * c + Q(14, 4), (c + 1) ** 2)
    assert 8 - (c + 1) ** 2 / 2 < min(a * a + Q(14, 4), c * c + 1, (c + 1) ** 2)
    assert Q(71, 25) ** 2 > 8 and 5 * (Q(71, 25) - 2) ** 2 < 4
    assert 8 - Q(25, 4) / 2 < Q(25, 4)
    assert 3049 + 2 * 408 + 16 + 2 + 1 == 3884
    test(4, [-4, -4, -2, -1, 0, 1, 2], Q(436050, 143))
    test(3, [-3, -1, 0, 0, 1], 408)
