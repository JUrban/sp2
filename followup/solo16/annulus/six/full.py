"""Exact arithmetic in full.md. Only uses Python's standard library."""

from fractions import Fraction as F
from math import factorial, prod


def normalized(t, degree=11):
    t = F(t)
    z = [F(1), t]
    for j in range(1, degree):
        z.append(((2 * j + 14) * t * z[-1] - j * z[-2]) / (j + 14))
    return z


def expansion(fun, degree):
    a = []
    for j in range(degree + 1):
        t = F(2 * j - degree, degree)
        a.append(normalized(t, degree) + [fun(t)])
    for i in range(len(a)):
        z = a[i][i]
        assert z
        a[i] = [v / z for v in a[i]]
        for k, r in enumerate(a):
            if k != i:
                a[k] = [x - r[i] * y for x, y in zip(r, a[i])]
    return [r[-1] for r in a]


def Q2(t):
    return t * (t - 1) * (t - 4)


def H(t):
    return (3 * t - 1) * prod(t - j for j in range(-6, 4)) * F(1, 1122 * factorial(10))


def p_even(j, x, d):
    # Computes P_j(x/sqrt(d)) by the homogeneous recurrence.
    z = [F(1), F(x)]
    for i in range(1, j):
        z.append(((2 * i + 14) * x * z[-1] - i * d * z[-2]) / (i + 14))
    assert j % 2 == 0
    return z[j] / d ** (j // 2)


def test():
    q = expansion(lambda t: Q2(12 * t * t), 6)
    assert q == [0, 0, F(90, 11), 0, 255, 0, F(8721, 11)]
    assert 4 * Q2(F(9, 4)) + 12 * Q2(F(1, 4)) == -F(45, 4)
    h = expansion(lambda t: H(6 * t), 11)
    assert all(v > 0 for v in h)
    lower = {4: F(".044"), 6: F(".152")}
    for j, v in lower.items():
        assert h[j] > v
    print("H coefficients", *h)
    for k, target in enumerate((163091, 72884, 22689, 0), 1):
        n = (2**k - 1) * (2 ** (k - 1) + 1)
        d = 2 ** (2 * k - 2)
        r = 256 // 2**k
        cost = 0
        for j in (4, 6):
            a = 16 + 240 * normalized(0)[j]
            b = 64 * normalized(F(1, 2))[j] + 192 * normalized(0)[j]
            c = 256 * normalized(F(1, 4))[j]
            norm = n * (16 * (a - b) / r + (n - d) * b + d * c)
            assert norm >= 0
            cost += norm * q[j] ** 2 / lower[j] / F(45 * d, 4) ** 2
        print("k", k, "cost", cost, "upper", target)
        assert cost <= target
    hs = [H(F(j, 2)) for j in range(-9, 0, 2)]
    print("Fractional products", *hs)
    assert max(hs) < F(".0000056") < F(1, 164000)
    assert H(6) == 1 and H(4) == F(1, 102)
    assert all(H(j) == 0 for j in range(-6, 4))
    total = h[0]
    for j in (8, 10):
        a = 2 * sum(v * p_even(j, t, 24) for t, v in enumerate([630, 1080, 378, 72, 0]))
        b = 8640 * sum(v * p_even(j, t, 16) for t, v in enumerate([855, 1024, 280, 0, 1]))
        assert b > 0
        print("j", j, "mixed", a, "contact norm", b)
        total += h[j] * a * a / b
    assert total == F(1, 13056) == F(480, 61440 * 102)
    print("Projection coefficient", total)


if __name__ == "__main__":
    test()
