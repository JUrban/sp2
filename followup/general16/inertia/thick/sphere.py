"""Check the two-sphere Gram estimate by rational polynomial arithmetic."""

from fractions import Fraction as Q
from math import comb, isqrt

from data import P, errors, lam, levels, lower, q, spheres, sup, threshold, upper, w


def lin(v, pairs):
    return [sum(c * b[i] for c, b in pairs if i < len(b)) for i in range(v)]


def mul(x, y):
    return lin(len(x) + len(y) - 1, [(b, [0] * i + x) for i, b in enumerate(y)])


def at(f, t):
    v = 0
    for b in reversed(f):
        v = v * t + b
    return v


def angular():
    Z = [[Q(1)], [Q(0), Q(1)]]
    for i in range(2, len(P)):
        Z.append(lin(i + 1, [(Q(2 * i + 12, i + 13), [0] + Z[-1]), (-Q(i - 1, i + 13), Z[-2])]))
    return Z


Z = angular()
p = lin(len(P), list(zip(P, Z)))


def coefficients(r, s):
    # Coefficient in odd degree must be multiplied by sqrt(b).
    a = 1 - (r + s) / (2 * q)
    b = r * s / q**2
    v = [
        b ** (j // 2) * sum(p[i] * comb(i, j) * a ** (i - j) for i in range(j, len(p)))
        for j in range(len(p))
    ]
    out = [Q(0)] * len(v)
    for i in reversed(range(len(p))):
        out[i] = v[i] / Z[i][i]
        v = lin(len(v), [(1, v), (-out[i], Z[i])])
    assert not any(v)
    return out


def root(x, scale=10**14):
    return Q(isqrt((x.numerator * scale**2) // x.denominator), scale)


def cap(d):
    # Lower bound N_d times the cap integral of Z_d^2.
    f = mul(
        mul(Z[d], Z[d]),
        [(-1) ** (j // 2) * comb(6, j // 2) if j % 2 == 0 else 0 for j in range(13)],
    )
    g = [Q(0)] + [v / (i + 1) for i, v in enumerate(f)]
    h = Q(0)
    for k in range(871, 1001):
        u = Q(k, 1000)
        h += root(1 - u**2) * (at(g, u) - at(g, u - Q(1, 1000)))
    return (comb(d + 15, 15) - comb(d + 13, 15)) * h * Q(3, 2)


def main():
    a, b = spheres[:2]
    A = coefficients(a, a)
    B = coefficients(a, b)
    C = coefficients(b, b)
    assert 2 * Q(".87") ** 2 - 1 > 1 - a / (2 * b)
    penalties = [Q(0)] * 6 + list(map(Q, [".0001", ".0005", ".0005", ".037", ".164", ".0001"]))
    total = 0
    for i, u in enumerate(penalties):
        if i % 2:
            A[i] *= a / q
            C[i] *= b / q
        det = (A[i] + u) * (C[i] + u) - B[i] ** 2 * (a * b / q**2 if i % 2 else 1)
        assert det >= 0 and min(A[i], C[i]) + u >= 0
        if u:
            h = cap(i)
            total += u / h
            print("degree", i, "cap cost <=", float(1 / h), "shift", float(u))
    print("total angular error <=", float(total))
    assert total < 6
    assert P[0] == 1 and sum(P) < 7178
    for j in (lower, upper):
        for k in (lower, upper):
            u, v = j[0] * w[0], k[1] * w[1]
            M = u * w[0] + v * w[1]
            assert M > 7373
            # Verify the moment bound below at the four corners.
            E = A[0] * u * u + 2 * B[0] * u * v + C[0] * v * v
            assert E > 7373 * M
    # E-7373 M increases in both variables throughout the rectangle.
    u, v = lower[0] * w[0], lower[1] * w[1]
    assert min(A[0], B[0], C[0]) > 0
    assert 2 * (A[0] * u + B[0] * v) > 7373 * w[0]
    assert 2 * (B[0] * u + C[0] * v) > 7373 * w[1]
    print("M > 7373, constant contribution > 7373 M")
    radial = 0
    for i, s in enumerate(spheres):
        z = 1 - s / (2 * q)
        eps = Q(0) if i < 2 else Q("0.000001") / (2 * q)
        # Exact interval by expansion about z.
        g = [sum(p[k] * comb(k, j) * z ** (k - j) for k in range(j, len(p))) for j in range(len(p))]
        if i < 2:
            g[0] += lam * w[i]
        radial += upper[i] * sum(abs(t) * eps**j for j, t in enumerate(g)) ** 2
    print("Cauchy weight squared <=", float(radial))
    assert radial < threshold**2
    U, L = levels
    D = (sup[0] + L) * errors[0] + (sup[1] + U) * errors[1]
    alpha = lam / (U - L)
    r = 7373 * alpha
    s = threshold + alpha * D
    v = 7373 - 7178 - 6 - alpha * U * L
    print("minimum remaining discrepancy >=", float(v - s * s / (4 * r)))
    assert v - s * s / (4 * r) > 32


if __name__ == "__main__":
    assert __debug__
    main()
