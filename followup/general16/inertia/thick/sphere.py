"""Check the two-sphere Gram estimate by rational polynomial arithmetic."""

from fractions import Fraction as Q
from math import comb, isqrt

from data import (
    P,
    errors,
    lam,
    left,
    levels,
    mmax,
    mmin,
    q,
    right,
    spheres,
    sup,
    threshold,
    upper,
)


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


def root(x, scale=10**14):
    return Q(isqrt((x.numerator * scale**2) // x.denominator), scale)


def cap(d, cut=870):
    # Lower bound N_d times the cap integral of Z_d^2.
    f = mul(
        mul(Z[d], Z[d]),
        [(-1) ** (j // 2) * comb(6, j // 2) if j % 2 == 0 else 0 for j in range(13)],
    )
    g = [Q(0)] + [v / (i + 1) for i, v in enumerate(f)]
    h = Q(0)
    for k in range(cut + 1, 1001):
        u = Q(k, 1000)
        h += root(1 - u**2) * (at(g, u) - at(g, u - Q(1, 1000)))
    return (comb(d + 15, 15) - comb(d + 13, 15)) * h * Q(3, 2)


def blocks():
    # In variables x, y, t for normalized radii 1+x, 1+y and direction cosine t.
    h = {
        (0, 0, 1): 1,
        (1, 0, 1): 1,
        (0, 1, 1): 1,
        (1, 1, 1): 1,
        (1, 0, 0): -1,
        (0, 1, 0): -1,
        (2, 0, 0): -Q(1, 2),
        (0, 2, 0): -Q(1, 2),
    }
    v = {}
    for c in reversed(p):
        a = {(0, 0, 0): c}
        for (i, j, k), r in v.items():
            for (l, m, n), s in h.items():
                key = (i + l, j + m, k + n)
                a[key] = a.get(key, 0) + r * s
        v = a
    L = len(p)
    A = [{} for _ in range(L)]
    for i, j in sorted(set((i, j) for i, j, k in v)):
        g = [v.get((i, j, k), Q(0)) for k in range(L)]
        for d in reversed(range(L)):
            u = g[d] / Z[d][d]
            if u:
                A[d][i, j] = u
                g = lin(L, [(1, g), (-u, Z[d])])
        assert not any(g)
    return A


def gram():
    r = Q(".000114")
    assert (1 - r) ** 2 * q < left < q < right < (1 + r) ** 2 * q
    assert (right - left) ** 2 / (4 * left) + 2 * right * (1 - (2 * Q(".87") ** 2 - 1)) < left
    assert P[0] == 1 and min(P) > 0 and sum(P) < 7178
    total = 0
    for d, b in enumerate(blocks()):
        assert b[0, 0] == P[d]
        u = {i: v for (i, j), v in b.items() if not j}
        assert all(b[j, i] == b[i, j] for i, j in b)
        if not d:
            h = sum(abs(v) * r**i for i, v in u.items() if i > 0)
            print("constant deviation <=", float(h))
            # w lies in [.996,1.004]. Use its variance about one.
            assert mmin * Q(".996") ** 2 > 7320
            assert mmin * (1 - h) ** 2 * (1 - Q(".004") ** 2 / Q(".996") ** 2) > 7364
        for i, x in u.items():
            for j, y in u.items():
                b[i, j] = b.get((i, j), 0) - x * y / P[d]
        cost = sum(abs(v) * r ** (i + j) for (i, j), v in b.items()) / cap(d)
        print("degree", d, "expense <=", float(cost))
        total += cost
    print("total angular error <=", float(total))
    assert total < 6


def radial_cost():
    val = 0
    for i, s in enumerate(spheres):
        if i == 0:
            continue
        if i == 1:
            s = (left + right) / 2
        z = 1 - s / (2 * q)
        eps = ((right - left) / 2 if i == 1 else Q("0.000001")) / (2 * q)
        g = [sum(p[k] * comb(k, j) * z ** (k - j) for k in range(j, len(p))) for j in range(len(p))]
        if i == 1:
            g[0] += lam * (1 - Q("6.9") * (s - q))
            g[1] += lam * Q("6.9") * 2 * q
            h = lam * 25 * (right - q) ** 2
        else:
            h = 0
        cost = (mmax if i == 1 else upper[i]) * (
            sum(abs(t) * eps**j for j, t in enumerate(g)) + h
        ) ** 2
        val += cost
    print("Cauchy weight squared <=", float(val))
    assert val < threshold**2


def main():
    gram()
    d = max(q - left, right - q)
    assert Q("6.9") * d + 25 * d * d < Q(".004")
    radial_cost()
    U, L = levels
    D = (sup[0] + L) * errors[0] + (sup[1] + U) * errors[1]
    alpha = lam / (U - L)
    r = 7320 * alpha
    s = threshold + alpha * D
    v = 7364 - 7178 - 6 - alpha * (U * L + 5000000**2 * Q(".00011") * errors[1] / 7320)
    print("minimum remaining discrepancy >=", float(v - s * s / (4 * r)))
    assert v - s * s / (4 * r) > 11


if __name__ == "__main__":
    assert __debug__
    main()
