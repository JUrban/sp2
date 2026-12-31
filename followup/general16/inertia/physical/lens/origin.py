"""Angular and radial series at the reference squared radius."""

from common import (
    L,
    Poly,
    R,
    ball,
    bessel,
    ctx,
    delta,
    factorial,
    gamma,
    integral,
    kernel,
    moment,
    q,
    r,
    radialpoly,
)


def radial_tail():
    # Bound Lth absolute moment of R by weighted Cauchy in y = a |x|^2.
    a, h = kernel("R", True)
    h *= (R.pi() / a) ** 8
    # h is the physical polynomial with standard radial density y^7/7!
    p, z, Q = radialpoly()
    assert L % 2 == 0
    beta = R(L + 8) / (2 * (len(h) + L))
    square = sum(
        v * factorial(7 + i) / (2 - beta) ** (8 + i) for i, v in enumerate((h * h).coeffs())
    )
    tail = (square * factorial(7 + L) / beta ** (8 + L)).sqrt() / 5040 / a ** (L // 2)
    extra = ball(gamma * r) * moment(Q, L // 2)
    estimate = (tail + extra) * (4 * R.pi() * ball(q).sqrt() * ball(delta)) ** L / factorial(L)
    print("spatial moment", float(tail), "Taylor bound before sampling", float(estimate))
    assert estimate < R("1.49e-15")


def profile_series(n=224, bn=68):
    # Phi(t) at squared frequency 2q(1-t), before radial shifts
    size = ball(1 + 4 * delta + 2 * delta**2)
    a, h = kernel("R")
    t = a * ball(2 * q)
    top = t * size
    magn = sum(abs(v) * (t * (size + 1)) ** i for i, v in enumerate(h.coeffs()))
    assert top / (n + 1) < R(".5")
    errR = magn * (-t).exp() * 2 * top**n / factorial(n)
    v = Poly([t, -t])
    exp = Poly([(-t).exp() * t**i / factorial(i) for i in range(n)])
    Phi = h(v) * exp

    # Q uses the transform of a compact radial polynomial on the unit ball
    p, z, Q = radialpoly()
    w = (2 * ball(q)) * R.pi() ** 2
    arg = w * (1 + size)
    assert arg / ((bn + 1) * (bn + 8)) < R(".5")
    errQ = 2 * ball(gamma * r) * integral(Q) * arg**bn * 5040 / factorial(bn) / factorial(bn + 7)
    coeff = [v * moment(Q, i) for i, v in enumerate(bessel(bn).coeffs())]
    print("absolute power tail", float(errR), float(errQ))
    assert errR + errQ < R("1e-20")
    return Phi - Poly(coeff)(Poly([w, -w])) * ball(gamma * r)


def mul_t(v):
    x = R(0)
    out = [x] * (len(v) + 1)
    for j, u in enumerate(v):
        g = u / (2 * j + 14)
        out[j + 1] += g * (j + 14)
        if j:
            out[j - 1] += g * j
    return out


def angular(Phi):
    a = Phi.coeffs()
    y = [a[-1]]
    for u in a[-2::-1]:
        y = mul_t(y)
        y[0] += u
    return y


def derivative(v):
    # Z'_j = sum_i 2(i+7) C_i(1) Z_i / C_j(1) for i=j-1,j-3,...
    c = [1]
    for j in range(1, len(v)):
        c.append(c[-1] * (j + 13) // j)
    carry = [R(0), R(0)]
    new = [R(0)] * (len(v) - 1)
    for i in range(len(v) - 2, -1, -1):
        p = i % 2
        carry[p] += v[i + 1] / c[i + 1]
        new[i] = carry[p] * (2 * (i + 7) * c[i])
    return new


def shifted(v):
    # Descending Taylor expansion with argument change
    # (t-1)(x+y)+txy-(x^2+y^2)/2, x,y scaled by delta.
    D = len(v)
    a = ball(delta)
    b = a * a
    half = -b / 2
    deriv = [v]
    for j in range(1, L):
        deriv.append([z / j for z in derivative(deriv[-1])])
    zero = [R(0)] * D
    data = {}
    for l in range(L - 1, -1, -1):

        def get(i, j):
            return data.get((max(i, j), min(i, j)), zero)

        y = {(0, 0): deriv[l] + zero[:l]}
        for k in range(1, L - l):
            for j in range(k // 2 + 1):
                i = k - j
                u = get(i - 1, j)
                h = get(i, j - 1)
                w = get(i - 1, j - 1)
                xx = get(i - 2, j)
                yy = get(i, j - 2)
                m = [a * (q + r) for q, r in zip(u, h)]
                t = mul_t([x + b * e for x, e in zip(m, w)])
                assert t[-1].is_zero()
                y[i, j] = [d - x + half * (p + g) for d, x, p, g in zip(t, m, xx, yy)]
        data = y
    return data


def coeffs():
    ctx.prec = 780
    radial_tail()
    poly = profile_series(224 if L == 38 else 258)
    v = angular(poly)
    ctx.prec = 182
    return shifted(v)


if __name__ == "__main__":
    ctx.prec = 780
    v = angular(profile_series())
    print("first coefficients", *[float(x) for x in v[:12]])
    radial_tail()
    ctx.prec = 182
    mat = shifted(v)
    print("radial coefficients", len(mat), "angular degrees", len(v))
    print("max width radius", float(max(x.rad() for row in mat.values() for x in row)))
    print(
        "degree tails",
        [
            (d, float(sum(abs(x) for row in mat.values() for x in row[d:])))
            for d in (120, 140, 165, 190, 205, 225, 250)
        ],
    )
    for d in (0, 1, 2, 9, 10, 20, 36, 55, 80):
        print(d, *[float(mat[i, j][d]) for i, j in [(0, 0), (1, 0), (2, 0), (1, 1)]])
