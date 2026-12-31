"""Integrate the certificate over the entire explicit positive Fourier spectrum.

The Jacobi approximation, atoms and bounds on the correction are from
thick/pair. This program assumes the positivity proof there has also
been checked. All shells, the continuous part and the tail contribute.
"""

from testpoly import polynomial
from config_new import sys, pair_root
from common import R, ctx, Poly, Q, ball, factorial, volume, r

sys.path.insert(0, str(pair_root))
import check

start = Q(19, 2)
end = 90


def exterior(A, U, n=610):
    a, _ = check.volumes()
    v = 1 + R(10**10) + a * 63000001
    rem = check.tail(n, ball(check.Z * end / start)) * v
    assert rem < R("1e-60")
    # Density is one plus the transform of A and the ball correction.
    # The Fourier transform of the L^2 error is at most sqrt(volume) times it.
    err = rem + a * R("1e-15")
    T = check.powers(A, n)
    g = check.roots(len(U))
    coef = []
    for i, f in enumerate(check.factors(n, 1 / ball(start))):
        y = sum(t * u for t, u in zip(check.jacobi_row(i, g), U))
        coef.append((T[i] + a * y) * f)
    coef[0] += 1
    return Poly(coef), err, v


def integrate(poly, u, low):
    # Integral on [low,infinity) with weight exp(-us).
    h = ball(low)
    p = poly(Poly([h, 1]))
    a = R(0)
    for j in range(p.degree(), -1, -1):
        a = (p[j] + a * (j + 1)) / u
    return a * (-u * h).exp()


def evaluate(p, A, B, U, cap=57587000):
    c = R.pi() ** 2 / 2
    v = volume()
    z = ball(check.RHO)

    def T(s):
        return p(s) * (-c * s).exp()

    atoms = sum(ball(w) * T(ball(x * start)) for x, w in B)
    first = sum(ball(w) * T(ball(x * start)) for x, w in B if x * start < 3)
    print("first peak, all atoms", float(first / z), float(atoms / z), flush=True)
    s = Poly([0, 1])
    D, err, sup = exterior(A, U)
    pol = s**7 * (8 * v) * p
    main = integrate(pol * D, c, start) - integrate(pol * D, c, end)
    # Cauchy-Schwarz, on the annulus and then using an infinite L2 bound
    a2 = integrate(pol * p, 2 * c, start)
    loss = err * (v * end**8 * a2).sqrt()
    # Beyond end all coefficients are negative after translation.
    assert all(x < 0 for x in p(Poly([end, 1])).coeffs())
    loss2 = sup * (-integrate(pol, c, end))
    print("continuous part", float(main / z), "errors", float(loss / z), float(loss2 / z))
    val = (atoms + main) / z
    lo = val - (loss + loss2) / z
    ub = val + (loss + loss2) / z
    margin = z * lo - ball(r) * cap
    print("estimates", float(lo), float(ub), "margin after scaling", float(margin))
    assert 0 < loss < z and 0 < loss2 < z
    return lo, ub, margin


def main():
    assert __debug__
    A, B = check.read()
    U, V = check.finite(A, B)
    ctx.prec = 3000
    p = polynomial()
    lo, ub, margin = evaluate(p, A, B, U)
    assert lo > 58476767 and ub < 58476770 and margin > 82000
    print("PASS")


if __name__ == "__main__":
    main()
