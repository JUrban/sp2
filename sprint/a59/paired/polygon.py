"""Exact integer checks for the displaced-pole proof at 4620df8."""
from flint import fmpz_poly as Poly

if not __debug__:
    raise RuntimeError("Enable assertions")

N = 10**7
# B, T, d, scaled by N.
terms = [
    (391163, 12, 798),
    (800104, 72779, 3798),
    (1196028, 279203, 7774),
    (1266377, 146082, 13234),
    (1702099, 769809, 15725),
    (1481609, 533290, 19045),
    (1953887, 937598, 22571),
    (2204404, 1140486, 24415),
    (2555058, 1449117, 17043),
    (2834252, 1580891, 21027),
    (2317710, 1380189, 6161),
    (3271862, 1727255, 33261),
    (3845788, 1440524, 4681),
    (3976821, 1162164, 7885),
    (4153384, 876040, 10101),
    (4374866, 556962, 12006),
    (4658948, 271410, 10729),
    (5037795, 531, 4255)
]
profile = [(1000*v, 1000*x) for v, x in [
    (0, 0), (900, 656), (1700, 1220), (2200, 1555), (2600, 1811),
    (3500, 2334), (4300, 1250), (4900, 575), (5500, 0)]]
t = Poly([0, 1])


def positive(f, depth=0):
    """Prove f>0 on [0,1] via coefficients of (1+t)^k f(1/(1+t))."""
    k = f.degree()
    assert depth < 24 and f[0] > 0 and f(1) > 0
    coeff = f.coeffs()
    transformed = Poly(coeff[::-1])(1+t)
    if all(c >= 0 for c in transformed.coeffs()):
        return 1
    left = Poly([c << (k-j) for j, c in enumerate(coeff)])
    return positive(left, depth+1) + positive(left(1+t), depth+1)


def parameters():
    assert len(terms) == 18
    assert 4*sum(d for b, a, d in terms)+N == 10938036
    for b, a, d in terms:
        assert 0 < a < b < 5500000 and d > 0 and b+a < N
        assert 1000*(b*b+a*a) < 345*N*N
        assert (N*N+a*a-b*b)**2 + (2*a*b)**2 < N**4
        assert any(u < b < v and (a-x)*(v-u) < (y-x)*(b-u)
                   for (u, x), (v, y) in zip(profile, profile[1:]))
    assert all(100*x < 73*v and x*x+v*v < 36*N*N//100 for v, x in profile[1:])
    assert sum(abs(x-y) for (_, x), (_, y) in zip(profile, profile[1:])) == 4668000
    print("Slope, poles, derivative parameters, vertex positions and variation pass")


def segment(u, y, w, z):
    v, x = u+(w-u)*t, y+(z-y)*t
    q = N**2+x*x-v*v
    p = 2*N**2*(v*v-x*x)-(v*v+x*x)**2
    height = 99999*p*(2*N**4+p)*q-248000*x*v*N**8
    if not u:
        assert p[0] == p[1] == height[0] == height[1] == 0
        p = Poly(p.coeffs()[2:])
        height = Poly(height.coeffs()[2:])
    # pi > 3.14
    counts = [positive(100*q-69*N**2), positive(p), positive(height),
              positive(4*314*99999*q-10**9*x*v)]
    num, den = Poly([0]), Poly([1])
    for b, a, d in terms:
        for l in (v+b, v-b):
            s = x*x+l*l-a*a
            D = ((x-a)**2+l*l)*((x+a)**2+l*l)
            assert D == s*s+4*a*a*l*l
            num = num*D + d*s*den
            den *= D
    # J = N * num / den. All factors of den are positive by the pole tests.
    fit = q*q*(99999*den-100000*N*num)-1490000*N*x*v*v*den
    counts.extend([positive(num), positive(fit)])
    print("Segment", u//1000, w//1000, "cells", counts)


if __name__ == "__main__":
    parameters()
    for (u, y), (w, z) in zip(profile, profile[1:]):
        segment(u, y, w, z)
