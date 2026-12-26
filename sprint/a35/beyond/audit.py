"""Small rational checks and numerical cross-checks for the analytic proofs.

Run with Python 3, NumPy and SciPy.  The estimates in the proofs do not
depend on the floating-point cross-checks.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, exp, factorial, log, pi, prod, sqrt

import numpy as np
from scipy.integrate import quad, quad_vec

if not __debug__:
    raise RuntimeError("Enable assertions")


def difference_product(entries):
    return prod(x*x - y*y for x, y in combinations(entries, 2))


def normalization(m, p):
    return F(prod(factorial(m + 2*j + 1) for j in range(p)), 2**p)


def shifted(n, labels):
    return [F(n, 2) + u - j for j, u in enumerate(labels, 1)]


def dimension(n, labels):
    """Use the ordinary binomial row product, independent of the cut."""
    d = F(1)
    for i, a in enumerate(labels, 1):
        m = n - 2*i + 2
        d *= F(comb(m+a-3, a)*(2*a+m-2), m-2)
        for j, b in enumerate(labels[i:], i+1):
            d *= F((a-b+j-i)*(a+b+n-i-j), (a+j-i)*(a+n-i-j))
    assert d.denominator == 1
    return d


def cut_dimension(m, h):
    def row(x):
        return x * prod(x + F(m+1, 2) - j for j in range(1, m+1))
    return difference_product(h) * prod(map(row, h)) / normalization(m, len(h))


def residues(m, h, g):
    """Residues of M in barrier.md at the signed shifted labels."""
    b = F(m, 2)
    result = []
    for x, sign in product(h, (-1, 1)):
        u = sign*x
        z = u+F(1, 2)
        t = ((z+b) * prod(z*z-v*v for v in g)
             / (2*u*prod(u*u-v*v for v in h if v != x)))
        assert t >= 0
        if t:
            assert abs(z) >= b+1
            result.append((z, t))
    assert sum(t for z, t in result) == 1
    return result


def exact_checks():
    cells = vertices = 0
    for p, m in product(range(1, 6), (1, 2, 5, 6)):
        n = 2*p + m + 1
        rho = F(m+1, 2)
        binom = prod(F(n-2*j, 2*j) for j in range(1, p))
        scale = (2**(p-1)*factorial(p-1)*rho
                 * normalization(m+1, p-1)/normalization(m, p))
        assert scale*factorial(m)*binom == 1
        for vals in combinations_with_replacement(range(4), p):
            labels = vals[::-1]
            h = shifted(n, labels)
            assert cut_dimension(m, h) == dimension(n, labels)
            total = F(0)
            for mu in product(*(range(y, x+1) for x, y in zip(labels, labels[1:]))):
                g = shifted(n-1, mu)
                assert cut_dimension(m+1, g) == dimension(n-1, mu)
                total += factorial(p-1)*difference_product(g)*prod(2*x for x in g)
                weights = residues(m, h, g)
                b = F(m, 2)
                for t in (F(0), b/2, -b/3):
                    # Q of moments.md. The residue coefficient simplifies
                    # to T(z)*(z-b) on both sides of the cut.
                    q = ((t*t-b*b)*prod(t*t-x*x for x in g)
                         / prod((t-F(1, 2))**2-x*x for x in h))
                    assert q == 1 + sum(a*(z-b)/(t-z) for z, a in weights)
                    assert q > 0
                cells += 1
            assert total == difference_product(h)
            vertices += 1
    print("Exact Weyl, tile and rational identities passed for",
          vertices, "vertices and", cells, "interlacing pairs")


def harmonic_checks():
    """Evaluate the full degree recursion on rows of the one-type graph."""
    checked = 0
    for n, start in product((4, 5, 8, 15, 20, 101), range(11)):
        def transition(v):
            out = [F(0)]*(len(v)+1)
            for i, x in enumerate(v):
                down = F(i, 2*i+n-2)
                out[i+1] += x*(1-down)
                if i:
                    out[i-1] += x*down
            return out

        previous = [F(0)]*start + [F(1)]
        current = transition(previous)
        for k in range(1, 13):
            nxt = transition(current)
            for j in range(len(nxt)):
                back = previous[j] if j < len(previous) else 0
                nxt[j] = ((2*k+n-2)*nxt[j]-k*back)/(k+n-2)
            previous, current = current, nxt
            assert sum(nxt) == 1 and min(nxt) >= 0
            assert bool(nxt[0]) == (start == k+1)
            checked += 1
        # The isolated trivial label has J=0. Substitution before
        # enlarging the graph can incorrectly increase a coefficient.
        u, v = F(1), F(0)
        for k in range(1, 4):
            u, v = v, -k*u/(k+n-2)
        assert v == F(3, (n-1)*(n+1)) > 0
    print("Nonnegative full-graph Gegenbauer rows passed for", checked, "cases")


def exp_bounds(x):
    """Bounds for exp(x) for the small positive arguments used below."""
    assert 0 < x <= 3
    partial = sum(x**j / factorial(j) for j in range(17))
    return partial, partial + 2*x**17/factorial(17)


def tangent_checks():
    c = F(".985")
    rows = ((".13", "2.0402", "2.0403", ".9395", ".9398", ".171"),
            (".25", "1.3862", "1.3864", ".9564", ".9567", ".057"))
    for data in rows:
        s, lo, hi, qlo, qhi, emax = map(F, data)
        assert exp_bounds(lo)[1]*s < 1 < exp_bounds(hi)[0]*s
        assert (1/exp_bounds(F(".03")*hi)[1]-s*s)/(1-s*s) > qlo
        assert (1/exp_bounds(F(".03")*lo)[0]-s*s)/(1-s*s) < qhi
        # The lower bound f(q)>u is equivalent to (2/u-1)^2>1-q.
        u = 2-emax*lo/((1-c)*(1/s**2-1))
        assert 1 < u < 2 and (2/u-1)**2 > 1-qlo
    for qhi, bb, xx, ee, limit in ((".9567", ".647", ".047", ".171", "1.032"),
                                  (".985", ".771", ".25", ".057", "1.214")):
        qhi, b, x, e0, cap = map(F, (qhi, bb, xx, ee, limit))
        assert (2/(1+b/c)-1)**2 < 1-qhi
        assert exp_bounds(b*x)[1] < cap
        assert b + x*cap*b*b/2 < F(".87")
        assert e0 + cap*b*b/2 - F(".5") + x/6 < -F(".02")
    print("Rational scalar bounds in tangent.md passed")


def cut_check(m, labels, mu):
    n = 2*len(labels) + m + 1
    h = shifted(n, labels)
    g = shifted(n-1, mu)
    b = m/2
    outside = np.zeros(5)
    for z, t in residues(m, h, g):
        z = float(z)
        psi = .5*log((z+b)/(z-b))
        outside += float(t)*exp(-psi)*psi**np.arange(5)
    h = np.array(h, dtype=float)
    g = np.array(g, dtype=float)

    def integrand(y):
        # t=b*tanh(y). Factor the denominators at the singular endpoint.
        left = 2*b/(1+exp(-2*y))
        right = 2*b/(1+exp(2*y))
        ratio = (np.prod((g-b+left)*(g-b+right))
                 / np.prod((h-b-.5+left)*(h-b+.5+right)))
        density = ratio*(left*right)**1.5/(pi*b)
        return density*np.real((y-.5j*pi)**np.arange(5))

    inside = quad_vec(integrand, -60, 60, epsabs=1e-12, epsrel=1e-12)[0]
    return np.max(np.abs(outside+inside-np.array([1., 0, 0, 0, 0])))


def numerical_checks():
    cases = (((0,), ()), ((5,), ()), ((5, 5, 0), (5, 0)),
             ((5, 4, 3, 2), (5, 4, 2)), ((21, 12, 4, 2, 1), (16, 8, 2, 1)))
    error = max(cut_check(m, h, g) for m in (1, 2, 7, 30) for h, g in cases)
    print(f"Cut moments k=0..4 on 20 examples, maximum residual {error:.3g}")
    assert error < 1e-10
    for u in (0., .01, .1, .2, .5, .9, 1.):
        def weight(t):
            return sqrt(1-t*t)/(1-(1-u*u)*t*t)
        actual = quad(weight, 0, 1, epsabs=1e-10, epsrel=1e-10)[0]
        assert abs(2*(1+u)*actual/pi-1) < 1e-9
    print("Quadrature of the entropy pair weights passed")
    print("Gaussian trial approximations to the entropy quotient")
    for j in range(1, 7):
        mesh = 2.**(-j)
        poles = mesh*np.arange(1, 4**j+1)

        def trial(t):
            return mesh**2 + (2*mesh/pi)*np.sum(1/(poles**2+1-t*t))

        cost = quad(lambda t: 4*sqrt(1-t*t)*trial(t)/pi, 0, 1)[0]
        ent = quad(lambda t: log(trial(t)), 0, 1)[0]
        quotient = pi*exp(1-ent)*cost/2
        assert quotient >= 4
        print(f"  mesh 2^-{j}, quotient {quotient:.8f}")


if __name__ == "__main__":
    exact_checks()
    harmonic_checks()
    tangent_checks()
    numerical_checks()
