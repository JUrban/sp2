"""Exact Bernstein certificates for the four pole pairs. Needs python-flint."""
from math import comb
from flint import fmpq as Q, fmpq_poly as Polynomial

if not __debug__:
    raise RuntimeError("Enable assertions.")

# Coordinates and radii in thousandths, d in millionths. B in ten-thousandths.
profile = [(0, 0), (150, 108), (240, 168), (290, 194),
           (370, 121), (450, 63), (550, 0)]
raw = [(420, 111, 24), (985, 961, 57), (2481, 16180, 140), (4699, 767, 42)]
poles = [(Q(b, 10000), Q(d, 10**6), Q(r, 1000)) for b, d, r in raw]
t = Polynomial([0, 1])


def certify(poly, depth=0):
    """Cover [0,1] with intervals on which the Bernstein coefficients are positive."""
    k = poly.degree()
    assert depth < 20 and k >= 0 and poly[0] > 0 and poly(1) > 0
    scaled = [poly[j]/comb(k, j) for j in range(k+1)]
    if all(sum(comb(i, j)*scaled[j] for j in range(i+1)) > 0 for i in range(k+1)):
        return 1
    return certify(poly(t/2), depth+1) + certify(poly((1+t)/2), depth+1)


def main():
    q = Q(99999, 100000)
    assert 1+4*sum(d for b, d, r in poles) == Q(1072076, 10**6)
    assert Q(314, 461000)*(1+2*sum(d/r for b, d, r in poles)) < Q(12, 10000)
    assert all(0 < b < Q(47, 100) and Q(55, 100)-b > r for b, d, r in poles)
    assert all(0 <= 100*x <= 72*v for v, x in profile)
    for (a, c), (b, d) in zip(profile, profile[1:]):
        v = (a+(b-a)*t)/1000
        x = (c+(d-c)*t)/1000
        h = 1+x*x-v*v
        p = 2*(v*v-x*x)-(v*v+x*x)**2
        height = p*(1+p/2)*h*q-Q(124, 100)*x*v
        if not a:
            assert height[0] == height[1] == 0
            height = height//(v*v)
        cells = [certify(h-Q(69, 100)), certify(height),
                 certify(Q(4, 100)*Q(314, 100)*q*h-x*v)]
        # Clear the Q^2 and squared distance denominators successively.
        fit = q*h*h-Q(168, 10)*x*v*v
        den = h*h
        for B, weight, radius in poles:
            D = x*x+(v-B)**2
            cells.append(certify(D-radius**2))
            for square in (D, D+4*B*v):
                fit = fit*square-weight*den
                den = den*square
        cells.append(certify(fit))
        print("Segment", a, b, "positive Bernstein intervals", cells)


if __name__ == "__main__":
    main()
