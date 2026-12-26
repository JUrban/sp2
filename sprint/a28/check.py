"""Referee check for all three finite CSVs. No imports from the project."""
import csv
from fractions import Fraction
from math import comb, prod, lcm
from pathlib import Path
import sys
import flint
from flint import fmpz_poly, fmpq, arb, arb_poly, ctx


ROOT = Path(__file__).resolve().parents[2]
SOURCES = ("weighted", "sprint/a03", "sprint/a06")


def real(s):
    f = Fraction(s)
    return arb(fmpq(f.numerator, f.denominator))


def gegen(n, j):
    """Integer polynomial j! * C_j^{n/2}, directly from the binomial series."""
    coeffs = [0]*(j+1)
    coeffs[j] = prod(range(n, n+2*j, 2))
    for h in range(1, j//2+1):
        m = j-2*h
        a, rem = divmod(-coeffs[m+2]*(m+2)*(m+1), 2*h*(n+2*(j-h)))
        assert rem == 0
        coeffs[m] = a
    return fmpz_poly(coeffs)


def witness(n, k, u):
    v, w = u.numerator, u.denominator
    return (w*gegen(n, k)+(v+w)*k*gegen(n, k-1)+v*k*(k-1)*gegen(n, k-2))


def integer_mult(values):
    cs = list(map(Fraction, values.split()))
    scale = lcm(*(c.denominator for c in cs))
    return fmpz_poly([c.numerator*(scale//c.denominator) for c in cs])


def isolate(R, row):
    """Largest root bracket and derivatives from one translation in monomials."""
    k = R.degree()
    deriv = R.derivative()
    y = real(row['left'])
    for _ in range(7):
        y = (y-R(y)/deriv(y)).mid()
    eps = arb(2)**(-120-4*k)
    l, h = y-eps, y+eps
    assert 0 < l < h < arb(1)/2
    if 'right' in row:
        assert real(row['left']) < l and h < real(row['right'])
    s = l.union(h)
    assert R(l) < 0 < R(h)
    # Certify every positive-order derivative at every point of the bracket.
    T = R(arb_poly([s, 1]))
    assert T.degree() == k and T[0].contains(0)
    assert all(x > 0 for x in T.coeffs()[1:])
    a, b, d = (T[j]/T[1] for j in [2,3,4])
    return s, a, a*a-2*b, a**3-3*a*b+3*d


def certify_coeffs(poly, depth=0):
    """Check P(x)>0 on [0,infinity) including positive leading coefficient."""
    c = poly.coeffs()
    assert c[0] > 0 and c[-1] > 0 and depth <= 32
    if all(x >= 0 for x in c):
        return
    # (1+2x) covers [1,infinity], 1/(1+2x) covers [0,1].
    shift = fmpz_poly([1, 2])
    certify_coeffs(poly(shift), depth+1)
    certify_coeffs(fmpz_poly(c[::-1])(shift), depth+1)


def positive(P, a, b):
    """Exact polynomial positivity on a slightly enlarged rational interval."""
    den = 10**12
    lo = int((a*den).lower().floor().unique_fmpz())-1
    hi = int((b*den).upper().ceil().unique_fmpz())+1
    assert lo < a*den < b*den < hi
    d = P.degree()
    W = fmpz_poly([c*den**(d-j) for j,c in enumerate(P.coeffs())])
    A = W(fmpz_poly([lo,hi-lo]))
    B = fmpz_poly(A.coeffs()[::-1])(fmpz_poly([1,1]))
    assert B.degree() == d
    certify_coeffs(B)


def project(coeffs, n, ell):
    """Monomial projection onto H_ell, up to a known positive factor."""
    top = ell+2*((len(coeffs)-1-ell)//2)
    val = coeffs[top]
    for m in range(top, ell, -2):
        val = coeffs[m-2]+val*(m*(m-1))/((m-ell)*(n+ell+m-2))
    return val


def angular(n, k, R, G, s, u):
    # Plain monomial synthetic division followed by multiplication.
    a = R.coeffs()
    for j in range(k, 0, -1):
        a[j-1] += a[j]*s
    assert a[0].contains(0)
    p = arb_poly(a[1:])
    F = p*R
    f0 = project(F.coeffs(), n, 0)
    assert f0 > 0
    def K(j):
        return comb(n+j-1,j)+comb(n+j-2,j-1)
    given = (K(k)+real(u)*K(k-1))/(1+real(u))
    assert (F(1)/f0).overlaps(given)
    out = F*arb_poly(G)
    assert out.degree() == 2*k-1+G.degree()
    vals = out.coeffs()
    h0 = project(vals, n, 0)
    assert h0 > 0
    assert all(project(vals,n,ell)>0 for ell in range(1,len(vals)))
    return out(1)/h0


def integral(P, a, b):
    """Integrate P(x) x^3 exp(-x) / 6 via the polynomial part of a primitive."""
    # U - U' = x^3 P  gives primitive  -exp(-x) U(x).
    c = [arb(0)]*3 + P.coeffs()
    for i in range(len(c)-1,0,-1):
        c[i-1] += i*c[i]
    U = arb_poly(c)
    return ((-a).exp()*U(a)-(-b).exp()*U(b))/6


def radial(n, D, T, s, first, V, W, G, old):
    N = n-1
    c = (1-s)/N
    h = T/N
    C = 3/(6*N-2*T)
    Q = h.cosh()/(2*(1-s)*N)
    assert 0 < D < 4 < T < N
    assert (1-s)*(-D/N).exp() > arb(1)/2
    assert h.cosh()-(1-s)*((T-D)/N).exp() < s
    lower = s-c*T*(h.exp() if old else 1+C*T)
    upper = s+c*D
    assert 0 < lower < s < upper < 1 and Q*T<1
    assert G(1)>0
    if G.degree():
        positive(G,arb(-1),s)
        positive(-G.derivative(),lower,upper)
    A = 1-s**2
    L = 2*first - (n-3)*s/A
    curvature = (n-3)*(1+s**2)/(2*A**2)
    H = V + curvature
    J = H-2*W*c*D/3
    P = J-(L*c*D).exp()*(L.max(J*c*D))**2/2
    S = L*c-(-D/N).exp()/(2*N)
    assert L>0 and V>0 and W>0
    if old:
        assert L*c*D < 2*h
    else:
        assert J>0 and P>0 and S>0
    x = arb_poly([0,1])
    y2 = x**2*real('1/5')
    y4 = x**4*real('3/35')
    results = []
    for v in [arb(0),D]:
        total = arb(0)
        for low in [True,False]:
            a,b = (arb(0),D) if low else (D,T)
            diff = x-v
            left = low and v>0
            fplus = -diff if left else arb_poly([])
            fminus = arb_poly([]) if left else diff
            val = -diff+y2*Q
            if old:
                val += (diff**2+y2*(2*D*Q)+y4*Q**2)*(L*c*(2*h).exp())
                val += (fplus+fminus)**3*((H+V/2)*c**2*(3*h).exp())
            else:
                Z = fminus+fminus**2*C
                extra = Z**2-fminus**2+y2*fplus*(2*Q)+y4*Q**2
                val += diff**2*S+extra*(L*c)+Z**3*(H*c**2)+Z**4*(2*W*c**3/3)
                if low:
                    u = -x+D
                    tangent = u**3+u**2*(3*(v-D))
                    val -= tangent*(P*c**2*(1-D/(2*N))**3)
            total += integral(val,a,b)
        assert total < 0, (n, v, total)
        results.append(total)
    return results


def check(row, old):
    n,k = int(row['dimension']),int(row['degree'])
    assert n>=97 and k>=4 and row.get('parity','0')=='0'
    ctx.prec = 280+7*k
    u = Fraction(row.get('u','0'))
    assert u >= 0
    R = arb_poly(witness(n,k,u))
    G = integer_mult(row.get('multiplier','1'))
    s, first, V, W = isolate(R,row)
    ang = angular(n,k,R,G,s,u)
    ctx.prec = 200
    D = real(row['D'])
    T = real(row.get('T','16' if old else '24'))
    checks = radial(n,D,T,s,first,V,W,G,old)
    base = ang*((1-s)/2)**(arb(n)/2)
    true = base*2*(-D*n/(2*(n-1))).exp()
    upper = real(row['upper'])
    assert 0 < true < upper
    if old:
        assert upper < base*real(row['ratio_upper']) < base < real(row['comparison'])
    return base, true, upper, checks, G.degree(), 2*k+G.degree()


def load(src):
    with (ROOT/src/'certificates.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r['dimension']) for r in rows] == list(range(97,4097))
    return rows


def summary(data, names):
    print("Rows per source", len(data))
    for j, name in enumerate(names):
        rows = [r[j] for r in data]
        print(name, "strict upper bounds", len(rows), "positive coefficients", sum(r[5] for r in rows))
        print("nonconstant G", sum(r[4]>0 for r in rows), "max degree", max(r[4] for r in rows))
        for label, fn in [
            ("negative envelope at v=0",lambda r:-r[3][0]),
            ("negative envelope at v=D",lambda r:-r[3][1]),
            ("relative rounding slack",lambda r:r[2]/r[1]-1),
        ]:
            vals = list(map(fn,rows))
            i = min(range(len(vals)),key=lambda i:vals[i].lower())
            assert vals[i].lower()>0
            print("  smallest lower endpoint of",label,"at",97+i,vals[i].lower().str(15))
    assert all(r[2][4]>0 if n>=168 else r[2][4]==0 for n,r in enumerate(data,97))
    tests = [
        ("weighted / B", lambda w,a,b:w[2]/w[0],[".323"]),
        ("a03 / B",lambda w,a,b:a[2]/w[0],[".265",".25"]),
        ("a06 / B",lambda w,a,b:b[2]/w[0],[".265",".25",".125",".025",".0025",".00025",".00005",".00003"]),
        ("a06 / a03",lambda w,a,b:b[2]/a[2],["1",".5",".25",".1",".01",".001",".0005",".0002"]),
        ("a03 / weighted",lambda w,a,b:a[2]/w[2],["1"])
    ]
    for label, fn, thresholds in tests:
        vals = [fn(*r) for r in data]
        print("Printed ratio",label)
        print("  first",vals[0].str(15),"last",vals[-1].str(15))
        for limit in thresholds:
            lim = real(limit)
            assert all(x < lim or x > lim for x in vals)
            last = max((n for n,x in enumerate(vals,97) if x>lim),default=96)
            print("  strictly under",limit,"through 4096 from",last+1)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("Python",sys.version.split()[0],"python-flint",flint.__version__)
    data = []
    for n, rows in enumerate(zip(*(load(src) for src in SOURCES)),97):
        try:
            w,a,b = values = [check(r,j==0) for j,r in enumerate(rows)]
            # Compare unrounded formulas as well as printed values.
            assert b[1] < b[2] < a[1] < a[2] < w[1] < w[2]
            assert w[2] < w[0]*real('.323')
            assert a[2] < w[0]*real('.265')
            if n>=1054:
                assert a[2] < w[0]/4
            if n>=182:
                assert b[2] < w[0]/4
            data.append(values)
            if n==97 or (n-96)%500==0:
                print(n,"PASS",b[1].str(16),flush=True)
        except Exception:
            print("Failure at n =",n,flush=True)
            raise
    assert len(data)==4000
    summary(data,SOURCES)
    print("PASS 12000 rigorous finite checks")


if __name__ == '__main__':
    main()
