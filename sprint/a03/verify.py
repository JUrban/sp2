"""Interval proof for logarithmic radial averaging at interior angles."""
from math import comb, factorial
from pathlib import Path
import csv
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
T = 24


def jacobi(n, k, b, u, left, right):
    """Bracket the largest zero of q_k + a q_{k-1} via leading minors."""
    assert n >= 5 and k >= 2 and b in (0, 1) and u >= 0
    assert 0 < left < right < arb(1)/2
    a = u*k/(n+2*k-2)
    lo, hi = left+arb(1-b)/(n+b), right+arb(1-b)/(n+b)
    plo, phi = arb(1), arb(1)
    for j in range(1, k):
        d = 2*j+n-2+b
        w = arb((1-b)*(n-2+b))/(d*(d+2))
        if j == k-1:
            w += a
        z = arb(j*(j+n-2+b))/(d*d-b)
        assert lo > 0 and hi > 0
        plo, lo = lo, (left+w)*lo-z*plo
        phi, hi = hi, (right+w)*hi-z*phi
    assert lo < 0 < hi
    return left.union(right)


def angular(n, k, b, u):
    def K(j):
        return comb(n+j-1,j)+(1-b)*comb(n+j-2,j-1)
    return 2**b*(K(k)+u*K(k-1))/(1+u)


def shape(n, k, b, u, s):
    """Logarithmic slope and exact second and third inverse-gap moments."""
    A = 1-s*s
    m = n+b
    d = 2*k+m-2
    delta = (s*0+(1-b))/d
    B = 1-b+m*s
    lam = k*(k+m-1)
    a = u*k/(n+2*k-2)
    X = (d-k)*(s+delta)+(d-1)*a
    Y = k*(d-k)*(1-delta**2)/(d-1)+a*(k*(s-delta)+X)
    assert Y > 0
    e = a*d/Y
    U = (B/A+e)/2
    U2 = ((B+2*s)*2*U-(lam-m)+e*X)/(3*A)
    U3 = ((B+4*s)*3*U2-(lam-2*m-2)*2*U+e*(B*X/A-(lam-d)))/(4*A)
    V = U**2-U2
    W = (U3-U**3+3*U*V)/2
    L = (1+3*s)/A+e
    assert V > 0 and W > 0 and L > 0
    return L,V,W


def moments(x):
    w = tail = (-x).exp()
    m = []
    for i in range(1, 12):
        w = w*x/i
        tail += w
        if i >= 3:
            m.append((1-tail)*(factorial(i)//6))
    return m


def shifted(m, v, j):
    """Integral of (x-v)^j under measure with moments m."""
    r = m[0]*(-1)**j
    for i in range(1,j+1):
        r = r*v+comb(j,i)*m[i]*(-1)**(j-i)
    return r


def envelope(n,k,b,u,s,D):
    N = n-1
    assert 0 < D < 4
    L,V,W = shape(n,k,b,u,s)
    A = 1-s*s
    c = (1-s)/N
    h = arb(T)/N
    assert h < 1
    C = 1/(2*N*(1-h/3))
    Q = h.cosh()/(2*(1-s)*N)
    assert (1-s)*(-D/N).exp() > arb(1)/2
    assert h.cosh()-(1-s)*((T-D)/N).exp() < s
    assert s-c*T*(1+C*T) > 0 and s+c*D < 1 and Q*T < 1

    curvature = V+(n-3)*(1+s*s)/(2*A*A)
    H = curvature+arb(b)/2
    J = curvature-2*c*D*W/3
    assert J > 0
    P = J-(L*c*D).exp()*(L.max(J*c*D))**2/2
    assert P > 0
    S = L*c-(-D/N).exp()/(2*N)
    assert S > 0

    m = moments(arb(T))
    small = moments(D)
    pos2 = shifted(small,D,2)
    pos3 = -shifted(small,D,3)

    def test(v, low):
        tail = [a-b0 for a,b0 in zip(m,low)]
        neg = [shifted(tail,v,j) for j in range(9)]
        def powers(j):
            return sum(comb(j,i)*C**i*neg[j+i] for i in range(j+1))
        sq_extra = (2*C*neg[3]+C*C*neg[4]
                    +2*Q*(v*low[2]-low[3])/5+3*Q**2*m[4]/35)
        return (v*m[0]-m[1]+Q*m[2]/5+S*shifted(m,v,2)
                +L*c*sq_extra+H*c**2*powers(3)+2*W*c**3*powers(4)/3
                -P*c**2*(1-D/(2*N))**3*(pos3+3*(v-D)*pos2))

    return test(arb(0),[arb(0)]*9).max(test(D,small))


def density(n,k,b,u,s,D):
    return (2*angular(n,k,b,u)*((1-s)/2)**(arb(n)/2)
            *(-D*n/(2*(n-1))).exp())


def check(row):
    n,k,b = map(int,(row['dimension'],row['degree'],row['parity']))
    ctx.prec = 160+2*k
    u,D = map(arb,(row['u'],row['D']))
    s = jacobi(n,k,b,u,arb(row['left']),arb(row['right']))
    bound = envelope(n,k,b,u,s,D)
    assert bound < 0, (n,bound)
    x = density(n,k,b,u,s,D)
    assert 0 < x < arb(row['upper']), (n,x)
    return n


if __name__ == '__main__':
    with (HERE/'certificates.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r['dimension']) for r in rows] == list(range(97,4097))
    for r in rows:
        n = check(r)
        if n%500 == 0:
            print(n,'PASS',r['upper'])
    print('PASS',len(rows),'strict upper bounds')
