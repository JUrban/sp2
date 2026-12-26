"""Finite five-point packet check from the path coordinates, using Arb balls."""
from flint import arb as A, arb_mat, ctx, fmpq as Q

ctx.prec = 144
if not __debug__:
    raise RuntimeError("Enable assertions.")
pi = A.pi()
m0 = 10**24
err = A("1e-7")


def entropy(x):
    return (1 + x) * (1 + x).log() - x * x.log()


def radial_input():
    # Dimension is N=2m+1.  N>=2m0 suffices for the error budget.
    N, a, c = 2*m0, A("1e-9"), A(".93")
    u = (1/(1-c*c).sqrt()-1)/2
    assert u < A(".87") and N*a > 2
    assert 4*(1-c*c)-4/(N*a) > A(".5")
    assert 27*pi**2*100 < 27000
    assert 27000/(N*N*a) < (a/50)**3
    assert entropy(2*a) < A("4.3e-8")
    assert (2 + 1/A(m0))*entropy(2*a) + (entropy(u)+A(2).log())/m0 < err


def shells(l, r, separation, slope, cost, depth=0):
    """Exact rational endpoints.  Test slope*l >= B(r)+cost."""
    assert depth < 36
    assert r <= 4 and separation >= Q(6366,10000)
    rate = A(0)
    if 2*r > separation:
        c = 1 - A(separation/(2*r))
        assert c < A(".93")
        s = (1-c*c).sqrt()
        # Equivalent to 2H((1-s)/(2s)).
        rate = 2*((1+s)/(2*s)).log() + (1-s)/s*((1+s)/(1-s)).log()
    if slope*A(l) > rate+cost:
        return 1
    mid = (l+r)/2
    return (shells(l, mid, separation, slope, cost, depth+1)
            + shells(mid, r, separation, slope, cost, depth+1))


def check_path(quadratic):
    # N on (j-l,l-l',l'-k), by polarization.  M <= diag(t,ell).
    basis = [(1,0,0), (0,1,0), (0,0,1)]
    diag = [quadratic(*e) for e in basis]
    B = [[(quadratic(*(x+y for x, y in zip(e,f)))-diag[i]-diag[j])/2
          if i != j else diag[i] for j,f in enumerate(basis)]
         for i,e in enumerate(basis)]
    return all(arb_mat([[int(i == j)-B[i][j] for j in range(k)]
                         for i in range(k)]).det() > 0 for k in (1,2,3))


def interval(D, Cmin, beta_min, ratio, short, corner, original):
    t = 1/D
    ell = (D*D+1).sqrt()-D
    C = (D-t)/4
    k = C + (t+ell)/2
    h = (k+C)/2
    r = C/k
    if original:
        d = A(1)
        beta = k+C*r
        noise = A(0)
    else:
        beta = beta_min
        d = (1+(beta-k)/(C*r))/2
        noise = k*(1-d)/(2*d-1)
        if not (noise > 0 and d > A(".5") and d < 1):
            return False
    if not (1 > t > ell > 0 and C > Cmin and (not original or beta > beta_min)
            and beta/h**2 < ratio and 0 < r < 1):
        return False

    s = A("1.25")
    tail = A(".934" if original else ".933")
    if not (C-A(".2") > A(".7") and s*t < 1
            and C + s*(t*t+ell*ell)/4 > tail
            and s*A(".51") + (tail*(1-s*t)*(1-s*ell)).log() > A(".001")):
        return False

    # For q_i=m_i+v, average |m_i|^2+4d (m_i,v)+2 d^2 |v|^2
    def coefficient(x):
        return (1-x)**2 + 4*d*x*(1-x) + 2*(d*x)**2
    if not (coefficient(r) > 0 > coefficient(-r)
            and coefficient(r)*h*h*short+coefficient(-r)*A(".51")/4
            > corner*beta**2 and h*A(10).sqrt()+A("1.02").sqrt()/2 < 5):
        return False

    # Direct residual form from k at zero, with j=u+v+w.
    def N4(u,v,w):
        j = u+v+w
        center = w+A(v)/2 - (1-t/(2*k))*j
        grad = (-t+t*(t+ell)/(4*k))*j + 2*d*C*center
        return ((t-t*t/(4*k))*j**2 + 2*d*k*center**2
                + (k+noise)*v**2/2 - grad**2/beta)
    return check_path(N4)


def grid(l, r, params, depth=0):
    assert depth < 28, (l,r)
    if interval(A(l).union(A(r)), *params):
        return 1
    mid = (l+r)/2
    return grid(l,mid,params,depth+1) + grid(mid,r,params,depth+1)


def apply(D0, Y, separation, first, second, original=False):
    if original:
        Cmin, beta, ratio = A(".90849"), A("1.8504"), A("1.83438")
        short, far, corner = Q(67,100), Q(337,1000), A(".3377")
        short_cost, long_cost, saving = A(".00005"), A(".00022"), A(".0001")
    else:
        Cmin, beta = A(".9077"), A("1.7152")
        ratio = beta*16/(1+A(D0)**2) + A("1e-7")
        short, far, corner = Q(668,1000), Q(34,100), A(".3405")
        short_cost, long_cost, saving = A(".0001"), A(".0000015"), A(".000001")
    assert (corner-A(far))*beta**2 > A(".000001")*20**2
    assert Q(15,100)*4 < separation
    assert (A(8)/3).log() - 4*(beta-A(".75")) < -ratio.log()-long_cost

    n1 = shells(Q(15,100), short, separation, Cmin, short_cost)
    n2 = shells(far, Q(4), separation, beta, ratio.log()+long_cost)
    assert A(n1).log() < m0*(short_cost-err)
    assert A(n2+2).log() < m0*(long_cost-err-saving)
    assert (4000*A(32).sqrt()+16).log() < m0*saving/2
    assert 2+A(".7").log() > A(".001") >= saving/2

    assert 2+A(5).sqrt() < A("4.237")
    n3 = grid(D0, Q(4237,1000), (Cmin,beta,ratio,A(short),corner,original))
    print("D >=", D0, "q >=", separation, "cells", n1, n2, n3)

    Y = A(Y)
    t = (-pi*Y).exp()
    assert 1 > 2*Y*t and 1 > (pi/2+2*pi*Y*Y)*t
    x = (Y+t/2)/(1-2*Y*t)
    assert x-1/(4*x) > A(D0)
    b = pi*A(".318")/(2*(pi*Y).cosh()**2)
    assert 2/pi*(1-b) > A(separation)
    for m, lower in [(m0, first), (5*10**26, second)]:
        tau = m*b*b
        eta = 71*b.sqrt()+(17+tau.log()/2)/tau
        gain = (1-eta)*b/(2*A(2).log())
        print("n >=", 2*m, "localized gain", gain.str(16))
        assert gain > A(lower) and tau > 446 and 0 < eta < A(".046")
    if original:
        assert A(".99")*b/(2*A(2).log()) > A("2.315e-11")
        m = A("1.08e28")
        assert m*b**2*b.sqrt() > m.log()
        assert (1-100*b.sqrt())*b/(2*A(2).log()) > A("2.3374e-11")


if __name__ == "__main__":
    radial_input()
    apply(Q(3891,1000), "3.9541", Q(6366,10000), "2.29e-11", "2.3377e-11", True)
    apply(Q(38884,10000), "3.95154", Q(6366,10000), "2.3308e-11", "2.3756e-11")
    apply(Q(388832,100000), "3.95146", Q(6366197,10**7), "2.332e-11", "2.3768e-11")
