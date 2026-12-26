"""Independent real and angular checks by factoring through r / ((r-a)^2+b^2)."""
from functools import lru_cache
from fractions import Fraction
from scalar import I, S, pi, Interval, hull, lower, upper, sq, log, log_upper, split
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"a37"))
from model import model

half = I(".5")
m = I(10**14)
weights = model(Fraction)
assert len(weights) == 16 and all(0<a<Fraction("1.6") and 0<b<1 and c>0 for a,b,c in weights)
assert not sum(c*(1-2*a)/((Fraction("1/2")-a)**2+b*b) for a,b,c in weights)
P = []
for r in weights:
    a,b,c = (I(str(v)) for v in r)
    nu = hull(c,c+1/m)
    P.append((a,b,b*b,a*a+b*b,(half-a)**2+b*b,c,nu))


def real(lo,hi):
    R = hull(lo,hi)
    x = (lo+hi)/2
    L = D = DD = I(0)
    for a,b,B,w,q,c,nu in P:
        d0 = sq(x-a)+B
        y = sq(R-a)
        L += c*log(d0/q)
        D += c*2*(x-a)/d0
        DD += 2*c*(B-y)/sq(y+B)
    if lo > I(".498") and hi < I(".502") and DD > 0:
        return True
    z = R-x
    return L+D*z+DD*sq(z)/2 > 0


def real_checks():
    # Entire center must be convex for the stopping rule in real().
    R = I(".498")+hull(I(0),I(".004"))
    ddmin = sum(2*c*(B-sq(R-a))/sq(sq(R-a)+B) for a,b,B,w,q,c,nu in P)
    assert ddmin > 0
    assert sum(nu for *_,nu in P) < I(".25")
    loss = sum(log(B/q) for a,b,B,w,q,c,nu in P)
    assert loss > -14
    print("Rounding loss floor", loss.display(), "real intervals", split(I(0),I(3),real), flush=True)


def shape(a,b,w):
    # Stationary points in t=r/(1+r) for D=2r(r-a)/q and s=r/q.
    t = lambda x: x/(1+x)
    v = w.sqrt()
    return t((w-b*v)/a), t((w+b*v)/a), t(v), 1-v/b, 1+v/b, (a+v)/(2*b*b)


extrema = [shape(a,b,w) for a,b,B,w,q,c,nu in P]


@lru_cache(maxsize=2048)
def radial(l,h):
    left,right = Interval(l,l),Interval(h,h)
    D = I(0)
    ranges = []
    for (a,b,B,w,q,c,nu),(tm,tp,ts,dm,dp,ss) in zip(P,extrema):
        values = []
        scales = []
        for t in (left,right):
            d = t-a*(1-t)
            Q = sq(d)+B*sq(1-t)
            values.append(2*t*d/Q)
            scales.append(t*(1-t)/Q)
        if tm.hi >= l and tm.lo <= h:
            values.append(dm)
        if tp.hi >= l and tp.lo <= h:
            values.append(dp)
        if ts.hi >= l and ts.lo <= h:
            scales.append(ss)
        D += nu*hull(*values)
        ranges.append(hull(*scales))
    return D,ranges


def quotient(a,B,w,s,u0,u1):
    # K=4as+4(uw-2b^2)s^2. Maximize first in u, then in s.
    q = 2*B-u1*w
    L,H = lower(s),upper(s)
    f = lambda x: 4*x*(a-q*x)
    K = hull(f(L),f(H))
    if q > 0:
        crit = a/(2*q)
        if crit.hi >= s.lo and crit.lo <= s.hi:
            K = hull(K,sq(a)/q)
    elif q.hi > 0:
        K = hull(K,4*a*H)
    K = upper(K)
    if u0.lo == 0:
        return K
    if (1+u0*K).hi <= 0:
        # A harmless upper bound on the log quotient in the zero case.
        return K
    return log_upper(1+u0*K)/u0


def angles(l,h,lo,hi,n=0):
    D,ranges = radial(l.lo,h.hi)
    if D < I(".95") and D > -1:
        val = D
        for (a,b,B,w,q,c,nu),s in zip(P,ranges):
            val += nu*quotient(a,B,w,s,lo,hi)/2
        if val < I(".99"):
            return 1
    assert n < 60
    if n%2==0 and n>0:
        u = (lo+hi)/2
        return angles(l,h,lo,u,n+1)+angles(l,h,u,hi,n+1)
    r = (l+h)/2
    return angles(l,r,lo,hi,n+1)+angles(r,h,lo,hi,n+1)


def coefficients():
    ds = [((1+sq(a/b)).sqrt()*I("1.001"),nu) for a,b,B,w,q,c,nu in P]
    assert all(d<16 for d,nu in ds)
    assert 1/(1-I("16e-5")) < I("1.001")
    second = 2+sum(2*d*(1+d)*nu for d,nu in ds)
    third = 2+sum(2*d*(1+d)*(1+2*d)*nu for d,nu in ds)
    assert second < 10 and third < 77
    assert I(77)*100**3/(6*m.sqrt()) < pi/2
    assert I("-.2").exp()*(1-sq(I(77)*I(".2")**3/(6*m.sqrt()))/2) > I(".65")
    assert I("0.009")*2/sq(pi) > I(".0018")
    assert sq(I(-9).exp())/I(".18") < I(".001")
    assert (I(".65")*I(".4")-I(".001"))/(2*pi) > I(".001")
    assert I(".001")*I(-14).exp() > I("1e-10")
    assert 2*pi*I(".999998") > 1
    print("Second, third derivative limits", second.display(), third.display(), flush=True)


if __name__ == "__main__":
    real_checks()
    coefficients()
    print("Angular boxes",angles(I(0),I(1),I(0),I(2)))
