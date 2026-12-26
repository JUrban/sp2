"""Integer bounds on finite Laguerre product estimates at 10^12 and 5*10^10."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"product"))
import positive as pos
import fourier as ft
import caps
from scalar import I, Interval, pi, sq, hull, log, entropy, split

m0 = I(5*10**10)
m55 = I(10**12)


def check_caps(m, old):
    N = 2*m+1
    eps = I("1e-9") if old else I("6e-9")
    width, bump, gap = (30000,I("3e-8"),I("1.6e-8")) if old else (10000,I("2e-7"),I("1.01e-7"))
    caps.N, caps.eps = N, eps
    assert (width+2)/N < gap
    assert 1+log(width/eps) < eps*m
    for row in ft.classical4:
        R,e = row
        u = 1-caps.gap/(2*R)
        a = (1/(1-u*u).sqrt()-1)/2+bump
        t = a-gap
        assert 0 < t < a < I(".25")
        excess = 2*(1-I(5)/width**2)*(t*(1+t)).sqrt()/(1+2*a)-u
        caps.compare(row,excess,2*entropy(a))
    if old:
        caps.w = I(10000)
        caps.eta = I("1.001e-8")
        assert log(10**80*N**3)<m*eps
        caps.grid(ft.extra[3],[".092681388"],[".005"])
        caps.grid(ft.extra[4],[".13959348",".0018161130835",".000020146879996"],
            [".015205301039",".00020930604031",".000001031069"])


    else:
        caps.w = I(3000)
        caps.eta = I("6.02e-8")
        assert 3+3*log(caps.w)+72+log(64/eps) < log(10**80)
        assert log(10**80*N**3)<m*eps
        caps.grid((I(".65"),I(".00242")),[".092682388"],[".005"])
        caps.grid((I(".75"),I(".00037")),[".13959548",".0018161130835",".000020146879996"],
            [".015205301039",".00020930604031",".000001031069"])


def check_integrand():
    # The angle bounds hold over the wider rounding interval for every m >= m0.
    pos.P[:] = [(a,b,B,w,q,c,hull(c,c+1/m0)) for a,b,B,w,q,c,nu in pos.P]
    pos.radial.cache_clear()
    pos.real_checks()
    print("Angular boxes",pos.angles(I(0),I(1),I(0),I(2)),flush=True)
    # Re(p^2) = (Re p)^2 - (Im p)^2.
    def curvature(l,h):
        t = hull(l,h)
        loss = I(0)
        for a,b,B,w,q,c,nu in pos.P:
            x = sq(t-a*(1-t))
            y = B*sq(1-t)
            if not x+y>0:
                return False
            loss += 2*nu*sq(t)*(x-y)/sq(x+y)
        return ft.alpha-loss > I(".15")
    print("Curvature intervals",split(I(0),I(1),curvature),flush=True)
    for m,T in ((m55,48),(m0,25)):
        r = 100/m.sqrt()
        e,j = I(2),I(2)
        for a,b,B,w,q,c,nu in pos.P:
            d = (w/B).sqrt()
            assert r*d < 1 and d < 16
            p = d/(1-r*d)
            e += 2*nu*p*(1+p)
            j += 2*nu*p*(1+p)*(1+2*p)
        third = 77 if T==48 else 78
        coeff = I(".07") if T==48 else I(".057")
        print("Taylor constants",e.display(),j.display(),flush=True)
        assert e < 10 and j < third
        assert I(".15")-third*r > 2*coeff
        assert I(third)*T**3/(6*m.sqrt()) < pi/2
        assert I(third)*I(".25")**3/(6*m.sqrt()) < I(".001")
        assert I("-.3125").exp()*(1-I("5e-7")) > I(".72")
        assert coeff*T*T > log(1000/(coeff*T))
    assert 2*I(".009")/pi**2 > I(".0018")
    assert 18 > log(1000/I(".18"))
    assert I(".358")/(2*pi)>I(".05")
    assert I(".05")*I(-14).exp() > I("1e-10")
    assert 2*pi*ft.alpha>1
    ft.m=m0
    ft.constants()
    ft.packet("2.070",ft.extra)
    ft.packet("2.084",ft.classical4)


if __name__ == "__main__":
    check_caps(m55,True)
    check_caps(m0,False)
    check_integrand()
