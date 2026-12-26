"""Finite dimension replay of a52/lower at m = 2e9."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "a37"))
import angular
import positive
from positive import A

if not __debug__:
    raise RuntimeError("Enable assertions")

m = A(2*10**9)
pi = A.pi()
alpha = angular.alpha
P = positive.P
assert P is angular.P and len(P) == 16
P[:] = [(a,b,w,v,v+A("2.501e-10","2.501e-10")) for a,b,w,v,_ in P]


def check_product():
    assert 1/m < A("5.001e-10")
    assert A(".999999")-1/m > A(".999998")
    assert A(".999998")-A(".99") > A(".009")
    assert positive.real(A(".5",".001"))[2]>0
    assert sum(c for a,b,w,v,c in P) < A(".25")
    assert all(0<a<A("1.6") and 0<b<1 and a<A("15.5")*b and c>0 for a,b,w,v,c in P)
    assert sum((b*b/((A(".5")-a)**2+b*b)).log() for a,b,w,v,c in P)>-14
    print("Real cells",positive.verify_real(),flush=True)
    print("Angular boxes",positive.verify(),flush=True)


def check_saddle():
    assert 60/m.sqrt()<A(".001342")
    e = A(2)
    j = A(2)
    for a,b,w,v,c in P:
        p = (1+(a/b)**2).sqrt()
        assert p < 16
        p /= 1-A(".001342")*p
        e += 2*c*p*(1+p)
        j += 2*c*p*(1+p)*(1+2*p)
    print("Derivative bounds",e.str(8),j.str(8),flush=True)
    assert e < 10 and j < 81
    N = 2048
    for i in range(N):
        t = A(2*i+1, 1)/(2*N)
        h = 1-t
        loss = A(0)
        for a,b,w,v,c in P:
            x = (t-a*h)**2
            y = (b*h)**2
            assert x+y>0
            loss += 2*c*t*t*(x-y)/(x+y)**2
        assert alpha-loss > A(".15"),(i,alpha-loss)
    assert A(".15")-81*A(".001342")>A(".041")
    assert 81*17**3/(6*m.sqrt())<pi/2
    assert 81*A(".25")**3/(6*m.sqrt()) < A(".001")
    assert (-A(10)/32).exp()*A(".001").cos()>A(".72")
    assert A(".009")*2/pi**2>A(".0018")
    assert (-A(".0205")*17**2).exp()/(A(".0205")*17)<A(".008")
    assert (-A(".0018")*60**2).exp()/(A(".0018")*60)<A(".015")
    assert (A(".36")-A(".023"))/(2*pi)>A(".05")
    assert 2*pi*alpha>1
    assert A(".05")*A(-14).exp()>A("1e-10")
    assert (4*pi).sqrt()*(1/(6*m*alpha)).exp()<5
    assert (1-alpha*alpha).rsqrt()*(1/(6*m*(1-alpha))).exp() < 1000
    assert 5*pi.sqrt()/(2*A(".2").sqrt())<10
    print("Saddle and normalization pass",flush=True)


def check_classical():
    n = 2*m+1
    eps = A("1.5e-7")
    w = 3000
    assert (w+2)/n<A("7.51e-7")
    assert 1+(w/eps).log()<m*eps
    rows = []
    for R,E in [(".337",".1003"),(".40",".03553"),(".52",".00898"),(".583",".00745")]:
        r,e = A(R),A(E)+A(".00002")
        u = 1-A(".6366")/(2*r)
        a = ((1-u*u).rsqrt()-1)/2+A("2e-6")
        t = a-A("7.51e-7")
        assert 0<t<a<A(".25") and 0<u<1 and angular.h(a)<1
        assert 2*(1-A(5)/w**2)*(t*(1+t)).sqrt()/(1+2*a)>u+eps
        assert 2*angular.h(a)+eps < 1+r.log()+e
        rows.append((r,e))
    assert 4*A(".15") < A(".6366")
    assert 1+rows[0][0].log()+rows[0][1] < A(".013")
    assert (10**9*m**5).log() < A("1e-7")*m
    assert 31*2*10**13 < 10**16
    print("Classical rows pass",flush=True)
    return rows


def check_extra():
    n = 2*m+1
    eps = A("1.5e-7")
    w = 1000
    eta = A("5.03e-7")
    assert (2*w+10)/n < eta
    assert (10**80*n**3).log() < m*eps
    assert angular.h(A(".25"))<1 and A("2000001").log()<15
    for R,E,x,y in [
        (".65", ".00255", (".092701388",), (".005",)),
        (".75", ".00050",
         (".13962348", ".0018161130835", ".000020146879996"),
         (".015205301039", ".00020930604031", ".000001031069"))]:
        a,b = tuple(map(A,x)),tuple(map(A,y))
        r = len(a)
        assert a[0]<A(".25") and b[-1] > A("5e-7")+eta
        assert all(u-v > eta for u,v in zip(a,b))
        assert all(u-v > eta for u,v in zip(b,a[1:]))
        assert all(u-2*v > eta for u,v in zip(b,b[1:]))
        values = a+tuple(-1-u for u in a)+(A(0),)
        minors = b+tuple(-1-u for u in b)
        p = []
        for i,v in enumerate(values[:-1]):
            residue = A(1)
            for u in minors:
                assert abs(v-u)>eta
                residue *= abs(v-u)-eta
            for j,u in enumerate(values):
                if i!=j:
                    assert abs(v-u)>eta
                    residue /= abs(v-u)+eta
            p.append(residue)
        bound = 2*(1-A(5)/w**2)*sum((p[i]*p[i+r]).sqrt() for i in range(r))
        excess = bound-1+A(".6366197")/(2*A(R))
        loss = 2*sum(angular.h(u)-angular.h(v) for u,v in zip(a,b))
        slack = 1+A(R).log()+A(E)-loss-(A(".6366197")/A(".6366")).log()-eps
        print("Extra",R,"spectral excess",excess.str(10),"entropy slack",slack.str(10))
        assert excess > eps and slack>0


if __name__ == "__main__":
    check_saddle()
    check_classical()
    check_product()
    angular.verify_packet("2.084",False)
    check_extra()
    angular.verify_packet("2.070")
