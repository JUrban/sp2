"""Finite audit of the quartic correction. Run with python-flint."""
from check import A, H, m, classical, coset

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

alpha = A(".999","1.1e-14")
nu = A(".09","1.1e-14")
pi = A.pi()


def saddle():
    # Normalized center 1/2 and quartic 1 + 33(z - 1/2)^4.
    root = (3 + A(23).sqrt())/14
    assert 21*root**4 - 12*root**3 - 3*root**2 + 1 > 0
    assert alpha - 11*nu > A(".008")
    # Uniform bound on r/(r-zeta) over the roots zeta.
    b = 1/A(33).sqrt().sqrt()
    assert ((1+1/(2*b*b).sqrt())**2+1).sqrt() < A("2.95")
    assert 1/A("2.95")-A("1e-5") > A(1)/3
    assert 100/m.sqrt() < A(".000011")
    assert 1/A("2.95")-100/m.sqrt() > A(1)/3
    assert alpha + 12*nu < A("2.1")
    assert A("2.1") + 4*nu*12 < 7
    assert A("2.1") + 4*nu*84 < 33
    assert A(33)*100**3/(6*m.sqrt()) < A(".56")
    assert (-A(7)/8).exp()*A(".56").cos() > A(".35")
    t = A(".008")*2/pi**2
    assert (-10000*t).exp()/(100*t) < A(".001")
    assert A(".349")*(2*pi*alpha).sqrt()/(2*pi) > A(".13")
    assert (1-alpha*alpha).rsqrt()*(1/(6*m*(1-alpha))).exp()/A(".13") < 175
    assert (4*pi).sqrt()*(1/(6*m*alpha)).exp() < 4
    # Short arc and mass.
    assert 2*alpha*(1+alpha)>A("3.99")
    assert (1+A("3.99")*2).log()/4 - nu*A("8.25").sqrt() > A(".28")
    assert (1+A("3.99")/2).log()-nu*A("8.25").sqrt() > A(".45")*A(".56")*3
    assert A(".28")*(1+A("3.99")/2)>A(".45")*A(".56")*3
    assert 4*pi.sqrt()/(2*A(".56").sqrt()) < 5
    assert 350*12 < 9**4
    assert (10**9*m**5).log() < A("1e-7")*m


def radial(D,caps,radius=".735"):
    D = A(D)
    ell = (1+D*D).sqrt()-D
    c = (D-1)/2
    assert A(".543")<c<A(".56") and 0<ell<A(".23")
    assert 4*A(".15") < A(".6366")
    assert 1+caps[0][0].log()+caps[0][1] < A(".013")
    for (_,err),end in zip(caps,(caps[1][0],A(".45"))):
        assert 1+end.log()+err-A(".543")*end < A("-.007")
    assert A(".013")-A(".543")*A(".15") < A("-.007")
    a = A(radius)
    r = 2*a*alpha/(1+alpha)
    assert 0<r<1
    base = -H(alpha)-alpha*r.log()
    def good(u):
        # u = 1-cos(theta), angular interval variable.
        d = (1-r)**2+2*r*u
        x = a*(1-u)-A(".5")
        y2 = a*a*u*(2-u)
        real4 = x**4-6*x*x*y2+y2**2
        q2 = 1+66*real4+1089*((a-A(".5"))**2+a*u)**4
        if not (q2>0 and d>0):
            return False
        weight = base-d.log()/2+nu*q2.log()/2
        C = c*(1-r+r*u)/((1+alpha)*d)
        h = C+(1+ell)/4
        k = h+(1+ell)/4
        margin = A("-.00001")
        if not (C>0 and k<2):
            return False
        if not weight+(k/h).log()+A(".013")-A(".45")*h*h/k < margin:
            return False
        cap = weight-h.log()
        if not cap+caps[-1][1] < margin:
            return False
        for (_,err),(end,_) in zip(caps,caps[1:]):
            z = k*end
            loss = z-1-z.log() if z<1 else A(0)
            if not cap+err-loss < margin:
                return False
        return True

    def cells(j,den):
        u = A(2*j+1, 1)/den
        if good(u):
            return 1
        assert den < 2**35,(u,D)
        return cells(2*j,2*den)+cells(2*j+1,2*den)
    print("D =", D.str(8), "verified on", cells(0,1), "cells.")


def main():
    saddle()
    base = [classical(".337",".1003"), classical(".40",".03553"),
            classical(".52",".00898")]
    radial("2.104", base+[classical(".583",".00745")])
    cap65 = coset(".65", ".00241", (".092681388",), (".005",))
    cap75 = coset(".75", ".00036",
                  (".13959316476",".0018161130835",".000020146879996"),
                  (".015205301039",".00020930604031",".000001031069"))
    radial("2.089", base+[cap65,cap75])


    # Adjusted Cauchy circles and finite cap choices.
    classical4 = base+[classical(".583",".00745")]
    radial("2.1025", classical4, ".748")
    cap69 = coset(".6920375", ".00215", (".10565",),(".005",))
    radial("2.092", base+[cap65,cap69], ".748")
    cap72 = coset(".72", ".00051",
                  (".12612980311",".0013936366392",".000013501450799"),
                  (".012688517625",".00014881655303",".00000067146557564"))
    cap82 = coset(".82", ".000167",
                  (".17214817032",".0030849846009",".000043166041167"),
                  (".021942425587",".00040893454002",".000002299748172"))
    radial("2.0875", classical4+[cap65,cap69,cap72,cap82], ".73875")


if __name__ == "__main__":
    main()
