"""Directed checks for a degree-four correction to the Laguerre packet."""
from check import A, m, cap, imin, sigma

if not __debug__:
    raise RuntimeError("Enable assertions.")


alpha=A(".9999985","5e-7")
p0=alpha/(1+alpha)

def saddle():
    # Bound r Q'(r)/Q(r) and the radial growth modulus jointly.
    for j in range(30000):
        r=A(2*j+1,1)/20000
        d=r-p0
        p=1+33*d**4
        der=132*r*d**3/p
        growth=(66*d*d/p if d*d>1/A(33).sqrt() else A(33).sqrt())*r
        assert -3 < der < 8 and der+growth < 11
        assert r/(p**(A(1)/4)) < 1
    assert (A(33)/16) > 2
    assert 4*A(3)/A("2.5")+2*A(3)/(A("2.5")**2) < 11
    print("Saddle growth verified.")

def radial(D,extra):
    D=A(D)
    ell=(1+D*D).sqrt()-D
    c=(D-1)/2
    assert A(".544")<c<A(".56")
    assert 4*A(".15") < A(".6366")
    caps=[cap(".337",".1003"),cap(".40",".03553"),cap(".52",".00898")]
    if extra:
        for r,d,e in [(".65",".002376",".00241"),(".75",".000328",".00036")]:
            assert A(d)-sigma.log()<A(e)
            caps.append((A(r), A(e)))
    else:
        caps.append(cap(".583",".00745"))
    assert 1+caps[0][0].log()+caps[0][1] < A(".013")
    for (_,delta),end in zip(caps,(A(".40"),A(".45"))):
        assert 1+end.log()+delta-A(".544")*end < A("-.007")
    assert A(".013")-A(".544")*A(".15") < A("-.007")
    r=A(".735")
    def interval(l,b):
        nonlocal cells
        # u=1-cos(theta), interval [l,b] in dyadic arithmetic.
        u=A((l+b)/2,(b-l)/2)
        d=(1-r)**2+2*r*u
        x=r*(1-u)-p0
        y2=r*r*u*(2-u)
        real4=x**4-6*x*x*y2+y2**2
        q2=1+66*real4+33**2*((r-p0)**2+2*r*p0*u)**4
        if not (q2>0):
            return False
        # Use the actual degree floor(.09m).
        w=-(1+alpha)*(1+alpha).log()+alpha*alpha.log()-alpha*r.log()-d.log()/2+A(".045","1e-20")*q2.log()
        C=c*(1-r+r*u)/((1+alpha)*d)
        h=C+(1+ell)/4
        k=h+(1+ell)/4
        margin=A("-.0002")
        if not (C>0 and k<2):return False
        if not (w+(k/h).log()+A(".013")-A(".45")*h*h/k < margin):return False
        for (_,eps),(end,_) in zip(caps,caps[1:]):
            if not (w-h.log()+eps-imin(k*end) < margin):return False
        if not (w-h.log()+caps[-1][1] < margin):return False
        cells+=1
        return True
    def verify(l,b):
        if interval(l,b):return
        assert b-l>2**-34,(l,b)
        mid=(l+b)/2
        verify(l,mid)
        verify(mid,b)
    cells=0
    verify(0.,2.)
    print("D =",D.str(5),"verified with",cells,"angular cells.")

if __name__=="__main__":
    assert (10**12*m**8).log() < A("1e-7")*m
    saddle()
    radial("2.09",True)
    radial("2.11",False)
