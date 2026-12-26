"""Cross-check the lower threshold by adapting a52's integer computations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a52/new"))
import positive
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a52/new"))
import fourier, transfer
from spec import I,hull,upper,sq,half,log,log2,d,pi,factors,lines

m=I(2*10**9)
N=m*d
P=positive.P=fourier.P=factors(m)
positive.slack=I(".99")-2*sum(v for _,_,v in P)
assert positive.slack>0

def curvature(l=I(0),u=I(1),depth=0):
    x=hull(l,u)
    beta=I(1)
    cost=I(2)
    for a,B,v in P:
        p=sq(x-a*(1-x))
        z=B*sq(1-x)
        if not p+z>0: break
        q=sq(x)/(p+z)
        h=upper(q).sqrt()
        if not h<152: break
        beta-=2*v*q*(p-z)/(p+z)
        cost+=4*v*(h/(1-h*I(".00112")))**3
    else:
        if I(".04")<beta<500 and cost<1100*beta and cost<1100*beta*beta.sqrt():
            return 1
    assert depth<32
    mid=(l+u)/2
    return curvature(l,mid,depth+1)+curvature(mid,u,depth+1)

def verify():
    assert 430**2<N and 70/N.sqrt()<I(".00112")
    z=1100/(6*N.sqrt())
    assert z*70<I(".21") and z*512<pi/2
    assert (-half-z).exp()*(1-sq(z)/2)>I(".6")
    assert I(".29")*64>log(1000/(I(".29")*8))
    assert I(".0025")*4900>log(1000*I(500).sqrt()/(I(".0025")*70))
    assert I(".005")*N*log2>log(2000*I(500).sqrt()*N.sqrt()/(I(".005")*N-1))
    assert I("1.197")/(2*pi*I(500).sqrt())>I(".008")
    assert I(".008")*(2*pi).sqrt()/I(2).exp()>I(".001")
    alpha=d-1
    assert (1/(6*m*(1-alpha))).exp()/(1-sq(alpha)).sqrt()<1000
    transfer.short()
    assert 1+43*4*m*(1+2*m)+4*m*(2*m+2)<600*m*m
    assert 131*40*m.sqrt()*8*600*m*m<10**12*m**5
    assert 40*m.sqrt()*(1+44*4*m*(1+4*m))<10**12*m**5
    assert log(10**12*m**5)<I("1e-7")*m
    paid=I(".99")*I(".897")*I(".001")/2*I(".45")/4
    assert paid>I(".0000499")
    print("Residual payment",paid.display(12),flush=True)
    lo,hi=I(".498"),I(".502")
    print("Real cells",positive.real(I(0),lo)+positive.real(lo,hi,True)+positive.real(hi,I(6)),flush=True)
    print("Curvature",curvature(),flush=True)
    fourier.tail()
    for i,(beta,B,l,u) in enumerate(lines):
        print("Frequency line",i+1,fourier.cover(B+I(".000001"),list(fourier.line(beta))),flush=True)
    print("Angular cells",positive.angular(),flush=True)

if __name__=="__main__":
    verify()
