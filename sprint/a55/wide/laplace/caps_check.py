"""Directed cap, residual, and detour changes at m >= 2*10^9."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"a52/new"))
import grid
from spec import I,log,entropy,classic,additional,pi,sq,table
m=I(2*10**9)
N=grid.N=2*m+1
eps=I("1.5e-7")
def caps():
    w=1500
    assert (w+2)/N<I("3.76e-7")
    assert 1+log(w/eps)<m*eps
    inc=I(".00004")
    assert 1+log(table[0][0])+table[0][1]<I(".00001")
    for X,E in classic:
        x,e=I(X),I(E)
        u=1-I('.3183')/x
        a=(1/(1-u*u).sqrt()-1)/2+I('9e-7')
        z=a-I("3.76e-7")
        assert 0<z<a<I(".25")
        excess=2*(1-I(5)/w**2)*(z*(1+z)).sqrt()/(1+2*a)-u
        slack=1+log(x)+e-2*entropy(a)
        assert excess>eps and slack+inc>eps
    assert log(10**80*N**3)<m*eps
    w=800
    assert 3+3*log(w)+72+log(64/eps)<log(10**80)
    positions=[]
    for X,E,row in additional:
        x,e=I(X),I(E)
        r=len(row)//2
        a=list(map(I,row[:r]))
        b=list(map(I,row[r:]))
        for i in range(8):
            t=[a[0]+i*I("1e-6")]+a[1:]
            rho=grid.orthogonal(t,b,[w]*r)
            excess=rho-1+I('.3183')/x
            slack=1+log(x)+e-2*sum(entropy(v)-entropy(z) for v,z in zip(t,b))
            if excess>eps and slack+inc>eps:
                positions.append(i)
                break
        else: raise AssertionError((X,excess.display(),slack.display()))
    assert len(positions)==35
    print("First row shifts",*positions)
    assert log(10**12*m**5)<I("1e-7")*m
    extra=I(".99")*I(".897")*I(".001")/2
    assert I(".45")/4*extra>inc+I("1e-6")
    assert I(".001")-inc-I("1e-6")>I(".0009")
    assert I(".0001")*m>log(10)

def detour():
    y=I("2.13855")
    t=(-pi*y).exp()
    lower=(1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3+
            (2*log(1-2*y*t)-log(1+t*t))/(4*t)+y)
    x=(y+t/2)/(1-2*y*t)
    H=(pi*y).cosh()
    c=I(".3124486")
    b=I("1.072076")*pi*c/(2*sq(H))
    print("Midline",lower.display(12),(x-1/(4*x)).display(12),"H",H.display(8),"b",b.display(18))
    assert lower>c and x-1/(4*x)>I("2.034")
    assert 412<H<415
    assert y+(1/sq(H)-log(I('.69')))/(2*pi*I('.99999'))<I('2.4')
    assert (1-pi*(2*y*y+I('.5'))*I('.001213'))*(1+1/(4*I('2.42')**2))>1
    assert I('.111')*415/(c*sq(pi*I('.99999')))<I('16.8')
if __name__=="__main__":
    caps()
    detour()
