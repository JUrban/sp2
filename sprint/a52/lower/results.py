"""Finite dimension gains with Stirling's square-root factor."""
from wide import I,pi,p,l,b,log,log2,dmin,d,lam


def slope(y,c,D):
    y,c,D=map(I,(y,c,D))
    t=(-pi*y).exp()
    A=(pi*y).cosh()
    x=(y+t/2)/(1-2*y*t)
    assert x-1/(4*x)>D
    lower=(1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
           +(2*log(1-2*y*t)-log(1+t*t))/(4*t)+y)
    assert lower>c
    factor=1+4*sum(I(v) for v in (".000111",".000961",".01618",".000767"))
    B=factor*pi*c/(2*A*A)
    assert l < B < b
    return B


def row(B,m,A):
    assert 3<=A<=34
    step=A*B
    tau=m*step**2
    assert tau>284
    eta=lam+A*step.sqrt()+(I("2.4")*A**3*B+16*B+(I("2.41")+log(tau)/2)/(m*B**2))/(A-1)
    assert I(".008")<eta<1
    gain=-log(1-(1-eta)*B)/(2*log2)
    extra=log(2*pi*m)/(4*m*log2)
    print("A",A,"gamma",(1-eta).display(7),"gain",gain.display(14),"with Stirling",(gain+extra).display(14))
    return gain+extra


X=slope("2.17363",".3129091","2.070")
Y=slope("2.18727",".3130743","2.084")
assert 284/dmin**2<I("6.2e12")
assert I("1.91")+log(284)/2 > d*(log(2*pi*I("6.2e12"))-1)/2
if __name__=="__main__":
    m0=I(5*10**10)
    assert log(2*pi*m0)/(4*m0*log2)>I("1.909e-10")
    for n,A,C,lowX,lowY in [
        (10**11,33,34,254532,110207),
        (2*10**11,25,28,755082,613074),
        (4*10**11,20,21,1088830,946503),
        (10**12,14,15,1365972,1223248),
        (2*10**12,11,12,1496398,1353501),
        (4*10**12,9,9,1583286,1440431),
        (10**13,6,7,1656104,1512981),
        (2*10**13,5,5,1690768,1547054)]:
        print("n",n)
        x=row(X,I(n)/2,A)
        y=row(Y,I(n)/2,C)
        assert lowX < 10**12*x < lowX+1
        assert lowY < 10**12*y < lowY+1
