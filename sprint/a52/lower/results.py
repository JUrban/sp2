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
    for n,A,C in [
        (10**11,33,34),(2*10**11,25,28),(4*10**11,20,21),(10**12,14,15),
        (2*10**12,11,12),(4*10**12,9,9),(10**13,6,7),(2*10**13,5,5),
        (2*10**14,3,3),(2*10**15,3,3)]:
        print("n",n)
        row(X,I(n)/2,A)
        row(Y,I(n)/2,C)
