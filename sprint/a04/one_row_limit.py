"""Directed optimization of the asymptotic one-row projection rate."""
from flint import arb,ctx
ctx.prec=128
A=arb
pi=A.pi()
bound=A(".00211780")
def H(t):
    return (1+t)*(1+t).log()-t*t.log()
def g(r):
    s=(1-r*r).sqrt()
    return 2*H((1/s-1)/2)-1+(pi*(1-r)).log()
def F(K,b):
    z=1/(1+2*b)
    return K*z/(K-z*z)-z.atanh()
def correction(r):
    K=1+r
    l=A(".0001")
    h=A(".05")
    assert F(K,l)<0 and F(K,h)>0
    for _ in range(50):
        b=(l+h)/2
        if F(K,b)<0:l=b
        else:
            assert F(K,b)>0
            h=b
    b=l.union(h)
    return (1+4*K*b*(1+b)/r).log()-2*H(b)
assert A(".0074094")+correction(A(".455"))>bound
def count(l,r,depth=0):
    if g(l)+correction(r)>bound:
        return 1
    assert depth<32,(l,r,g(l),correction(r))
    m=(l+r)/2
    return count(l,m,depth+1)+count(m,r,depth+1)
print("covered intervals",count(A(".455"),A(1)))
D=(16*bound.exp()-1).sqrt()
print("D lower",D.str(18))
assert D>A("3.87736")
Y=A("3.940666")
t=(-pi*Y).exp();x=(Y+t/2)/(1-2*Y*t)
print("D at lower Y", (x-1/(4*x)).str(16))
assert x-1/(4*x)<D
exact_upper=-(1-1/(2*(pi*Y).cosh()**2)).log()/(2*A(2).log())
print("ideal gain bound",exact_upper.str(16))
assert exact_upper<A("2.54725e-11")
a=A(".10565")
b=A(".005")
Q=a*(1+a)
G=b*(1+b)
r=2*Q.sqrt()/(1+2*a)
s=2*(Q-G)/(Q*(1+4*Q)).sqrt()
trial=2*(H(a)-H(b))-1+(pi*(1-s)).log()
print("gap at trial",trial.str(18))
assert trial<A(".00211790")
