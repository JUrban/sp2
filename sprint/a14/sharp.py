"""Finite slope and rational penalty refinement of laguerre.py."""
from flint import arb as a, ctx
if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")
ctx.prec=128
pi=a.pi()
T=pi/2
p=1/T
Y=a("2.2238")
A=(pi*Y).cosh()
c=a(".31406243")
eta=a(".0044")
b=pi*c/(2*A**2)
r=b.sqrt()
q=p*(1-(1-eta)*b)
assert q>a(".6366")
assert b>a("1.54e-6") and b<a("1.69e-6") and a(".00124")<r<a(".001300")
print("Y",Y.str(12),"b",b.str(16),"rho",r.str(14),"q",q.str(16))
gain=(1-eta)*b/(2*a(2).log())
print("gain",gain.str(16))
assert gain>a("1.2112e-6")
K=a("2.7")
u=a("1.75")
lam=a(".92")
assert 2+20000*b-K*a("7.5")**2/(u*u+a("7.5")**2)<a("-.515")
assert 2*b+a("7.5")*r<a(".01")
assert 20000*b+24*(4*b*b+a("7.5")**2*b)<a(".04")
assert a(".04")-K*a("1.2")/(u*u+a("1.2"))<a("-.55")
assert 3*24/a(".4")**4<2813
assert 2*T**3/3+600*b+2813*a(".6")*b<a("2.6")
assert p*a("2.6")/2<a(".83")
assert K/u**2>a(".83")*(1+eta)
assert K/u**4<a(".83")**2/2
xi=1+eta-60*b
assert xi>a(".83")*a("1.2")
assert xi**2/(2*(1+xi*b))>a(".50429")
assert 406*b+24*(4*b*b+a("1.2")*b)<a(".00074")
kap=(lam+K/u)*r
assert kap+kap**2/2+58*b<a(".00332")
print("C=-.5035 b^2 and saddle floor -.50332 b^2 passed")
cut=a(".1")
assert a(".55")*cut**2+a("1.01")/(T-38*cut*r)<a(".66")
assert p-a(".66")*b>a(".633")
assert 2*a(2).sqrt()*a(".66")**a("1.5")/(3*a(".633"))<a(".81")
m=a("1e24")
assert m*(cut*r)**3>a("1.9e12")
assert 6700/(m*(cut*r)**3).sqrt()<a(".005")
assert a(".00018")*m*b*b>5*m.log()
assert eta>14*b
print("Tail, saddle and reconstruction passed")
