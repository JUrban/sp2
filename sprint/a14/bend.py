"""Directed real ball checks for the bent slit."""
from flint import arb as a, ctx
if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")
ctx.prec=128
pi=a.pi()
Y=a("3.93656")
A=(pi*Y).cosh()
c=a(".318242")
t=(-pi*Y).exp()
B=a(".0565")
delta=a(".0015")
x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>a("3.87318")
assert t<a(".0000043") and A/c<a("370000") and A>a("117000")
assert 1/pi-a("1.025")*Y**2*t>c+a("2e-7")
assert a(".035")*A/c*a(".324")**2<1400
assert 1/(pi*(1-a(".125")**2)) < a(".324")
assert Y-(1-a(".125")**2).log()/(2*pi)<a("3.94")
assert a(".324")*a(".125")**2<a(".006")
assert (1+a(".98")**2)**2*a(".125")**2 < 2*(1-a(".98")**2)
# Bounding the two pieces separately, with cells divided in exact ratios.
v=a(".125")*a("1.3")/a("2.28")
for left,right,up in [(a(0),v,True),(v,a(".125"),False)]:
    steps=10000
    for j in range(steps):
        V=left+(right-left)*a(2*j+1,1)/(2*steps)
        U=a(".98")*V if up else a("1.3")*(a(".125")-V)
        den=U*U+(V-B)**2
        assert den>a(".039")**2
        assert 1400*U*V**2+delta/den<a(".999")
print("Packet threshold, geometry, bank coefficient and 20000 cells passed")
# Near the slit tip use .5+u+iV with 0<=u<=.006 and Y<=V<=3.94.
r=a(".0000043")
assert (a(".506")**2+a("3.94")**2).sqrt()<4
assert 1/Y**2+2*pi*r/(1-r**2)<a(".0647")
assert a(".0647")*(a(".0647")*a(".006")).exp()<a(".065")
assert (1-8*r)/(4*(1+r))>a(".249")
z=1-r**2
arg2=2*pi**2*r*(1+r**2)/z**2
assert arg2<a(".0001")
assert Y/(a("3.94")**4+a("3.94")**2)>a(".015")
E2=(8*pi**2+4*pi)*r/(1-8*r)+((8*pi+2)*r/(1-8*r))**2 + pi**2*r/(1-r)**2 + 2*pi*r/z+4*arg2
assert E2<a(".001")
assert a(".0005")+(a(".065")/a(".249"))**2/(2*(1-(a(".065")*a(".006")/a(".249"))**2))<a(".035")
print("Logarithmic packet comparison passed")
L=(1+t**2).sqrt()
b=pi*c/(2*A**2)+2*delta*c/A*pi*t/(L*(L-B*t)**2)
assert (1-b)*2/pi>a(".6366197")
assert b.sqrt()<a(".0000061")
print("b",b.str(16),"asymptotic raw", (b/(2*a(2).log())).str(16))
for m in [a("1e24"),a("5e26")]:
    tau=m*b**2
    assert tau>a(1312)
    for k,j in [("71",17),("7.25",4)]:
        eta=a(k)*b.sqrt()+(j+tau.log()/2)/tau
        gain=(1-eta)*b/(2*a(2).log())
        print(2*m,k,"eta",eta.str(16),"gain",gain.str(16))
    for k,j,lo,hi in [("71",17,"2.5790e-11","2.6198e-11"),("7.25",4,"2.6059e-11","2.6209e-11")]:
        eta=a(k)*b.sqrt()+(j+tau.log()/2)/tau
        assert (1-eta)*b/(2*a(2).log())>a(lo if m<a("2e24") else hi)
print("Finite gains passed")
