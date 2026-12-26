"""Directed constants in the overlap and shell obstructions."""
from flint import arb,ctx
ctx.prec=128
A=arb
pi=A.pi()
R=A(".527")
c=1-1/pi/R
u=((1-c*c).rsqrt()-1)/2
B=2*((1+u)*(1+u).log()-u*u.log())
D=A("3.89007")
h=(1+D*D).sqrt()/4
C=(D-1/D)/4
kap=2*h-C
beta=kap+C*C/kap
margin=beta*R-B-(beta/h**2).log()
print("five-point shell obstruction",margin.str(12))
assert margin < -A(".0000026")
z=A("3.89")
h=(1+z*z).sqrt()/4
C=(z-1/z)/4
kap=2*h-C
assert kap+C*C/kap>A("1.84")
assert 2*z/(1+z*z)-A(".784")/A("1.84")>0
for y,d in [("3.95317",D),("3.936",A(15).sqrt())]:
    Y=A(y);t=(-pi*Y).exp();x=(Y+t/2)/(1-2*Y*t)
    assert x-1/(4*x)<d
    upper=1/(4*A(2).log()*(pi*Y).cosh()**2)
    print("ideal bit ceiling at",y,upper.str(14))
    exact_upper=-(1-1/(2*(pi*Y).cosh()**2)).log()/(2*A(2).log())
    assert exact_upper < (A("2.3548e-11") if y=="3.95317" else A("2.6231e-11"))

def F(c):
    s=(1-c*c).sqrt()
    return ((1+s)/(1-s)).log()-s*(1+c)/c
l=A(".3")
r=A(".6")
assert F(l)<0 and F(r)>0
for _ in range(90):
    v=(l+r)/2
    if F(v)<0:l=v
    else:
        assert F(v)>0
        r=v
v=l.union(r)
s=(1-v*v).sqrt()
u=(1/s-1)/2
B=2*((1+u)*(1+u).log()-u*u.log())
L=1/(pi*(1-v))
gap=B-1-L.log()
Dmin=(16*gap.exp()-1).sqrt()
print("optimal c",v.str(16),"L",L.str(16),"gap",gap.str(16),"Dmin",Dmin.str(16))
assert Dmin>A("3.8883147")
Y=A("3.951451")
t=(-pi*Y).exp();x=(Y+t/2)/(1-2*Y*t)
print("D at lower Y", (x-1/(4*x)).str(16))
assert x-1/(4*x)<Dmin
exact_upper=-(1-1/(2*(pi*Y).cosh()**2)).log()/(2*A(2).log())
print("ideal gain bound",exact_upper.str(16))
assert exact_upper<A("2.38036e-11")

# Determinant benchmark and a nearby explicit displacement
Y=A("3.93635754")
t=(-pi*Y).exp();x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)<A(15).sqrt()
exact_upper=-(1-1/(2*(pi*Y).cosh()**2)).log()/(2*A(2).log())
print("determinant benchmark",exact_upper.str(16))
assert exact_upper<A("2.617148e-11")

Y=A("3.9365512")
t=(-pi*Y).exp();x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>A("3.87318")
c=A(".318242")
assert c<1/pi-A("1.025")*Y*Y*t
b=pi*c/(2*(pi*Y).cosh()**2)
assert (1-b)*2/pi>A(".6366197")
assert b<A("2e-10")
for m in [A("1e24"),A("5e26")]:
    tau=m*b*b
    eta=A("7.25")*b.sqrt()+(4+tau.log()/2)/tau
    gain=(1-eta)*b/(2*A(2).log())
    print("displacement substitution",m.str(3),gain.str(15))
    assert tau>1312 and eta<A(".006")
    assert gain>(A("2.59818e-11") if m<A("1e25") else A("2.61325e-11"))
