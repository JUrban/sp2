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
