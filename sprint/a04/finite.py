"""Directed interval checks for the extra angular correlation."""
from flint import arb, ctx
ctx.prec=100
A=arb
k=A("1.1179883")
a=A(".1168")
b=A(".0575")
h=A(".0073")
D=A("3.94631")
def rate(r):
    if r<A(".31829"):return A(0)
    if r<A(".318311"):r=A(".31832")
    c=1-A(".31830975")/r
    u=(1/(1-c*c).sqrt()-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())
def bound(l,r,depth=0):
    if rate(r)+A(".094012")<k*l:return 1
    assert depth<35,(l,r)
    mid=(l+r)/2
    return bound(l,mid,depth+1)+bound(mid,r,depth+1)
print("shells",bound(A(".085"),A(4)))
assert (A(2)/A(".75")).log()-4*(k-A(".75")) < -A(".094012")
C0=k*(1-a-b+a*b/2)-h/2
C=(D-1/D)/4
print("C",C.str(14),"C0",C0.str(14))
assert C>C0 and C>A(".92")
assert A("4.009")-1/(4*A("4.009"))>D
e=A("3.96")
L=e+(1+e*e).sqrt()
tt=1/e-k*a*a
ll=1/L-k*b*b
assert tt>0 and ll>0
assert h<A(".05")*(tt*ll).sqrt()
assert (a*a/tt+b*b/ll)/A(".95")<A(".092")
assert max(1/D,1/(2*D))+h < 1

def cost(d):
    r=d+(1+d*d).sqrt()
    return -((1-d*k*a*a)*(1-r*k*b*b)-h*h*d*r).log()
print("cost",cost(D).str(14))
assert cost(D)<A(".094010")
der=(k*a*a+2*k*b*b+h*h*(L+2*e))*cost(e).exp()
print("derivative upper",der.str(14))
assert der<A(".03")

# Explicit slit conversion
pi=A.pi()
Y=A("4.00857")
z=(-pi*Y).exp()
x=(Y+z/2)/(1-2*Y*z)
assert x-1/(4*x)>D
assert (1-pi*Y*z/2)*(1-2*Y*z) > A(".99")
assert 2*(pi*Y-1)*z*(Y+z/2) < A(".01")
assert 1/pi-A("1.025")*Y*Y*z > A(".31825")
M=A(3)*10**28
assert A(4172).log()/M < A(".0000009")
for c in [A(".318"),A(".31825")]:
    slit_b=pi*c/(2*(pi*Y).cosh()**2)
    assert slit_b<A("2e-10")
    assert c/(pi*Y).cosh()<A(".000006")
    assert (2/pi)*(1-slit_b)>A(".6366195")
    assert M*slit_b**2*slit_b.sqrt()>M.log()
    gain=(1-100*slit_b.sqrt())*slit_b/(2*A(2).log())
    print("slit", c.str(6),"b",slit_b.str(15),"gain",gain.str(15))
    assert gain>A("1.6601e-11")
    if c>A(".3182"):
        assert gain>A("1.66145e-11")
