"""Directed interval checks for the extra angular correlation."""
from flint import arb, ctx
ctx.prec=100
A=arb
k=A("1.118048")
a=A(".1168")
b=A(".0575")
h=A(".0073")
D=A("3.9465")
def rate(r):
    if r<A(".31829"):return A(0)
    if r<A(".31831"):r=A(".31832")
    c=1-A(".3183")/r
    u=(1/(1-c*c).sqrt()-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())
def bound(l,r,depth=0):
    if rate(r)+A(".09403")<k*l:return 1
    assert depth<35,(l,r)
    mid=(l+r)/2
    return bound(l,mid,depth+1)+bound(mid,r,depth+1)
print("shells",bound(A(".085"),A(4)))
assert (A(2)/A(".75")).log()-4*(k-A(".75")) < -A(".09403")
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
assert cost(D)<A(".094020")
der=(k*a*a+2*k*b*b+h*h*(L+2*e))*cost(e).exp()
print("derivative upper",der.str(14))
assert der<A(".03")
