"""The sheared packet at D=2.4156."""
from flint import arb,ctx
ctx.prec=100
A=arb
D=A("2.4156")
t=A(1)
ell=1/(D+(1+D*D).sqrt())
h=(2*D-1+ell)/4
kap=h+(1+ell)/4
C=(D-1)/2
print("h", h.str(14), "kap", kap.str(14), "C", C.str(14))
assert h.log()>A(".007451")
assert kap/h<A("1.3")
assert A(".50")/(A("1.3")**2)>A(".29")
def B(R):
    if R<A(".31829"):return A(0)
    if R<A(".31831"):R=A(".31832")
    c=1-A(".3183")/R
    u=((1-c*c).rsqrt()-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())
for j in range(1500,5000):
    assert B(A(j+1)/10000)<C*j/10000-A(".0001")
for j in range(2900,5830):
    assert B(A(j+1)/10000)<kap*j/10000-(kap/h).log()-A(".001")
assert B(A(".583"))+A(".0000001")<1+A(".583").log()+A(".00745")
assert A("2.5151")-1/(4*A("2.5151"))>D
print("OK")
