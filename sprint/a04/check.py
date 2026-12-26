"""Directed interval checks for the two-axis packet shift."""
from flint import arb, ctx
ctx.prec = 100
A = arb
k = A("1.118")
alpha = A(".117")
beta = A(".058")
q = A(".6366")
C0 = k*(1-alpha-beta+alpha*beta/2)
def B(r):
    if r < A(".31829"):
        return A(0)
    if r < A(".31831"):
        r = A(".31832")
    c = 1-q/(2*r)
    s = (1-c*c).sqrt()
    u = (1/s-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())

# Mesh certificates over the short and long radial ranges
for j in range(1500, 6700):
    assert B(A(j+1)/10000) < A(".91")*j/10000
for j in range(850, 40000):
    assert B(A(j+1)/10000)+A(".0938") < k*j/10000
assert (A(2)/A(".75")).log()-4*(k-A(".75")) < -A(".0938")
assert A(".15") < q/4
print("radial checks OK")

d = A("3.96")
e = A("4.237")
C = (d-1/d)/4
assert C > C0
print("C0", C0.str(10), "C_min", C.str(10))
assert 2+A(5).sqrt() < e
assert A("4.023")-1/(4*A("4.023")) > d
def T(x): return 1/x-k*alpha**2
def L(x): return 1/(x+(1+x*x).sqrt())-k*beta**2
assert T(e)>0 and L(e)>0
assert alpha**2/T(e)+beta**2/L(e)<A(".092")
assert (A(".67").sqrt()-A(".085").sqrt())**2/A(".092")>3
assert A(".3")*3+2*A(".7").log() > A(".18")

cost = -((d*T(d))*(d+(1+d*d).sqrt())*L(d)).log()
assert cost < A(".0933")
der = (k*alpha**2/(1-k*alpha**2*e)
       +2*k*beta**2/(1-k*beta**2*(e+(1+e*e).sqrt())))
assert der < A(".03")
assert A(".03") < A(".67")/4
print("cost", cost.str(10), "derivative upper", der.str(10))
