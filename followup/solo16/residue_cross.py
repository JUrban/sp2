"""A separate exact check with python-flint and SymPy. See residue.md."""
from flint import fmpq_poly as Poly,fmpq as Q
import sympy as sp
from math import factorial as fac
from pathlib import Path
import json,sys

def require(condition):
    if not condition:raise ValueError("arithmetic condition failed")

def angular(t,a,V):
    x=sp.Symbol("x")
    R=sp.Rational
    j=sp.Integer(16)
    t,a=R(t),R(a)
    h=(1-j/(32+32*t))**2
    P=[sp.gegenbauer(i,7,x)/sp.gegenbauer(i,7,1) for i in range(0,9,2)]
    def co(expr):
        return sp.Matrix(5,5,lambda i,k:P[k].expand().coeff(x,2*i)).inv()*sp.Matrix(
            [expr.expand().coeff(x,2*i) for i in range(5)])
    witness=co(x**2*(x**2-h)*(16*x**2-1)**2)
    require(min(witness)>0 and sum(witness)<6000*witness[0])
    sq=(1-x**2/a)**2
    m=co((1-4*x*x)*sq)[:4]
    b=co(4*x*x*sq)[:4]
    require(max(m)<0)
    r=-sum(P[i]*b[i]**2/m[i] for i in range(4))
    cap=sum(max(0,r.expand().coeff(x,2*i))*h**i for i in range(4))
    den=2*((1-4*x*x)*sq).subs(x,t/2)
    require(t**2<4*a and den>0)
    vals=[-m[0]*V**2, 2*m[0]*V-sum(m), 2*b[0]*V-2*sum(b)+t*(r.subs(x,1)+6000*cap)]
    return [Q(str(y/den)) for y in vals]

X=Poly([0,1])
def positive(q,depth=0):
    # Map the positive ray to [0,1] and [1,infinity) via y/(y+1), y+1.
    # After transforming, positivity of ordinary coefficients suffices.
    z=q.numer().coeffs()
    if min(z)>=0:return 1
    require(depth<75 and z[0]>0 and z[-1]>0)
    high=q(X+1)
    lo=Poly(Poly(q.coeffs()[::-1])(X+1).coeffs()[::-1])
    return positive(lo,depth+1)+positive(high,depth+1)

def interval(P,l,r):
    # q(y)=(1+y)^d P(l+(r-l)/(1+y)).
    d=P.degree()
    v=P(l+(r-l)*X).coeffs()
    require(len(v)==d+1)
    return positive(Poly(v[::-1])(X+1))

def check(obj):
    s,z,b,c,t,a,u,V=[obj[k] for k in ('s','z','b','c','tau','a','u','V')]
    require(s==16 and b>=0 and c>=0 and u>0 and 0<Q(t)<=Q(3,50) and 0<Q(a)<1)
    A,B,C=angular(t,a,V)
    t=Q(t)
    v=Q(u+1,2)
    w=Poly([])
    f=h=Poly([])
    p=Poly([1])
    for j,k in enumerate(z):
        f+=k*p
        h+=(-1)**j*k*p
        w,p=p,((2*j+8-16*X)*p-j*w)/(j+8)
    require(h(0)>0)
    print("Nonnegative rays, leaf counts",positive(h(11*X)),positive(-f(Q(9,4)+11*X)))
    # Bound exp(-8x) directly above and below by alternating Taylor sums.
    E=Poly([Q((-8)**i,fac(i)) for i in range(132)])
    scaled=[(2**17-2)*f*y for y in (E,E-E[131]*X**131)]
    lp=16*b+c*v
    near=b*(1+48*(2-X))
    far=b*(1-4*(X-2))
    bounds=[lp-c*(B+C*(X-1))/u,lp,near+c*v,near+c,far+c,far]
    nodes=[Q(1),1+t,Q(7,4),2-t,Q(2),2+t,Q(9,4)]
    leaves=[[interval(Poly([cap]) - w if not isinstance(cap,Poly) else cap-w,l,r)
            for w in scaled] for cap,l,r in zip(bounds,nodes,nodes[1:])]
    print("Taylor brackets for exp(-8x) pass",leaves)
    budget=16*b+c*v+c*A/(65535*u)
    result=(f(0)+budget)*256/(fac(8)*h(0))
    print("Density upper comparison",result)
    claim=sp.Rational(obj['claim'])
    require(result<Q(str(claim)))

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('residue.json')
    check(json.loads(path.read_text()))
