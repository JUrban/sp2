"""Exact signs for adaptive contour geometry and pole tests."""
import ast
from pathlib import Path
from flint import fmpz_poly as Poly, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.threads=1
source=Path(__file__).resolve().parents[2]/"lead/adaptive/data.py"
data={e.targets[0].id:ast.literal_eval(e.value)
      for e in ast.parse(source.read_bytes()).body if isinstance(e,ast.Assign)}
D=10**12
vertices=[(v*10**4,x*10**4) for v,x in data["vertices"]]
terms=data["terms"]
assert len(vertices)==21 and len(terms)==116
assert vertices[0]==(0,0) and vertices[-1]==(55*D//100,0)
assert max(x for v,x in vertices)==25749676*10**4
assert sum(abs(x-y) for (_,x),(_,y) in zip(vertices,vertices[1:]))==2*25749676*10**4
assert all(u<v for (u,_),(v,_) in zip(vertices,vertices[1:]))
assert all(0<x<v for v,x in vertices[1:-1])
assert 1002065*10**6+4*sum(d for b,t,d in terms)==1114528823468
for b,t,d in terms:
    assert d>0 and 0<t<b<55*D//100 and b+t<D and 1000*(b*b+t*t)<345*D**2
    assert (D*D+t*t-b*b)**2+(2*b*t)**2<D**4
    (pair,)=[(u,x,v,y) for (u,x),(v,y) in zip(vertices,vertices[1:]) if u<b<v]
    u,x,v,y=pair
    assert (t-x)*(v-u)<(y-x)*(b-u)

def positive(p,n):
    assert p.degree()==n and p[0]>0 and p[n]>0
    assert all(v>=0 for v in p.coeffs())
    return 1


def check(i):
    h=D*Poly([1,1])
    v=Poly([vertices[i][0],vertices[i+1][0]])
    x=Poly([vertices[i][1],vertices[i+1][1]])
    x2,v2,h2=x*x,v*v,h*h
    q=h2+x2-v2
    p=2*(v2-x2)*h2-(v2+x2)**2
    qstar=q*h2+x2*v2
    ofs=4*314159*99999*qstar-100*10**10*x*v*h2
    base=99999*p*(6*h**8+3*p*h**4+2*p*p)*qstar-577200*x*v*h**14
    # Lower bound U_* by 7*x*v*h^2/(22*qstar).
    rise=22*qstar*base+396000*7*x2*v2*h**16
    if i==0:
        assert all(w[j]==0 for w in (p,rise) for j in (0,1))
        p=p.right_shift(2)
        rise=rise.right_shift(2)
    return sum((positive(100*q-69*h2,2),positive(9*h2-25*(x2+v2),2),
                positive(p,4-2*(i==0)),positive(ofs,4),positive(rise,20-2*(i==0))))

if __name__=="__main__":
    print("Triples",len(terms))
    print("Segments",len(vertices)-1)
    print("Strict signs",sum(check(i) for i in range(len(vertices)-1)))
