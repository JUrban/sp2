"""Exact homogeneous-polynomial proof on all secant segments."""
from pathlib import Path
import ast
from flint import fmpz_poly as Poly, ctx
ctx.threads=1
if not __debug__:
    raise RuntimeError("Enable assertions")

source=Path(__file__).resolve().parents[2]/"lead/secant/cert.py"
raw={s.targets[0].id:ast.literal_eval(s.value)
     for s in ast.parse(source.read_text()).body
     if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name)
     and s.targets[0].id in ('vertices','terms')}
D=10**12
vertices=[(v*10**7,x*10**7) for v,x in raw["vertices"]]
terms=raw["terms"]
assert len(vertices)==21 and len(terms)==52
assert vertices[0]==(0,0) and vertices[-1]==(55*D//100,0)
assert max(x for v,x in vertices)==25300*10**7
assert sum(abs(x-y) for (_,x),(_,y) in zip(vertices,vertices[1:]))==2*25300*10**7
assert all(u<v for (u,_),(v,_) in zip(vertices,vertices[1:]))
assert all(0<x<v for v,x in vertices[1:-1])
assert D+4*sum(d for b,t,d in terms)==1109361476040
for b,t,d in terms:
    assert d>0 and 0<t<b<55*D//100 and b+t<D and 1000*(b*b+t*t)<345*D**2
    assert (D*D+t*t-b*b)**2+(2*b*t)**2<D**4
    (pair,)=[(u,x,v,y) for (u,x),(v,y) in zip(vertices,vertices[1:]) if u<b<v]
    u,x,v,y=pair
    assert (t-x)*(v-u)<(y-x)*(b-u)

# Split the last segment before testing integer coefficient signs.
assert all((u+v)%2==0 for u,v in zip(vertices[-2],vertices[-1]))
vertices.insert(-1,tuple((u+v)//2 for u,v in zip(vertices[-2],vertices[-1])))

def positive(p,n):
    # Prove (1+s)^(-n)*p(s)>0 on [0,infinity] including both endpoints.
    assert p.degree()==n and p[0]>0 and p[n]>0
    assert all(v>=0 for v in p.coeffs())
    return 1


def check(i):
    s=Poly([1,1])
    h=D*s
    v=Poly([vertices[i][0],vertices[i+1][0]])
    x=Poly([vertices[i][1],vertices[i+1][1]])
    x2,v2,h2=x*x,v*v,h*h
    q=h2+x2-v2
    p=2*(v2-x2)*h2-(v2+x2)**2
    ofs=4*314159*99999*q-100*10**10*x*v
    qstar=q*h2+x2*v2
    rise=99999*p*(6*h**8+3*p*h**4+2*p*p)*qstar-577200*x*v*h**14
    if i==0:
        assert all(w[j]==0 for w in (p,rise) for j in (0,1))
        p=p.right_shift(2)
        rise=rise.right_shift(2)
    small=[positive(100*q-69*h2,2),positive(9*h2-25*(x2+v2),2),
           positive(p,4-2*(i==0)),positive(ofs,2),positive(rise,16-2*(i==0))]
    num,den=Poly([0]),Poly([1])
    for b,t,d in terms:
        for c in [-b,b]:
            y2=(v+c*s)**2
            m=x2+y2-(t*s)**2
            denom=m*m+4*(t*s)**2*y2
            # denom>0 since a zero requires V=B and X=T.
            num,den=(num*denom+den*(d*h*s*m),den*denom)
    n=8*len(terms)
    # J>0 and .99999-J-13.23*XV^2/(Q+X^2V^2)^2>0.
    a=positive(num,n)
    gap=(99999*qstar*qstar-1323000*x*v2*h**5)*den-100000*qstar*qstar*num
    c=positive(gap,n+8)
    print(i+1,*small,a,c,flush=True)
    return sum(small)+a+c

if __name__=="__main__":
    print("segment Q norm P offset rise J gap")
    print("Total certificates",sum(check(i) for i in range(len(vertices)-1)))
