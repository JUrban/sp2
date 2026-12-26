"""Exact coefficient data from the pinned 7D package."""
from pathlib import Path
from math import comb, factorial
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Poly, arb, ctx
from functools import lru_cache
import hashlib,json,os
here=Path(__file__).parent
default=here/'coeff.json'
raw=Path(os.environ.get('HESSE7_COEFF',default)).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='f8269455327c54f80f914bdf265f6a18c3e0342df1b7020ef98971beb92e23b8'
data=json.loads(raw)
X=Poly([0,1])
def mq(m):
    return Mat([[Q(v) for v in row] for row in m])
z=[Q(x) for x in data['z']]
theta=Q(data['theta'])
As=[mq(m) for m in data['A']]
Bs=[[mq(m) for m in shell] for shell in data['B']]
Ms=[mq(m) for m in data['spot']]
ad=[[Q(x) for x in row] for row in data['adjust']]
prices=[Q(x) for x in data['price']]
bump=Q(data['bump'])
def laguerre(n):
    v=[Q(1)]
    for i in range(1,n+1):
        v.append(v[-1]*Q(-4*(n+1-i),i*(2*i+5)))
    return Poly(v)
p=sum(Q(c)*laguerre(i) for i,c in enumerate(data['c']))
def ultras(dim,N):
    p=[Poly([1]),X]
    for k in range(1,N):
        p.append(((2*k+dim-2)*X*p[k]-k*p[k-1])/(k+dim-2))
    return p[:N+1]
L=ultras(3,14)
G=ultras(7,14)
def bil(a,B,b):
    return sum(a[i]*sum(B[i,j]*b[j] for j in range(len(b))) for i in range(len(a)))
def h(block,adj):
    g=len(block)
    return (2*bil([1]*g,block[0],L[:g])+sum(bil(L[:g-i],B,L[:g-i])*(1-X**2)**i for i,B in enumerate(block))+2*sum(x*f for x,f in zip(adj[:-1],L)))/3
hs=[h(x,y) for x,y in zip(Bs,ad)]
breaks=[Q(x,1000) for x in [2000,2005,2140,2355,2546]]
rs=[4,4,3,3]
def phi(j):
    u=2*(X-breaks[j])/(breaks[j+1]-breaks[j])-1
    v=[Poly()] * 14
    off=sum(rs[:j])
    for i in range(rs[j]):
        v[off+i]=L[i](u)
    return v
ph=[phi(j) for j in range(4)]
@lru_cache(maxsize=1024)
def bernmatrix(a,b,n):
    return Mat([[sum(Q(comb(i,r)*comb(n-i,k-r),comb(n,k))*b**r*a**(k-r)
                     for r in range(max(0,k-n+i),min(i,k)+1))
                 for k in range(n+1)] for i in range(n+1)])
def bernpolys(polys,a,b,n):
    assert all(f.degree()<=n for f in polys)
    return bernmatrix(a,b,n)*Mat([[f[i] for i in range(n+1)] for f in polys]).transpose()
ctx.prec=128
R2=Q(81,50)
def D0(j):
    v=ph[j]
    return (sum(bil(v,m,v) for m in As)/2+
            sum(x*f for x,f in zip(z,v))+
            (sum(sum(shell[0].entries())+2*sum(a[:-1])+a[-1] for shell,a in zip(Bs[j:],ad[j:]))+
             (Ms[0][7,7] if j==0 else Q(0)))*Q(1,6))
Ds=[D0(j) for j in range(4)]
def col(x):return Mat([x]).transpose()
def dot(v,m):
    return (col(v).transpose()*m*col(v))[0,0]
def S(d):
    h=d/2
    return arb.pi()**3/6*(16*arb(R2).sqrt()**7/35-R2**3*h+R2**2*h**3-3*R2*h**5/5+h**7/7)
def pot(d):
    t=7*d*d/4
    return p(t)*arb(-t).exp()
def D(j,d):return Ds[j](d)+S(d)+pot(d)
def positive_definite(m):
    assert m==m.transpose()
    for i in range(1,m.nrows()+1):
        assert Mat([[m[r,c] for r in range(i)] for c in range(i)]).det()>0
def check_data():
    assert len(As)==15 and len(z)==14 and len(ad)==len(Bs)==3
    for m in As:
        assert m.nrows()==14
        positive_definite(m)
    for n,B,v in zip([11,11,7],Bs,ad):
        assert len(B)==n and len(v)==n+1
        for j,m in enumerate(B):
            assert m.nrows()==n-j
            positive_definite(m)
    assert len(Ms)==7 and [m.nrows() for m in Ms]==[8]+[7]*6
    for m in Ms:positive_definite(m)
    assert theta==Q(106613798993,10**10)
    assert Q(data['T'])==7 and p[0]==Q(2435455380809,125000000000000)
    assert sum(Q(c)*(-1)**i for i,c in enumerate(data['c']))==Q(16803837047543,200000000000000)
    assert len(prices)==3 and min(prices)>0 and bump>0
    print('Hesse data passed')
