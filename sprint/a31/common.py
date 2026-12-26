"""Exact data of Li's 5D certificate. Polynomial transforms use rationals."""
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat as Mat, arb, ctx
import hashlib,json
from functools import lru_cache

here=Path(__file__).parent
raw=(here.parents[1]/'external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2'
data=json.loads(raw)
X=Poly([0,1])
def mq(m):
    return Mat([[Q(v) for v in row] for row in m])
M=mq(data['M0'])
As=[mq(m) for m in data['As']]
Bs=[[mq(m) for m in shell] for shell in data['Bs']]
def ultras(dim,N):
    p=[Poly([1]),X]
    for k in range(1,N):
        p.append(((2*k+dim-2)*X*p[k]-k*p[k-1])/(k+dim-2))
    return p[:N+1]
L=ultras(3,14)
G=ultras(5,16)
def bil(a,B,b):
    return sum(a[i]*sum(B[i,j]*b[j] for j in range(len(b))) for i in range(len(a)))
def h(block):
    g=len(block)
    return (2*bil([1]*g,block[0],L[:g])+sum(bil(L[:g-i],B,L[:g-i])*(1-X**2)**i for i,B in enumerate(block)))/3
hs=[h(x) for x in Bs]
breaks=[Q(2),*[Q(x) for x in data['shells']],Q(data['d_end_basis'])]
def phi(j):
    u=2*(X-breaks[j])/(breaks[j+1]-breaks[j])-1
    v=[Poly()] * 13
    off=sum(data['rs'][:j])
    for i in range(data['rs'][j]):
        v[off+i]=L[i](u)
    return v
ph=[phi(j) for j in range(4)]
@lru_cache(maxsize=1024)
def bernmatrix(a,b,n):
    # ith Bernstein coefficient of ((1-z)a+zb)^k
    return Mat([[sum(Q(comb(i,r)*comb(n-i,k-r),comb(n,k))*b**r*a**(k-r)
                     for r in range(max(0,k-n+i),min(i,k)+1))
                 for k in range(n+1)] for i in range(n+1)])
def bernpolys(polys,a,b,n):
    assert all(f.degree()<=n for f in polys)
    return bernmatrix(a,b,n)*Mat([[f[i] for i in range(n+1)] for f in polys]).transpose()
ctx.prec=128
A=Q(201,100)
B=Q(228,100)
R=Q(13,10)
