"""Exact data of Li's 6D certificate. Polynomial transforms use rationals."""
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat as Mat, arb, ctx
import hashlib,json
from functools import lru_cache

here=Path(__file__).parent
raw=(here.parents[1]/'external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D6/D6_BONF_R8_5_2BLK.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='ea2131d8a486fb5322c920f99386dd9a5dfa2da819c32168984606687025eef1'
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
G=ultras(6,14)
def bil(a,B,b):
    return sum(a[i]*sum(B[i,j]*b[j] for j in range(len(b))) for i in range(len(a)))
def h(block):
    g=len(block)
    return (2*bil([1]*g,block[0],L[:g])+sum(bil(L[:g-i],B,L[:g-i])*(1-X**2)**i for i,B in enumerate(block)))/3
hs=[h(x) for x in Bs]
breaks=[Q(2),*[Q(x) for x in data['shells']],Q(data['d_end_basis'])]
def phi(j):
    u=2*(X-breaks[j])/(breaks[j+1]-breaks[j])-1
    v=[Poly()] * 16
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
A=Q(202,100)
B=Q(225,100)
R2=Q(167,100)
markprices=[(A,Q(2025,1000),100),(Q(2025,1000),Q(203,100),120),(Q(203,100),Q(2045,1000),140),(Q(2045,1000),B,160)]
def check_data():
    assert data['dimension']==6 and R2==Q(data['R_sq'])
    assert breaks==[Q(2),Q(214,100),Q(222,100),Q(246,100),Q(259,100)]
    assert data['rs']==[4]*4 and data['D']==14 and data['degs']==[12,8,6]
    assert len(As)==15 and len(Bs)==3
    assert M.nrows()==17 and all(m.nrows()==16 for m in As)
    assert all(M[i,j]==As[0][i,j] for i in range(16) for j in range(16))
    assert M[16,16]/2==Q(data['claimed_U6_bound'])
    for k,g in enumerate(data['degs']):
        assert len(Bs[k])==g+1
        for i,m in enumerate(Bs[k]):
            assert m.nrows()==g+1-i
    for m in [*As,*(x for b in Bs for x in b)]:
        assert m==m.transpose()
        for i in range(1,m.nrows()+1):
            assert Mat([[m[r,c] for r in range(i)] for c in range(i)]).det()>0
    assert M==M.transpose() and M.det()==0
    print('Li D6 data passed')
if __name__=='__main__':check_data()
