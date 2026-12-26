"""Weighted BV3 cancellation incorporating conditional variance of the BV kernel."""
from math import comb,isqrt
from flint import fmpz_mpoly_ctx, fmpz_mat as Mat, fmpz as Z
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a19"/"bv3"))
from certificate import *
from triangle import transform

def diagonal(w):
    n,d=w['dim'],w['d_bv']
    p=P([0])
    for k,block in enumerate(w['G']):
        G=gegen(n+2*k,d-k)
        for i,row in enumerate(block['entries']):
            q=sum(number(x)*z for x,z in zip(row,G))
            p+=(1-X*X)**k*q*G[i]
    return p

def poly(w,coeff):
    p,N=polynomial(w)
    diag=diagonal(w)
    h=max(p.degree(),diag.degree())
    ctx=fmpz_mpoly_ctx.get(("s","x","y"))
    s,x,y=ctx.gens()
    R=lambda a: 1+sum(c*(a-1)**(i+1) for i,c in enumerate(coeff))
    rr=[R(s),R(s*x*x),R(s*y*y)]
    co=[x*x+y*y-1,x*(1+y*y-x*x),y*(1+x*x-y*y)]
    den=2*x*y
    def homogeneous(poly,numerator):
        a=poly.numer()
        return sum(a[i]*numerator**i*den**(h-i) for i in range(len(a)))
    core=p-diag
    A=ctx.constant(0)
    for i,c in enumerate(co):
        ri,rj,rk=rr[i:]+rr[:i]
        u=homogeneous(core,c)*diag.denom()
        v=homogeneous(diag,c)*core.denom()
        A+=ri**2*(2*rj*rk*u+(rj+rk)*v)
    return A

def check(w,coeff,verbose=False):
    c=dyad(float.fromhex(w['s0_hex']))
    T=1/(2*(1-c))
    assert 1<T<2
    assert all(type(u) is int and u>=0 for u in coeff)
    A=poly(w,coeff)
    d,b,h=map(int,A.degrees())
    m=max(b,h)
    D=max(i+j for (l,i,j),v in A.terms())
    den=Z(2**16)
    num=Z(isqrt(int(T.p*den*den//T.q))+1)-den
    ns=Z(int(T.p*den//T.q)+1)-den
    assert (den+num)**2>T*den**2 and den+ns>T*den
    L=Mat([[comb(j,i) for j in range(m+1)] for i in range(m+1)])
    Ls=Mat([[comb(j,i) for j in range(d+1)] for i in range(d+1)])
    Cs=Mat([[ns**i*den**(d-i) if i==j else 0 for j in range(d+1)] for i in range(d+1)])
    P=Mat(d+1,(m+1)**2)
    for (l,i,j),v in A.terms():
        P[l,int(i)*(m+1)+int(j)]=v
    P=transform(d)*Cs*Ls*P
    ZD,ZM=transform(D),transform(m).transpose()
    powers=[num**i*den**(D-i) for i in range(D+1)]
    for l in range(d+1):
        M=L*Mat(m+1,m+1,[P[l,k] for k in range((m+1)**2)])*L.transpose()
        C=Mat(D+1,m+1)
        for i in range(m+1):
            for j in range(m+1):
                if i+j>D: assert not M[i,j]
                else: C[i+j,i]=M[i,j]*powers[i+j]
        F=ZD*C*ZM
        if verbose:
            bad=[divmod(k,m+1) for k,v in enumerate(F.entries()) if v>=0]
            print(l,len(bad),bad[:4],flush=True)
        assert all(v<0 for v in F.entries()), 'trivariate coefficients'
    return (d+1)*(D+1)*(m+1)

if __name__=="__main__":
    import sys
    w=json.loads(Path(sys.argv[1]).read_text())
    if 'caps' in w:w=w['caps'][0]
    print(check(w,list(map(int,sys.argv[2:])),True))
