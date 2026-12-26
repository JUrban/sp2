"""Independent exact regression checks. These are supplementary to certify.py."""
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
import sys
from flint import fmpq as Q, fmpq_mat as Matrix
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from sprint.a19.moments import strip_kernel, catalan
from sprint.a02.certify import catalan as original_catalan


def direct_kernel(n,R,W,mx=6):
    """Expand all monomials explicitly instead of using exponentials."""
    m=n-1
    D=10**10
    p=[int(D*(W-R)/(W-Q(2*j,j+1))) for j in range(m-1)]
    zero=(0,)*(m-1)
    poly={zero:1}
    for i in range(m-1):
        next_poly={}
        power=poly
        for order in range(mx+1):
            # Add the order term of (1-Z_i)^(-1/2), then multiply by Z_i.
            tmp={}
            for exps,coef in power.items():
                next_poly[exps]=next_poly.get(exps,0)+coef*comb(2*order,order)
                if sum(exps)<mx:
                    for j in range(i+1):
                        z=exps[:j]+(exps[j]+1,)+exps[j+1:]
                        tmp[z]=tmp.get(z,0)+p[j]*coef
            power=tmp
        poly=next_poly
    total=Q(0)
    for exps,coef in poly.items():
        degree=sum(exps)
        total+=Q(coef*prod(factorial(k) for k in exps),(4*D)**degree*factorial(m+degree))
    return Q(int(10**17*total*prod(p)*factorial(n)/(2**m*D**(m-1))),10**17)


def check_moments(n):
    R=Q(169 if n==5 else 167,100)
    for delta in (1,200,600,1100,1500):
        W=R+Q(delta,10000)
        assert direct_kernel(n,R,W)==strip_kernel(n,R,W)
        for t in (0,1,2):
            c0=Q(2*(n-1),n)
            c=c0+(R-c0)*t/2
            b=Q(2*(n-2),n-1)+Q(t,100)
            got=catalan(n,W,R,b,c)
            ref=original_catalan(n,W,R,b,c)
            assert 0<got<=ref and got>=ref*(1-Q(1,10**10))
    print(n,'PASS 5 direct polynomial integrations and 15 Catalan comparisons')


def centred_simplex(dist,indices):
    """Use the edge basis based at site zero in the selected submetric."""
    root=indices[0]
    rest=indices[1:]
    H=Matrix([[(dist[i][root]+dist[j][root]-dist[i][j])/2 for j in rest] for i in rest])
    inv=H.inv()
    diag=Matrix([[dist[i][root]/2] for i in rest])
    weights=(inv*diag).entries()
    squared=sum(s*t for s,t in zip(weights,diag.entries()))
    lam=[1-sum(weights)]+weights
    return squared,lam,inv


def check_metric(n,edges,equality):
    N=n+1
    idx=list(range(N))
    D=[[Q(0)]*N for _ in idx]
    for i,j,length in edges: D[i][j]=D[j][i]=length
    dist=[[D[i][j]+(4 if i!=j else 0) for j in idx] for i in idx]
    q,lam,inv=centred_simplex(dist,idx)
    assert min(lam)>0 and Q(2*n,n+1)<=q<2
    t=1-q/2
    u=(1-(n-1)*t)/2
    B=Matrix([[int(i==j)-D[i][j]/4 for j in idx] for i in idx]).inv()
    M=Matrix(N,N)
    for i in idx[1:]:
        for j in idx[1:]: M[i,j]=inv[i-1,j-1]
        M[i,0]=M[0,i]=-sum(M[i,j] for j in idx[1:])
    M[0,0]=sum(inv.entries())
    for i in idx:
        for j in idx:
            assert 2*M[i,j]==B[i,j]-lam[i]*lam[j]/t
    for i,j in combinations(idx,2):
        others=[k for k in idx if k not in (i,j)]
        b,_,_=centred_simplex(dist,others)
        product=M[i,i]*M[j,j]
        det=product-M[i,j]**2
        assert det>0
        assert (q-b)*det==M[i,i]*lam[j]**2+M[j,j]*lam[i]**2-2*M[i,j]*lam[i]*lam[j]
        z=(q-b)/(4-q-b)
        assert M[i,j]>=0 or M[i,j]**2<=z*z*product
        if equality and (i,j)==(0,1):
            assert b==Q(2*(n-2),n-1)
            assert M[i,j]<0 and M[i,j]**2==z*z*product
        m=lam[i]+lam[j]
        cut=sum(lam[l]*lam[k]*D[l][k]/4 for l in (i,j) for k in others)
        assert sum(M[k,l] for k in others for l in others)<=m*(1-m)/(2*t)-cut/(2*t*(2*u-t))
        F=sum(D[k][l] for k,l in combinations(others,2))
        H=4-4/(4-4/q)
        for k,l in combinations(others,2):
            d=D[k][l]
            h=n-1
            base=Q(2*(h-1),h)  # 2-2/h
            assert F<=h*h*(H-base)-max(0,d-2*h*(H-base))**2/(4*H-4-d)


def check_geometry(n):
    for j in (0,1,5,11,15,20,30,39):
        check_metric(n,[(0,2,Q(j,10)),(1,3,Q(j,10))],True)
    check_metric(n,[(0,1,Q(21,10))],False)
    check_metric(n,[(0,j,Q(1,3)) for j in range(1,n+1)],False)
    check_metric(n,[(i,j,Q((i*11+j*7)%17,64)) for i,j in combinations(range(n+1),2)],False)
    print(n,'PASS 8 equality examples and 3 asymmetric metrics')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for n in (5,6):
        check_moments(n)
        check_geometry(n)
