"""Fit a potential on the Freudenthal triangulation. Only check.py certifies it."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack
from itertools import product
B=np.array([[4,3,2,1],[3,6,4,2],[2,4,6,3],[1,2,3,4]])
def find(n,prec=10**7):
    m=n+1
    V=np.indices([m]*4).reshape(4,-1).T
    h=len(V)
    T=V.sum(axis=1)/n
    q=np.sum((V@B)*V,axis=1)-4*n*n
    hi=np.where(q>=0)[0]
    a,b,c,d=V.T
    i,j,k,l=(a*m+b)*m+c,(b*m+c)*m+d,(c*m+b)*m+a,(d*m+c)*m+b
    A=csr_matrix((np.tile([1,-1,-1,1],h),(np.repeat(np.arange(h),4),np.stack([i,j,k,l],axis=1).flatten())),(h,m**3))
    rows=[A[hi]];bounds=[T[hi]-1]; margin=[~((T[hi]==1)&(np.max(V[hi],axis=1)==n))]
    for e in np.array(list(product([0,1],repeat=4)))[1:]:
        idx=np.where((q<0)&np.all(V+e<=n,axis=1))[0]
        if not len(idx):continue
        L=np.ravel_multi_index((V[idx]+e).T,[m]*4)
        mask=q[L]>0
        idx,L=idx[mask],L[mask]
        if not len(idx):continue
        u=e@B@e
        v=V[idx]@B@e
        t=np.floor(prec*(-v+np.sqrt(v*v-u*q[idx]))/u)/prec
        rows.append(A[idx].multiply((1-t[:,None]))+A[L].multiply(t[:,None]))
        bounds.append(T[idx]*(1-t)+T[L]*t-1)
        margin.append(np.ones(len(t)))
    AA=vstack(rows).tocsr()
    rhs=np.concatenate(bounds)
    mm=np.concatenate(margin)
    res=linprog(np.r_[np.zeros(m**3),-1],A_ub=hstack([AA,mm[:,None]]),b_ub=rhs,bounds=[(-.25,.25)]*m**3+[(-1,1)])
    print(n,len(rhs),res.success,res.x[-1] if res.success else None,flush=True)
    if res.success:
        P=res.x[:-1].reshape((m,)*3)
        P-=P.transpose(2,1,0).copy()
        print('range',np.min(P),np.max(P))
        if res.x[-1]>0:
            print(np.round(P,4) if n<=3 else 'yes')
            Path('trial-potential.json').write_text(json.dumps(np.rint(P*1000).astype(int).tolist())+'\n')
            return True
if __name__=="__main__":
    find(5)
