"""Optional numerical search for the radial residual in bridge.py."""
from math import log,pi,sqrt
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,splu
from bridge import graph_rows,setup

def fit(n,k,rows,sigma,shift=1.9,width=2):
    root,edges=setup(n,k,rows)
    dmax=max(root)
    d=np.array([float(w/dmax) for w in root])
    size=len(root)
    A=coo_matrix((np.array(list(edges.values()))*2.**-60,np.array(list(edges)).T),
                 shape=(size,size)).tocsc()
    A=A+A.T
    lam=eigsh(A,k=1,sigma=sigma,v0=np.ones(size),tol=1e-12)[0][0]
    s=lam-shift*(1-lam)/n
    M=(A-s*eye(size)).tocsc()
    idx=np.where([hi-i<width for j,lo,hi in rows for i in range(lo,hi+1)])[0]
    E=np.zeros((size,len(idx)))
    E[idx,np.arange(len(idx))]=1
    Y=splu(M).solve(E)
    c=n/(2*(1-s))
    def scoregrad(r):
        u=Y@r
        v=np.maximum(u,0)
        norm=v@v
        dv=d@v
        if dv<=0:return 1e4,np.zeros(len(idx))
        mv=M@v
        e=(v@mv)/norm
        t=e*c
        rt=sqrt((1-t)**2+pi*t)
        rho=(1+t+rt)/2
        dr=.5+(2*t-2+pi)/(4*rt)
        score=2*log(dv)-log(norm)-log(rho)
        grad=2*(d/dv-v/norm-dr/rho*c*(mv-e*v)/norm)
        return score,Y.T@(grad*(u>0))
    res=minimize(scoregrad,d[idx]**2,jac=True,bounds=[(0,None)]*len(idx),
                 method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-9,'maxiter':200})
    return list(map(int,np.rint(res.x*10000/res.x.max())))

if __name__=='__main__':
    print(fit(27950,563,list(graph_rows()),.62611))
