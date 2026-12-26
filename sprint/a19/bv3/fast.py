import numpy as np
from cvxopt import solvers,matrix
from types import SimpleNamespace
import time

def solve(q,A,b,Ns,d,blocks,verbose=False):
    st=time.time()
    s=[len(C) for sl,C,i,j,off in blocks]
    n=Ns+2*d
    m=n+sum(z*z for z in s)
    G=np.zeros((m,len(q)))
    start=0
    for part in A:
        G[start:start+len(part)]=part
        start+=len(part)
    assert start==Ns
    idx=np.arange(2*d)
    G[Ns+idx,idx]=-1
    p=n
    for sl,C,i,j,off in blocks:
        G[p+j+i*len(C),np.arange(sl.start,sl.stop)]=-off
        p+=len(C)**2
    h=np.zeros(m);h[:n]=b[:n]
    dims=dict(l=n,s=s,q=[])
    solvers.options.update(show_progress=verbose,maxiters=60,abstol=1e-8,reltol=1e-8,feastol=1e-9,refinement=1)
    r=solvers.conelp(matrix(q),matrix(G),matrix(h),dims,kktsolver='chol2' if not s else 'chol')
    return SimpleNamespace(status=r["status"], iterations=r["iterations"],solve_time=time.time()-st,x=np.asarray(r['x']).ravel(),z=np.asarray(r['z']).ravel())
