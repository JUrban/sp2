"""Find thin peaks by evaluating the symmetric polynomial on a Cartesian grid.

The projected kernel is a Chebyshev series in its third argument, with
coefficients that can be computed once per pair of grid coordinates.
The grid and the local optimization are only for candidate discovery.
"""
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.ndimage import maximum_filter

def sample(b,K,x):
    n=len(x)
    xx=chebvander((2*x+1-b.c)/(1+b.c),b.d)
    uv=(x[:,None]*x).reshape(-1,1)
    w=1-x*x
    v=(w[:,None]*w).reshape(-1,1)
    F=np.zeros((n*n,b.kmax+1))
    h,previous=np.ones((n*n,1)),np.zeros((n*n,1))
    for k in range(b.kmax+1):
        m=b.d+1-k
        G=K[:m*m].reshape(m,m)
        K=K[m*m:]
        a=xx[:,:m]
        U=(a@G@a.T).reshape(-1,1)
        F[:,:k+1]+=U*h
        z=(2.*k+b.n-3)/(k+b.n-3)
        new=np.zeros((n*n,k+2))
        new[:,1]=h[:,0]
        if k:
            new[:,:k]+=h[:,1:]*.5
            new[:,2:]+=h[:,1:]*.5
        new[:,:k+1]-=uv*h
        new*=z
        new[:,:previous.shape[1]]+=(1-z)*v*previous
        h,previous=new,h
    W=(F@chebvander(x,b.kmax).T).reshape(n,n,n)
    S=W+W.transpose(2,0,1)+W.transpose(1,2,0)
    return S

def locate(b,K,points=90,limit=440,threshold=1.015):
    # Dense around the common near-contact directions. Include the
    # actual cap and the boundary of the normalized complete triangle.
    x=np.r_[np.linspace(-1,b.c,points),.5,1-.25/(1-b.c),b.c]
    for v in [-.63,-.52,-.17,.19,.5]:
        x=np.r_[x,v+np.linspace(-.036,.036,10)]
    x=np.r_[x,.5+np.array([-2,-1,1,2])*.001]
    x=np.unique(x[(x>=-1)&(x<=b.c)])
    S=sample(b,K,x)
    v=x[:,None]*x
    q=np.sqrt(np.maximum(0,(1-x**2)[:,None]*(1-x**2)))
    lo,hi=np.maximum(v-q,x),v+q
    lo[np.tril_indices(len(x),-1)]=2.
    S[(x<lo[:,:,None]-1e-12)|(x>hi[:,:,None]+1e-12)]=-1e30
    ij=np.where((S==maximum_filter(S,size=3))&(S>-1e29))
    sort=np.argsort(-S[ij])[:limit]
    pts=x[np.stack(ij,axis=1)[sort]]
    return b.locate(K,pts,threshold)
