"""Heuristic finite choices. Only the rounded outputs are used in replay."""
import numpy as np
from scipy.optimize import root,minimize
from enclose import *

def parameters(params):
    a=params[::2]; b=params[1::2]
    A=a*(1+a); B=b*(1+b)
    fb=A[:,None]-B[None,:]
    fa=A[:,None]-A[None,:]
    np.fill_diagonal(fa,1)
    F=np.sqrt(A)/(1+2*a)*np.prod(fb,axis=1)/np.prod(fa,axis=1)
    Z=1-2*sum(F)
    hs=np.log1p(1/params)
    U=sum(np.log1p(a)+a*hs[::2])-sum(np.log1p(b)+b*hs[1::2])
    return a,b,A,B,fa,fb,F,Z,hs,U

def grad(params):
    a,b,A,B,fa,fb,F,Z,hs,U=parameters(params)
    fa=1/fa;np.fill_diagonal(fa,0)
    da=(1+2*a)*((.5/A+(1/fb).sum(1)-fa.sum(1))*F+F@fa)-2*F/(1+2*a)
    db=-(1+2*b)*(F@(1/fb))
    out=hs.copy()
    out[1::2]=-out[1::2]-db/Z
    out[::2]-=da/Z
    return out*params

def tune(p,target):
    params=np.asarray(read_rows()[p],float)
    for x in np.linspace(np.log(params[-1]),np.log(target),7):
        def fn(y):return grad(np.exp(np.r_[y,x]))[:-1]
        r=root(fn,np.log(params[:-1]),tol=1e-10)
        if max(abs(r.fun))>1.e-9:raise ValueError(r)
        params=np.exp(np.r_[r.x,x])
    return params

def show(n,p,target,widths,shape,r=192):
    rows=tune(p,target)
    v=score(n,n,rows,widths,r=r,shape=shape)
    print(n,p,target,",".join(f"{z:.9g}" for z in rows),float(v.upper()),flush=True)
if __name__=="__main__":
    for n,p in [(65536,3),(100000,3),(350000,4),(400000,4),(500000,4),(750000,4),(3000000,5)]:
        for wid in [1.65,1.9,2.1,2.3,2.5]:
            x=max(float(read_rows()[p][-1]),((wid+(wid**2+6.01)**.5)/2)**2/(n-2*p-1))
            try:show(n,p,x,[4.6]*(p-2)+[wid],[7]*(p-2)+[0])
            except Exception as e: print("invalid",str(e)[:120])
