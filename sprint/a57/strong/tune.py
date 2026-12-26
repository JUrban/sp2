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

def show(n,p,target,widths,shape,r=48):
    rows=tune(p,target)
    v=score(n,n,rows,widths,r=r,shape=shape)
    print(n,p,target,",".join(f"{z:.9g}" for z in rows),float(v.upper()),flush=True)
if __name__=="__main__":
    for n,p in [(65536,3),(100000,3),(350000,4),(400000,4),(500000,4),(750000,4),(3000000,5)]:
        for wid in [1.65,1.9,2.1,2.3,2.5]:
            x=max(float(read_rows()[p][-1]),((wid+(wid**2+6.01)**.5)/2)**2/(n-2*p-1))
            try:show(n,p,x,[4.6]*(p-2)+[wid],[7]*(p-2)+[0])
            except Exception as e: print("invalid",str(e)[:120])

def optimize(n,p):
    base=np.array(read_rows()[p],float)
    alpha=base[-1]*(n-2*p-1)
    J=int(alpha+6*alpha**.5+3)
    scale=1/np.sqrt(n*base)
    shape=[7]*(p-2)+[0]
    def propose(vec):
        rows=base*np.exp(vec[:len(base)]*scale)
        width=4.5*np.exp(.3*vec[len(base):-2])
        r=alpha*np.exp(vec[-2]*scale[-1])
        nu=1.1*np.exp(.4*vec[-1])
        return rows,[*width,0],(J,r,nu)
    def f(vec):
        rows,w,ds=propose(vec)
        try:
            v=score(n,n,rows,w,r=48,shape=shape,discrete=ds)
            return (float(v.upper())-2.8)*n**(1/3)
        except AssertionError:return 1e4+sum(vec*vec)
    res=minimize(f,np.zeros(3*p-1),method="BFGS",options={"eps":1e-4,"gtol":1.e-3,"maxiter":30})
    np.set_printoptions(precision=12)
    rows,w,ds=propose(res.x)
    print("search",n,p,res.success,res.nfev,res.message,res.fun/n**(1/3)+2.8,flush=True)
    print("vector",res.x,"rows",list(map(float,rows)),"w",list(map(float,w)),"ds",ds,flush=True)
    return rows,w,ds

def precond(n,k,cap=10000):
    from measure import cases
    p,bb,ww,nu=cases[k]
    base=np.array(bb,float)
    alpha=base[-1]*(n-2*p-1)
    J=int(alpha+5*alpha**.5+3)
    J=min(int(n*base[-2]*.55),J,cap)
    shape=[7]*(p-2)+[0]
    t=np.log(base)
    fun=lambda v: grad(np.exp(v))
    Hess=np.array([(fun(t+d)-fun(t-d)) for d in np.eye(len(t))*1e-6])*n/.000002
    d,v=np.linalg.eigh(Hess)
    scale=v/np.sqrt(np.maximum(.1,abs(d)))
    def propose(vec):
        rows=base*np.exp(scale@vec[:len(base)])
        width=np.array(ww[:-1])*np.exp(.3*vec[len(base):-2])
        r=(rows[-1]*n+.05)*np.exp(vec[-2]*.5/np.sqrt(alpha))
        e=nu*np.exp(.4*vec[-1])
        return rows,[*width,0],(J,r,e)
    def f(vec):
        rows,w,ds=propose(vec)
        try:
            v=score(n,n,rows,w,r=48,shape=shape,discrete=ds)
            return (float(v.upper())-2.8)*n**(1/3)
        except AssertionError:return 1e4+sum(vec*vec)
    res=minimize(f,np.zeros(3*p-1),method="BFGS",options={"eps":1e-4,"gtol":1.e-3,"maxiter":40})
    np.set_printoptions(precision=12)
    rows,w,ds=propose(res.x)
    print("search",n,p,res.success,res.nfev,res.message,res.fun/n**(1/3)+2.8,flush=True)
    print("vector",res.x,"rows",list(map(float,rows)),"w",list(map(float,w)),"ds",ds,flush=True)
    return rows,w,ds
