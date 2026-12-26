"""Find mixed shell kernels by scaled linear programming and separation."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'bounds'))
from inputs import data, codes, ref
from nested_counts_37_20261225.search import floats
from compact_profiles_20261212.search import geg
from scipy.optimize import linprog
from fractions import Fraction as F
import numpy as np
import time, json
from flint import fmpq as Q, ctx
from scipy.ndimage import maximum_filter1d

def maxima(n,c,hi):
    """Polish the local maxima on the angular interval."""
    x=np.linspace(-1,hi,3501)
    def val(t):
        return geg(n,len(c)-1,t)@c
    y=val(x)
    w=x[y==maximum_filter1d(y,3)]
    dx=(x[1]-x[0])
    for _ in range(6):
        a,b,d=val(np.array([w-dx,w,w+dx]))
        u=np.minimum(a+d-2*b,-1e-24)
        w=np.clip(w+dx*np.clip(0.5*(a-d)/u,-1.,1.),-1,hi)
        dx*=0.13
    w=np.r_[-1,w,hi]
    return w, val(w)

def triangles(n,c,X,Y,j,grid=50,m=.025):
    """Homogeneous inequalities in the L and D coefficients."""
    b=X[j]
    R=X[-1]
    d=len(c)-1
    def phi(v): return np.interp(v-1,X,Y)
    def G(x): return geg(n,d,x)
    t=np.linspace(0,1,grid)
    y=np.unique(np.r_[R*t, X, (R-b)*t, b+(R-b)*t, b-(R-b)*t, R*(1-t*t)])
    y=y[(y>=0)&(y<=R)]
    i,h=np.triu_indices(len(y))
    U=1+y[i]; W=1+y[h]
    rows=[]; rhs=[]
    def add(A,B,v):
        rows.append(np.c_[A,B])
        rhs.append(v*np.ones(len(A)))
    for case in (1,2):
        T=np.maximum(1,(1+b)/(W if case==1 else U))
        take=(T*W<1+R+1e-8)&((T*U if case==1 else T)<1+b+1e-8)
        u,w,v=U[take],W[take],T[take]
        A=G((u+1-w)/(2*np.sqrt(u)))*(1-m)
        B=G((w+1-u)/(2*np.sqrt(w)))*np.exp(phi(v*u)-phi(v*w))[:,None]
        C=G((w+u-1)/(2*np.sqrt(u*w)))*np.exp(phi(v)-phi(v*w))[:,None]
        if case==1:
            for z in [B,B+C]:
                add(z,z*0,-A@c-1e-7)
        else:
            add(A+B,C,-1e-7)
            add(A+B,C*0,-1e-7)
    return np.concatenate(rows),np.concatenate(rhs)

def fit(n,j,c0,X,Y,extra=2,m=.025,grid=38,debug=False):
    d=len(c0)-1+extra; c=np.pad(c0,(0,extra)); b=X[j]; R=X[-1]
    hi=1-0.5*(1+b)/(1+R)
    sc=np.where(c>0,c,np.maximum.accumulate(c))
    ids=np.r_[np.flatnonzero(c>0),np.arange(d+1)+d+1]
    scale=np.r_[sc,sc][ids]
    N=len(ids)
    def rows(A):
        return A[:,ids]*scale
    eye=np.eye(d+1)
    obj= (np.r_[-eye[0],np.full(d+1, 0.5*np.exp(-Y[j])/c.sum())])[ids]*scale
    A,rhs=triangles(n,c,X,Y,j,grid,m)
    A=rows(A)
    norm=np.maximum.reduce([np.max(abs(A),axis=1),abs(rhs),np.ones(len(A))])
    A/=norm[:,None]; rhs/=norm
    bounds=[(-80,80)]*(N-d-1)+[(0,10000)]*(d+1)
    AA=[]; bb=[]
    def add(a,b):
        aa=rows(a)
        bb0=np.broadcast_to(b,(len(a),))
        den=np.maximum.reduce([np.max(abs(aa),axis=1),abs(bb0),np.ones(len(aa))])
        AA.append(aa/den[:,None])
        bb.append(bb0/den)
    def psd(t,i):
        add(np.c_[2*t[:,None]*eye[i],-eye[i]],c[i]*t*t*0.999)
    for t in np.r_[0, np.geomspace(.05,80,40)]:
        for u in (-t,t):
            psd(np.full(d+1,u),np.arange(d+1))
    eps=2e-5
    def neg(x,which):
        G=geg(n,d,x)
        add(np.c_[G*(1-which),G*which],-eps)
    for k,H in enumerate([.5,hi]):
        neg(np.linspace(-1,H,401),k)
    active=np.unique(np.linspace(0,len(A)-1,250,dtype=int))
    for it in range(30):
        res=linprog(obj,A_ub=np.vstack([*AA,A[active]]),b_ub=np.concatenate([*bb,rhs[active]]),
                    bounds=bounds,method="highs-ds",options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
        if not res.success: raise ValueError(res.message)
        z=np.zeros(2*d+2); z[ids]=res.x*scale
        l,v=np.split(z,2)
        err=A@res.x-rhs
        pending=False
        if err.max()>2e-10:
            pending=True
            ix=np.flatnonzero(err>1e-10)
            take=ix[np.argsort(err[ix])[-80:]]
            active=np.unique(np.r_[active,take])
        mask=np.flatnonzero((l*l>c*v*.9997)&(c>0))
        if len(mask):
            pending=True
            psd(l[mask]/c[mask],mask)
        for k,(coeff,H) in enumerate([(l,.5),(v,hi)]):
            x,y=maxima(n,coeff,H)
            if np.max(y)>-eps*.2:
                pending=True
                neg(x[y>-eps*.5],k)
        if debug: print(it, len(active), round(l[0],6), round(sum(v)/sum(c),6), np.max(y),err.max(),len(mask),flush=True)
        if not pending:
            return l,v
    raise ValueError("unresolved angular constraints")

def model(n,j,**kwargs):
    k,old,row=data(n)
    X,Y,c=map(floats,[k['knots'],k['phi'],k['gegenbauer']])
    l,v=fit(n,j,c,X,Y,**kwargs)
    return dict(split=j,between=[str(F(i)) for i in l],long=[str(F(i)) for i in v])

def check(n,r):
    k,_,_=data(n)
    X,Y,c=[list(map(Q,k[s])) for s in ('knots','phi','gegenbauer')]
    ctx.prec=192
    P=ref.base.angular(n,c)
    return ref.independent(n,c,P,X,Y,r['split'],r)[0]

if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for j in (30,32):
            t=time.time()
            try:
                r=model(n,j)
                k,_,_=data(n)
                print(n,j,'l0',float(F(r['between'][0])),'b',sum(floats(r['long']))/sum(floats(k['gegenbauer'])),'sec',time.time()-t,flush=True)
                print(n,j,'boxes',check(n,r),'sec',time.time()-t,flush=True)
            except Exception as e: print(n,j,repr(e),flush=True)
