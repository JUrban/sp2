"""Numerical search for residue.json. Required only to explore new coefficients.

Run with OPENBLAS_NUM_THREADS=1. The proof uses the exported coefficients and
the two separate checkers. Changing a solver or its version can affect output.
"""
import numpy as np
from even_probe import lag
from scipy.optimize import linprog
import time,sys
N=65535
from fractions import Fraction as Q
import residue_check
def original(T):
    t=.06
    A,B,C=map(float,residue_check.weights(Q(3,50),Q(47,1000),2700))
    u=12
    z=4*(T-2)
    first=np.where(z>=0,np.maximum(0,1-z),np.where(z<-1,16.,1-12*z))
    v=(u+1)/2.
    pen=np.where(T<=1+t+1e-10,(B+C*(T-1))/u,0)
    second=np.where(T<2-t-1e-10,v,np.where(T<=2+t+1e-10,1.,0.))-pen
    return np.c_[first,second],np.array([16.,v+A/N/u]),['rank','pairs']

def solve(d=65,s=16,r=2.25,margin=2e-8,steps=16,show=1,model=original,breaks=None):
    start=time.time()
    scale=(s/8)**8/40320
    sig=(-1.)**np.arange(d+1)
    limit=4*d+115
    def rows(t):
        A=lag(16,d,abs(t))
        A[t<=0]*=-sig
        sc=np.max(abs(A),axis=1)
        return A/sc[:,None],sc
    def lp(t):
        return 2*N*np.exp(-s*t[:,None]/2)*lag(16,d,s*t)
    U=np.linspace(1,r,1501)
    if breaks is None:
        t0=np.r_[.06,.25]
        breaks=np.r_[2.,1+t0,1+t0+2.e-10,2+t0+2.e-10,2-t0+2.e-10]
    U=np.unique(np.r_[U,np.linspace(1.50,1.56,1001),breaks])
    U=U[U<=r]
    W,cz,rec=model(U)
    lp1=lp(U)
    L=np.c_[lp1,-W]
    S=np.max(abs(L),axis=1); S=np.maximum(S,1.)
    L=L/S[:,None]
    cost=np.r_[np.ones(d+1),cz]
    eq=np.r_[sig,np.zeros(len(cz))]
    def grid(k=6):
        return np.r_[np.linspace(np.sqrt(r*s),np.sqrt(limit),d*k)**2,np.geomspace(limit,4800,64),
                   -np.linspace(0,np.sqrt(limit),d*k)**2,-np.geomspace(limit,4800,64)]
    X=grid()
    roots=np.r_[np.linspace(0,np.sqrt(limit),d*42),
                -np.linspace(np.sqrt(r*s),np.sqrt(limit),d*42)]
    def at(y):
        return rows(-y*abs(y))[0]
    A=at(roots)
    for it in range(steps):
        H,sc=rows(X)
        R=np.vstack([np.c_[H,np.zeros((len(X),len(cz)))],L])
        sol=linprog(cost,A_ub=R,b_ub=np.full(len(R),-margin),A_eq=eq[None,:],b_eq=[1.],bounds=[(None,None)]*(d+1)+[(0,None)]*len(cz),method='highs-ipm',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        if not sol.success:print(sol.message);return
        z=sol.x[:d+1]; co=sol.x[d+1:]; bud=co@cz
        rootsv=A@z
        peaks=np.nonzero((rootsv[1:-1]>=rootsv[:-2])&(rootsv[1:-1]>=rootsv[2:])&(roots[:-2]*roots[2:]>0))[0]+1
        x=roots[peaks].copy()
        step=abs(roots[peaks+1]-roots[peaks])
        for j in range(5):
            H=at(np.r_[x-step,x,x+step]).reshape((3,len(x),d+1))
            lo,mid,hi=(H@z)/np.linalg.norm(H,axis=2)
            x+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*mid,-1e-60),-1.,1.)
            step*=.13
        a=-x*abs(x)
        err=rows(a)[0]@z
        if show>1:print(it,sol.fun*scale,bud,err.max(),max(abs(z)),time.time()-start,flush=True)
        if err.max() < -margin*.1:break
        if it<steps-1:X=np.r_[X,a[err>=-margin*.45]]
    if show:
        print('degree',d,'scale',s,'tail',r,'bound',sol.fun*scale,'budget',bud,'err',max(err),flush=True)
        dual=-sol.ineqlin.marginals[len(X):]/S*N
        print('cap',[(round(float(U[i]),7),round(float(dual[i]),1)) for i in np.flatnonzero(dual>1.)])
        print('weights',[(rec[i],round(float(co[i]),8)) for i in np.flatnonzero(co>1e-7)])
        dy=-sol.ineqlin.marginals[:len(X)]/sc*.5*np.exp(np.minimum(300.,abs(X)/2))
        print("radii",[(round(float(X[i]/s),7),round(float(dy[i]),2)) for i in np.flatnonzero((X>0)&(X<3.8*s)&(dy>.01))])
    return sol.fun*scale,z,co,rec

if __name__=="__main__":
    import argparse,json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path)
    p.add_argument('--degree',type=int,default=65)
    a=p.parse_args()
    bound,z,co,rec=solve(d=a.degree,show=2)
    data=dict(tau='3/50',a='47/1000',u=12,V=2700,s=16,
        z=np.rint(z*10**14).astype(int).tolist(),
        b=int(round((co[0]+1e-6)*10**14)),c=int(round(co[1]*10**14)))
    upper=residue_check.check(data)
    q=int(upper*10**15)+1
    data['claim']='0.'+str(q).rjust(15,'0')
    a.destination.write_text(json.dumps(data)+chr(10))
