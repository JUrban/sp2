"""Diagnostic LP for 16D configurations with allowed squared distances 4,6,8,... .
The floating point output makes no sign or density claims."""
import numpy as np
from scipy.optimize import linprog

def lag(n,d,s):
    A=[np.ones(len(s)),1-s/(n/2)]
    for j in range(1,d):
        A.append(((2*j+n/2-s)*A[-1]-j*A[-2])/(j+n/2))
    return np.stack(A,axis=-1)

def run(d=51,t=2**-.5,margin=1e-10,show=False,steps=13,mod=0,res=(),min2=4):
    n=d+1
    sig=(-1.)**np.arange(n)
    limit=4*d+110
    s=2*np.pi*t
    r=2*np.pi/t
    gap=s*min2
    pos=s*np.arange(min2,3600/s,2)
    if not mod:
        neg=-np.r_[np.linspace(0,np.sqrt(limit),d*7)**2,np.geomspace(limit,4800,64)]
    else:
        z=np.arange(0,int(limit*mod/r)+1)
        if len(res): z=z[np.isin(z%mod,res)]
        neg=-np.r_[z*r/mod,np.geomspace(limit,4800,64)]
    x=np.r_[pos,neg]
    def mat(x):
        A=lag(16,d,abs(x))
        A[x<=0]*=-sig
        sc=abs(A).max(axis=1)
        return A/sc[:,None],sc
    if not mod:
        roots=np.linspace(.00001,np.sqrt(limit),d*40)
        AN=mat(-roots**2)[0]
    for i in range(steps):
        A,sc=mat(x)
        sol=linprog(np.full(n,16*t**8),A_ub=A,b_ub=np.full(len(A),-margin),A_eq=sig[None,:],
            b_eq=[1.],bounds=(None,None),method='highs-ipm',options={
                'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        if not sol.success: raise ValueError(sol.message)
        z=sol.x
        w=-sol.ineqlin.marginals/sc*np.exp(np.minimum(300,abs(x)/2))
        if show:
            print('active',[(round(a/(s if a>0 else r),5),round(b,3)) for a,b in zip(x,w)
                      if abs(a)<48 and b>1e-4][:30],flush=True)
        if mod:break
        v=AN@z
        peaks=np.nonzero((v[1:-1]>=v[:-2])&(v[1:-1]>=v[2:]))[0]+1
        if not len(peaks):break
        y=roots[peaks].copy()
        step=roots[1]-roots[0]
        for j in range(5):
            H=mat(-np.r_[y-step,y,y+step]**2)[0].reshape((3,len(y),n))
            lo,mid,hi=(H@z)/np.linalg.norm(H,axis=2)
            y+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*mid,-1e-50),-1.,1.)
            step*=.13
        p=-y**2
        err=mat(p)[0]@z
        if show: print('it',i,sol.fun,err.max(),flush=True)
        if err.max()<-margin*.25:break
        x=np.r_[x,p[err>=-margin*.55]]
    print(d,t,mod,'ratio',sol.fun,'D allowed at least',256/sol.fun**2,flush=True)
    return z,x,w
if __name__=='__main__':
    import json
    from even_check import check
    z,_,_=run(d=57,t=3/(2*np.pi),margin=2e-8,steps=15)
    data={'s':3,'z':[round(a*2**80) for a in z]}
    check(data)
    print(json.dumps(data))
