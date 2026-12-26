"""Find a small Laguerre certificate for the contact lower bound at density 1/16.

Search only. The independent proof check uses integers and rational arithmetic.
"""
from even_probe import lag
from scipy.optimize import linprog
import numpy as np
from even_check import polynomials,positive_ray,evaluate
from fractions import Fraction as Q
from math import comb,factorial
import json
from pathlib import Path

def search(d,s=3,tail=8,margin=1.e-6,show=False,n=16):
    t=s/(2*np.pi)
    limit=4*d+115
    sig=(-1.)**np.arange(d+1)
    def mat(x):
        A=lag(n,d,abs(x))
        A[x<=0]*=-sig
        sc=abs(A).max(axis=1)
        return A/sc[:,None]
    def grid(points):
        b=np.geomspace(limit,3800,67)
        pos=np.r_[s*np.arange(6,tail,2),np.linspace(np.sqrt(tail*s),np.sqrt(limit),d*points)**2,b]
        neg=-np.r_[np.linspace(0,np.sqrt(limit),d*points)**2,b]
        return np.r_[pos,neg]
    X=grid(6)
    E=np.ones(d+1)-sig/(16*t**(n/2))
    peak=lag(n,d,s*np.array([4.]))*np.exp(-2*s)
    roots=np.r_[np.linspace(0,np.sqrt(limit),d*36),
                -np.linspace(np.sqrt(tail*s),np.sqrt(limit),d*36)]
    def at(y):
        return mat(-y*abs(y))
    A=at(roots)
    for it in range(16):
        sol=linprog(E,A_ub=mat(X),b_ub=np.full(len(X),-margin),A_eq=peak,b_eq=[1.],bounds=(None,None),method='highs-ipm',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        if not sol.success:raise ValueError(sol.message)
        z=sol.x
        y=A@z
        peaks=np.nonzero((y[1:-1]>=y[:-2])&(y[1:-1]>=y[2:])&(roots[:-2]*roots[2:]>0))[0]+1
        if not len(peaks):break
        x=roots[peaks].copy()
        step=abs(roots[peaks+1]-roots[peaks])
        for j in range(5):
            H=at(np.r_[x-step,x,x+step]).reshape((3,len(x),d+1))
            lo,mid,hi=(H@z)/np.linalg.norm(H,axis=2)
            x+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*mid,-1e-60),-1.,1.)
            step*=.13
        a=-x*abs(x)
        err=mat(a)@z
        if show:print(it,-sol.fun,err.max(),flush=True)
        if err.max() < -margin*.1:break
        X=np.r_[X,a[err>=-margin*.45]]
    return -sol.fun,z

def assess(v,s,tail):
    d=len(v)-1
    p,h=polynomials(v)
    assert h[0]>0 and evaluate(p,4*s)>0
    assert all(evaluate(p,s*m)<=0 for m in range(6,tail,2))
    q=[-sum(comb(j,i)*p[j]*(tail*s)**(j-i) for j in range(i,d+1)) for i in range(d+1)]
    a,b=positive_ray(h),positive_ray(q)
    pi0=Q(3141592653589793,10**15)
    bound=(h[0]*(2*pi0/s)**8/16-p[0])*sum(Q((2*s)**i,factorial(i)) for i in range(54))/evaluate(p,4*s)
    return bound,a,b

def run(d=49,s=3,tail=8,margin=1.e-6):
    val,z=search(d,s,tail,margin)
    for k in range(-10,90):
        v=[round(a*2.**k) for a in z]
        try:bound,a,b=assess(v,s,tail)
        except (ArithmeticError,AssertionError):continue
        if float(bound)<val-.01:continue
        print('degree',d,'scale',s,'tail',tail,'power',k,'peak',max(map(abs,v)),'LP',val,'check',float(bound),a,b,flush=True)
        return dict(z=v,s=s,tail=tail)
    raise RuntimeError('rounding')

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--degree',type=int,default=49)
    p.add_argument('--scale',type=int,default=3)
    p.add_argument('--tail',type=int,default=8)
    p.add_argument('--margin',type=float,default=1.e-6)
    w=p.parse_args()
    data=run(w.degree,w.scale,w.tail,w.margin)
    w.out.write_text(json.dumps(data)+'\n')
