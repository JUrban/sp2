"""Numerical auxiliary polynomial on pairs of inner neighbors."""
import itertools
from certificate import *
import numpy as np
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog
import sys

def pairpoly(w,s):
    p,N=family(w)
    scale=dyad(float.fromhex(s['scale']))
    a=s['a']
    p=1+scale*p+harmonic_sum(w['dim'],a)
    N=1+scale*N+sum(map(number,a))
    T=1/(2*(1-dyad(float.fromhex(s['s0_hex']))))
    return p,N,T

def optimize(n,p,N,T,L,B,d=16,cap=.3,margin=2e-6):
    t,l,b=map(approx,(T,L,B))
    c=1-.5/t
    degree=p.degree()
    v=np.cos(np.linspace(0,np.pi,degree+1))
    u=(v+1)*(c+1)/2-1
    f=np.array([approx(p(dyad(x))) for x in u])
    P=np.polynomial.Chebyshev.fit(u,f,degree,domain=[-1,c])
    idx=np.arange(d+1)
    co=eval_gegenbauer(idx,(n-2)/2,1.)
    def G(x):
        return eval_gegenbauer(idx,(n-2)/2,np.asarray(x)[...,None])/co
    def X(a,b,r):
        return (a+b-r)/(2*np.sqrt(a*b))
    grid=np.linspace(-1,1-t/(2*l),1201)
    A=list(G(grid))
    y=list(-P(grid)-margin)
    for a,h in [(1,1),(1,l),(l,l)]:
        for r in [1,l,t]:
            x=np.array([X(a,h,r),X(a,r,h),X(h,r,a)])
            # When r is an inner side all three pairs see q.
            A.append(G(x).sum(axis=0) if r<=l else G(x[0]))
            y.append(-P(x).sum()-margin)
            if r==l:
                A.append(G(x[0]))
                y.append(-P(x).sum()-margin)
    obj=np.ones(d+1)
    obj[0]-=b
    A.append(np.r_[2*b-1,-np.ones(d)])
    y.append(cap*approx(N))
    dense=np.linspace(-1,1-t/(2*l),8001)
    GG=G(dense)
    for _ in range(25):
        res=linprog(obj,A_ub=A,b_ub=y,bounds=(0,None),options=dict(threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
        if not res.success:raise ValueError(res.message)
        z=res.x
        w=P(dense)+GG@z
        j=np.where((w[1:-1]>=w[:-2])&(w[1:-1]>=w[2:])&(w[1:-1]>-2*margin))[0]+1
        x=dense[j]+(dense[1]-dense[0])*.5*(w[j-1]-w[j+1])/(w[j-1]+w[j+1]-2*w[j])
        if np.max(G(x)@z+P(x),initial=-1)<-margin*.5: break
        A.extend(G(x))
        y.extend(-P(x)-margin)
    alpha=(2*b*z[0]-z.sum())/approx(N)
    improvement=-res.fun*b/approx(N)
    print(n,round(c,6),'inner',round(1-.5/l,5),'q0',round(z[0],5),'alpha',round(alpha,6),'delta',round(improvement,7),'M',round(approx(N)-improvement,6),flush=True)
    return list(map(dyad,z))

def trial():
    n=int(sys.argv[1]); w=json.loads((HERE/f'certificates/d{n}.json').read_text())
    shells=[pairpoly(w['caps'][s['base']],s) for s in w['shells']]
    k=int(sys.argv[2])
    p,N,T=shells[k]
    for j in range(0,(k%len(shells)),3):
        q,B,L=shells[j]
        coeff=optimize(n,p,N,T,L,B)
        print('q', [round(approx(x),4) for x in coeff],flush=True)

if __name__=='__main__':trial()
