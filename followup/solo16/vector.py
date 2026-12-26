"""Numerical pilot of vector-valued shifts in the zeroth projected block."""
import numpy as np
import cvxpy as cp
from flint import fmpq_mat
from check_mid import HERE,Q,dyad,number,approx,gegen,cap_data,source
from pricing import load
from midpoint import cheb
import json
from pathlib import Path
import argparse

class Vector:
    def __init__(self,row):
        self.row=row
        self.ref=r=row if 'cap' in row else source()['weighted'][row['source']]
        cap=r['cap']
        self.k=r['power']
        self.scale=z=Q(row['scale'])
        lam=Q(r['self_shift'])
        self.lam=approx(lam)
        self.a=a=list(map(Q,row['a']))
        p,f,c,t,N,A=cap_data(cap,self.k,lam,z,a)
        self.p=cheb(p)
        self.f=cheb(f)
        self.diag=cheb(cap_data(cap,self.k,Q(0),z,a)[1])
        self.c,self.t,self.N,self.A=map(approx,(c,t,N,A))
        self.Y=Y=gegen(16,cap['d_bv'])
        self.G=G=fmpq_mat([[z*number(v) for v in rr] for rr in cap['G'][0]['entries']])
        u=np.cos(np.linspace(0,np.pi,len(Y)))
        self.pts=x=np.r_[1.,-1.+.5*(1+u)*(1+self.c)]
        S=fmpq_mat([[g(dyad(y)) for g in Y] for y in x])
        self.S=S
        K=(S*G)*S.transpose()
        self.K=K
        vals,Z=np.linalg.eigh(np.array([[approx(v) for v in rr] for rr in K.tolist()]))
        keep=vals>1e-9
        self.vals=vals[keep]
        self.L=Z[:,keep]/np.sqrt(self.vals)
        self.orig=Z[0,keep]*np.sqrt(self.vals)
        self.v=Z[1:,keep]*np.sqrt(self.vals)
        self.H=np.polynomial.chebyshev.chebfit(u,self.v,len(Y)-1)
        self.R=approx(K[0,0])
    def basis(self,x):
        return np.polynomial.chebyshev.chebvander((2*x+1-self.c)/(1+self.c),len(self.Y)-1)@self.H
    def cyclic(self,n=24):
        t=self.t+4e-5
        a=np.linspace(1,t,n)
        i,j=np.triu_indices(len(a))
        s,r=a[i],a[j]
        S,R=s**self.k,r**self.k
        def term(x,y):
            return np.c_[self.p(x)-y*self.diag(x),-2*y[:,None]*self.basis(x)]
        X=term((s+r-1)/(2*np.sqrt(s*r)),1-.5/S-.5/R)
        Y=term((1+r-s)/(2*np.sqrt(r)),.5-.5/R)
        Z=term((1+s-r)/(2*np.sqrt(s)),.5-.5/S)
        return (X+S[:,None]*Y+R[:,None]*Z)/(1+S+R)[:,None]
    def trial(self,h=.004,mode='sample'):
        x=np.linspace(-1,self.c,4801)
        theta=(1-(1+h)**-self.k)/2
        old=self.f(x)
        limit=np.maximum(2e-4,self.p(x)/theta+3e-4)
        limit[x>.5]=2e-4
        B=2*self.basis(x)
        z=cp.Variable(len(self.orig))
        constraints=[B@z>=limit-self.diag(x)]
        if mode=='preserve':
            idx=x>=.23
            constraints.append(B[idx]@z>=old[idx]-self.diag(x[idx])-1e-7)
        if mode=='sample':
            cyc=self.cyclic()
            constraints.append(cyc[:,1:]@z<=-cyc[:,0]-6e-7)
        prob=cp.Problem(cp.Minimize(cp.sum_squares(z-self.orig)),constraints)
        prob.solve(solver='CLARABEL',tol_gap_abs=1e-8,tol_feas=1e-9)
        if z.value is None:
            print(self.c,mode,prob.status);return
        gain=self.R*(1-self.lam)**2-prob.value
        print('pilot',mode,self.c,'rank',len(self.orig),'old',round(self.A/self.N,5),'new',round((self.A+gain)/self.N,5),
              'gain',round(gain,3),'self',round(self.orig@z.value/self.R,6),'max coeff',round(max(abs(self.L@z.value)),3),flush=True)
        return z.value
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('paths',nargs='*',type=Path)
    args=p.parse_args()
    for path in args.paths or [HERE/'four.json']:
        for row in load(path)['caps']:
            v=Vector(row)
            for mode in ('preserve','sample','free'):
                v.trial(mode=mode)
