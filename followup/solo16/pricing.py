"""Numerical LP for fitting and pricing finite-range allowances in dimension 16.
The normalization is the same as sprint/a19/bv3/weighted_fit.py.
No assertions of sign or mathematical validity use this floating point search.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import sys
import math
import highspy
import numpy as np
from dataclasses import dataclass

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/'sprint/a19/bv3'))
from certificate import dyad, number, Q, polynomial
sys.path.insert(0,str(ROOT/'external/alexlegeartis_SpherePackings/research'))
from compact_profiles_20261212.search import lag

def radial(d,x):
    x=np.abs(x)
    keep=x<=1000
    if np.all(keep): return lag(16,d,x)
    ans=np.empty((len(x),d+1))
    ans[keep]=lag(16,d,x[keep])
    b=800/x[~keep]
    a=np.empty((len(b),d+1))
    a[:,0]=1
    a[:,1]=b-100
    for j in range(1,d):
        a[:,j+1]=(((2*j+8)*b-800)*a[:,j]-j*b*b*a[:,j-1])/(j+8)
    ans[~keep]=a*b[:,None]**np.arange(d,-1,-1)
    return ans

def load(name=HERE.parent/'d16/refined.json'):
    return json.loads(Path(name).read_text())

@dataclass
class Column:
    T: float
    M: float
    k: float
    gamma: float
    r: float=1.
    surplus: float=0.
    def eval(self,v):
        q = v**(-self.k)
        return (v < self.T-1e-10)*q*(2*self.r-1+(self.gamma+self.surplus*q)*(1-q))/(self.M*self.r**2)

def parse(row, surplus=False):
    w = row['cap']
    a = 1+sum(map(number,w['a']))
    m = polynomial(w)[1]
    b = m-a-number(w['b']['b00'])
    assert b>=0
    M = Q((m*10**6).ceil(), 10**6)
    u=Q(row['self_shift'])
    return Column(.5/(1-float.fromhex(w['s0_hex'])),float(M),row['power'],
                  float((a+u*(2-u)*b)/M),float(Q(row['tangent'])),float(u*u*b/M) if surplus else 0.)

def columns(w=None, surplus=False):
    if w is None: w=load()
    return [parse(z,surplus) for z in w['weighted']]

class Prices:
    def __init__(self,x,w):
        self.x, self.weights = x,w
    def score(self,col):
        return self.weights@col.eval(self.x)
    def __str__(self):
        return " ".join(f"{t:.9f}*{m:.3f}" for t,m in zip(self.x,self.weights) if m>1.e-3)

def solve(cols,s=18.8,d=121,margin=2e-8, maxv=2.1, points=8501, maxit=34, extra=(), show=False):
    """x>0 indicates a physical-side row, x<=0 a frequency row.
    Scale is chosen before the LP, so dual values need rescaling afterwards.
    """
    ext=len(cols)
    cuts=s*np.unique([1.] + [min(t.T,maxv) for t in cols]+list(extra))
    sign=(-1.)**np.arange(d+1)
    def build(x):
        u=abs(x)
        mat=radial(d,u) if d>145 else lag(16,d,u)
        mat[x<=0]*=-sign
        H=np.zeros((len(x),ext))
        ind=(x>0)&(x<=maxv*s)
        v=x[ind]/s
        H[ind]=np.stack([col.eval(v) for col in cols],axis=-1)*np.exp(.5*x[ind,None])
        C=np.c_[mat,-H]
        norm=np.max(abs(C),axis=1)
        return C/norm[:,None],norm
    limit=4*d+72
    def grid(k):
        end=np.geomspace(limit,6400,65)
        return np.r_[cuts,np.linspace(s,s+4,20*k,endpoint=False),
                     np.linspace(np.sqrt(s+4),np.sqrt(limit),d*k,endpoint=False)**2,end,
                     -np.linspace(0,np.sqrt(limit),d*k,endpoint=False)**2,-end]
    h=highspy.Highs()
    N=d+1+ext
    for k,v in [('output_flag',False),('threads',1),('presolve','off'),('small_matrix_value',1e-12),
                ('dual_feasibility_tolerance',1e-10),('primal_feasibility_tolerance',1e-10),
                ('ipm_optimality_tolerance',1e-11),('solver','ipm'),('run_crossover','off')]:
        h.setOptionValue(k,v)
    h.addVars(N,np.r_[np.full(N-ext,-np.inf),np.zeros(ext)],np.full(N,np.inf))
    h.changeColsCost(N,np.arange(N,dtype=np.int32),np.ones(N))
    h.addRow(1.,1.,N,np.arange(N,dtype=np.int32),np.r_[sign,np.zeros(ext)])
    h.addRow(-np.inf,-margin,1,np.array([d],dtype=np.int32),np.array([-1.]))
    active=np.empty(0)
    def add(pts):
        nonlocal active
        C,_=build(pts)
        m=len(pts)
        h.addRows(m,np.full(m,-np.inf),np.full(m,-margin),m*N,np.arange(0,m*N,N,dtype=np.int32),
                  np.tile(np.arange(N,dtype=np.int32),m),C.ravel())
        h.run()
        if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
            raise ValueError(h.getModelStatus())
        sol=h.getSolution()
        z=np.asarray(sol.col_value)
        keep=np.array(sol.row_value[2:])>=-max(1e-5,margin*100)
        drop=(2+np.flatnonzero(~keep)).astype(np.int32)
        h.deleteRows(len(drop),drop)
        active=np.r_[active,pts][keep]
        shadow=-np.asarray(sol.row_dual[2:])[keep]
        return z, shadow
    grid0=np.unique(np.r_[grid(18),np.linspace(s,s*maxv,points)])
    M=build(grid0)[0]
    z,dual=add(grid(4))
    for it in range(maxit):
        f=M@z
        take=np.flatnonzero((f[1:-1]>f[:-2])&(f[1:-1]>=f[2:]))+1
        take=take[grid0[take-1]*grid0[take+1]>0]
        x=grid0[take].copy()
        step=(grid0[take+1]-grid0[take-1])/2
        for _ in range(4):
            mat=build(np.r_[x-step,x,x+step])[0].reshape(3,len(x),-1)
            p,m,q=(mat@z)/np.linalg.norm(mat,axis=2)
            x+=step*np.where(p+q<2*m,np.clip(.5*(p-q)/np.minimum(p+q-2*m,-1e-50),-1.,1.),0.)
            step*=.1
        pts=np.r_[x,grid0[take],cuts,grid0[[0,-1]]]
        val=build(pts)[0]@z
        if show: print(it,len(active),z.sum(),val.max())
        if val.max()<-margin*.25:break
        z,dual=add(pts[val>=-margin*.55])
    else: raise ValueError("radial fit failed")
    den=z.sum()*(s/8)**8/math.factorial(8)/np.dot(z[:d+1],sign)
    idx=(active>0)&(active<s*maxv)&(dual>1e-12)
    xs=active[idx]; ws=dual[idx]*np.exp(xs/2)/build(xs)[1]
    v,j=np.unique((xs/s).round(11),return_inverse=True)
    return den,z,Prices(v,np.bincount(j,weights=ws))

if __name__=='__main__':
    data=load()
    for surplus in [False, True]:
        cc=columns(data,surplus)
        den,z,mu=solve(cc,s=float(F(data['s0'])))
        print('surplus',surplus,'LP',den,'costs',z[-len(cc):])
        print('dual masses at squared lengths',mu)
        for c in cc: print(c,'price',mu.score(c))
