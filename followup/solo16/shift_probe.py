"""Numerical exploration of a translated lattice. See endpoint-plan.md."""
from even_probe import lag
import numpy as np
from scipy.optimize import linprog
import sys
class Shift:
 def __init__(self,d=39,s=4,g=16./3,a=16./3,n=2100,N=2200):
    self.d,self.s,self.g,self.a=d,s,g,a
    self.n,self.N=n,N
    self.sig=(-1.)**np.arange(d+1)
    self.limit=4*d+115
 def f(self,r):
    r=self.s*np.atleast_1d(r)
    return 2*lag(16,self.d,r)*np.exp(-.5*r)[:,None]
 def grid(self,j):
    d,s=self.d,self.s
    b=np.sqrt(self.limit)
    u=np.sqrt(np.geomspace(self.limit,3500,40))
    n=np.r_[np.linspace(0,b,d*j),u]
    out=[]
    for i,r in enumerate([self.g,.5*(4+self.g)-self.a/4]):
        y=np.r_[np.linspace(np.sqrt(r*s),b,d*j),u]
        out.extend([np.c_[y,0*y+i],np.c_[-n,0*n+i+2]])
    return np.vstack(out)
 def ray(self,X):
    d=self.d
    a,i=X.T
    F=lag(16,d,a**2)
    F/=abs(F).max(axis=1)[:,None]
    F[i>=2]*=-self.sig
    A=np.zeros((len(a),2*d+3))
    A[i!=1,:d+1]=F[i!=1]
    A[i!=0,d+1:2*d+2]=F[i!=0]*np.where(i[i!=0,None]==3,-1,1)
    return A
 def solve(self,deg=7,show=False):
    d=self.d;n=d+1
    sig=self.sig*(2*np.pi/self.s)**8/16
    X=self.grid(deg)
    O=np.r_[np.ones(n)-sig,self.f(self.a/4)[0]-sig,-1.]
    O=np.vstack([O,O])
    O[:,:n]+=np.array([self.n,self.N])[:,None]*self.f(4)[0]
    A=np.r_[np.zeros(n),self.f(4-self.a/4)[0],0.]
    Z0=self.grid(50)
    mat=self.ray(Z0)
    cuts=Z0[:,1]
    for k in range(18):
        M=np.vstack([self.ray(X),O])
        r=linprog(np.r_[np.zeros(2*n),1.],A_ub=M,b_ub=np.r_[np.full(len(X),-1e-8),0.,0.],A_eq=[A],b_eq=[-1.],bounds=(None,None),method='highs-ipm',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        if not r.success:
            print(self.g,'fail',r.message)
            return
        z=r.x
        y=mat@z
        peaks=np.nonzero((y[1:-1]>=y[2:])&(y[1:-1]>=y[:-2])&(cuts[:-2]==cuts[2:]))[0]+1
        if show: print('iteration',k,r.fun,y.max(),flush=True)
        a=Z0[peaks].copy()
        step=abs(Z0[peaks,0]-Z0[peaks-1,0])
        def val(A):
            q=self.ray(A)
            return (q@z)/np.linalg.norm(q,axis=1)
        for it in range(5):
            H=np.tile(a,(3,1))
            H[:,0]+=np.r_[-step,step*0,step]
            l,m,h=val(H).reshape((3,len(a)))
            a[:,0]+=step*np.clip(.5*(l-h)/np.minimum(l+h-2*m,-1e-66),-1,1)
            step*=.13
        e=val(a)
        if e.max()<=0:break
        X=np.vstack([X,a[e>=-1.e-8]])
    y=np.array([0.,1.,self.a/4,2.,4-self.a/4,3.33333,4.,5.,self.g,6.,8.])
    print('result',self.d,self.s,round(self.a,4),self.n,self.N,round(r.fun,6),np.round((self.f(y)@z[:n])[[6,8,9]],5),np.round((self.f(y)@z[n:2*n])[[2,4,5,6]],5),flush=True)
    return z
if __name__=="__main__":
    d=int(sys.argv[1]);s=float(sys.argv[2])
    for n,N in [(2100,2200),(2150,2150),(2160,2160),(2120,2120),(2180,2180)]:
        Shift(d,s,n=n,N=N).solve()
