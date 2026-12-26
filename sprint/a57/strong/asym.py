"""Numerical exploration for faster finite convergence."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import *
import numpy as np
from scipy.optimize import minimize_scalar
import mpmath as mp
mp.mp.dps=35

def gam(a,b):
    A=[x*(1+x) for x in a]; B=[x*(1+x) for x in b]
    R=[mp.fprod(x-y for y in B)/mp.fprod(x-y for y in A if y!=x) for x in A]
    return sum(mp.sqrt(x)/(1+2*y)*r for x,y,r in zip(A,a,R))

def explore(p,n):
    row=read_rows()[p]
    a,b,u,F,Z,U=data([R(x) for x in row])
    a,b,u,F=map(lambda z:np.asarray(z,float),(a,b,u,F))
    Z=float(Z)
    U=float(U)
    L=7*(n*(u*u@F)/(2*Z))**(1/3)
    B=sum((p-j-1)*np.log1p(1/x) for j,x in enumerate(b))-sum((p-j-.5)*t for j,t in enumerate(u))
    B+=-(2*p+1)*U+np.log(float(dim_prefactor([R(x) for x in a],R(0),p,True)/dim_prefactor([R(x) for x in b],R(0),p,False)))-.5*np.log(2*np.pi*n)
    B+=1+np.log(n/3.76)
    B+=np.log(16/u[0]/(float(I0)*L**3))
    print("base",p,n,B)
    A=[mp.mpf(t) for t in a];D=[mp.mpf(t) for t in b]
    xi,wi=np.polynomial.legendre.leggauss(32)
    wi*=np.cos(xi*np.pi/2)
    for i in range(1,p):
        def G(z):
            v=list(A)
            v[0]-=z*u[i]/u[0];v[i]+=z
            return gam(v,D)
        q=-float(mp.diff(G,0,2))/(2*Z)*a[i]
        h=F[i]/(2*Z*a[i])
        def val(s,verbose=False):
            c=q*s*s*(1/3-2/np.pi**2)
            k=h*(np.pi/2/s)**2
            m=.5*np.log(a[i]*n)+np.log(s)+2*np.log(wi@np.exp(-xi**2*s*s/4/(1+a[i])))
            if verbose:print(i,"width",s,"curv",q,"kinetic",h,"cost",m,k,c)
            return m+k+c
        res=minimize_scalar(val,bounds=(.1,10),method="bounded")
        B+=val(res.x,True)
    loss=(U+np.log(Z/2)/2+(np.log(2*np.pi)-1)/2)*n
    print("B",B,"loss",loss,"C",2.76003+(B+loss)/n**(1/3))
if __name__=="__main__":
    for p,n in [(3,65536),(3,150000),(3,500000),(4,500000),(4,1000000),(4,3000000),(5,3000000),(5,10000000),(6,100000000)]:
        explore(p,n)
