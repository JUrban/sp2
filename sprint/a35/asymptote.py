"""Numerical asymptotic stationary points of OAI ch 2, eqs. (82)-(84)."""
import numpy as np
from scipy.optimize import minimize
def value(x,verbose=False):
 z=np.exp(x)
 if not np.all(z[1:]<z[:-1]): return 100
 a=z[::2]; b=z[1::2]
 q=a*(1+a); p=b*(1+b)
 w=np.prod(q[:,None]-p[None,:],axis=1)/np.prod(q[:,None]-q[None,:]+np.eye(len(a)),axis=1)
 gam=w*np.sqrt(q)/(1+2*a)
 s=2*gam.sum()
 H=(1+z)*np.log1p(z)-z*x
 f=H[::2].sum()-H[1::2].sum()+.5*np.log((1-s)*.5)
 if verbose: print("lengths",z,"eigenvalue",s,"edges",gam,"decay rate",-f/np.log(2),"slopes",np.log1p(1/a)/np.log1p(1/a[0]))
 return f
if __name__=="__main__":
 x=[.18749,.02078,.00154]
 for n in range(2,6):
  if n>2: x+= [x[-1]*0.03,x[-1]*0.001]
  r=minimize(value,np.log(x),method="Nelder-Mead",options=dict(xatol=1e-8,maxiter=3000))
  value(r.x,True)
  x=list(np.exp(r.x))

def branch(a=0.2,r=2,m=0,last=True,verbose=False):
 """Optimize r ambient rows at fixed a. r=3 with last=False fixes h=0."""
 if m and r!=3: raise ValueError("fixed m requires r=3")
 def full(y):
  x=np.r_[np.log(a),y]
  if m: x=np.r_[x[:3],np.log(m),x[3:]]
  if not last: x=np.r_[x,-250.]
  return x
 x=[.0208*(a/.1875)**1.92,.00154*(a/.1875)**3.65]
 if r==3:
  if not m:x.append(.0012*(a/.3)**5.8)
  if last:x.append(.00009*(a/.3)**6.4)
 if not last and r==2:x.pop()
 f=lambda y:value(full(y))
 result=minimize(f,np.log(x),method="Nelder-Mead",options=dict(xatol=2e-6,maxiter=3000))
 rate=value(full(result.x),verbose)
 return np.exp(full(result.x)),-rate/np.log(2)
