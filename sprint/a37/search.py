"""Optional spectral root search, inspired by Astra 42's optpoly.py.

This search uses floating point and is not part of the proof.
Round the printed weights to nine decimal places and enforce the
vanishing derivative at half exactly, as in model.py.
"""
"""Exploratory radial contour and spectral weight optimization."""
import numpy as np
from scipy.optimize import linprog

def targets(z,D=2.06,rf=.45):
 s=.25*(D-1)
 C=s*(1/(1-z)).real
 g=(1+np.hypot(D,1)-D)/4
 h=C+g; k=h+g
 w=np.log(1/(4*np.abs(z)*np.abs(1-z)))
 results=[w+np.log(k/h)+.013-rf*h*h/k]
 for end,delta in [(.4,.1003),(.52,.03553),(.65,.00898),(.75,.00241),(100,.00036)]:
  j=np.minimum(1,k*end)
  results.append(w-np.log(h)+delta+1+np.log(j)-j)
 return np.max(results,axis=0)


def solve(D=2.076,r=.95,center=-.21):
 a=np.array([.37,.39,.42,.43,.44,.45,.46]+list(np.repeat([.7,.73,.75,.77,.79],10))+[1.,1.05,1.2,1.3,1.5])
 b=np.array([.08,.08,.08,.08,.08,.08,.08]+list(np.tile(np.arange(1,11)*.05,5))+[.5,.4,.7,.66,.8])
 def q(z):
  t=np.asarray(z).reshape(-1,1)
  return ((t-a)**2+b*b)/((.5-a)**2+b*b)
 def f(z):return np.log(np.maximum(1e-14,np.abs(q(z))))
 def g(z):
  t=np.asarray(z).reshape(-1,1)
  return 2*(t-a)/((t-a)**2+b*b)
 def h(z):
  t=np.asarray(z).reshape(-1,1)
  return 2/((t-a)**2+b*b)-g(z)**2
 R=np.concatenate([np.linspace(.025,1.6,72),np.geomspace(1.7,30,7)])
 theta=np.concatenate([np.linspace(.005,1.2,28),np.linspace(1.3,np.pi,5)])
 r1,u=np.meshgrid(R,np.exp(1j*theta))
 r1,u=r1.ravel(),u.ravel()
 A=(f(r1*u)-f(r1))/(1-u.real[:,None])+r1[:,None]*g(r1)
 A=np.vstack([A,R[:,None]*g(R),-R[:,None]**2*h(R)])
 B=np.full(len(A),.94)
 w=.5*np.exp(1j*np.linspace(.01,np.pi,40))
 j=-np.log(.5/np.abs(1-w))-.45*(.5*(D-1)-(.25*(D-1)/(1-w)).real)
 R=np.linspace(0,1.5,102)
 A=np.vstack([A,f(w),np.full((1,len(a)),2),-f(R),-h(.5)])
 B=np.concatenate([B,j*.95,[.95],-.001*(R-.5)**2,[-.002]])
 theta=np.concatenate([np.linspace(0,.8,360),np.linspace(.81,np.pi,50)])
 z=r*np.exp(1j*theta)+center
 Z=f(z)
 t=-targets(z,D,.45)
 AA=np.block([[Z,-np.ones((len(Z),1))],[A,np.zeros((len(A),1))]])
 BB=np.concatenate([t,B])
 C=np.zeros(len(a)+1);C[-1]=1.
 res=linprog(C,A_ub=AA,b_ub=BB,A_eq=np.block([[g(.5),np.zeros((1,1))]]),b_eq=[0],bounds=[(0,None)]*len(a)+[(None,None)],method='highs',options={'threads':1})
 if not res.success:print(res.message);return
 v=res.x[:-1]
 I=np.where(v>1e-7)[0]
 print('score',res.fun,'degree',2*sum(v),'roots',len(I),'circle',r,center,flush=True)
 for j in I: print('%9.5f %9.5f %14.9f'%(a[j],b[j],v[j]))
 return res.fun

if __name__=='__main__':
    solve()
