import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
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
def rootbank(r,d,step=.04):
 x,y=np.meshgrid(np.arange(-.5,1.5,step),np.arange(.035,.9,step))
 z=np.concatenate([(x+1j*y).flatten(),d+r*np.exp(1j*np.linspace(.045,1.1,45))])
 return z.real,z.imag
def evaluate(x,y,r,d,D=2.06,rf=.45):
 def q(z):
  a=np.asarray(z).reshape(-1,1)
  return (a-x)**2+y*y
 def f(z):return np.log(np.maximum(1e-14,np.abs(q(z)/q(.5))))
 def g(z):return 2*(np.asarray(z).reshape(-1,1)-x)/q(z)
 def h(z):return 2/q(z)-g(z)**2
 z=d+r*np.exp(1j*np.concatenate([np.linspace(0,1.2,110),np.linspace(1.21,np.pi,15)]))
 Z=f(z)
 b=-targets(z,D,rf)
 R=np.concatenate([np.linspace(0,1.3,100),np.geomspace(1.4,10,6)])
 c=-f(R)
 l=np.full(R.size,-1e-6)
 R=np.concatenate([np.linspace(.025,1.6,35),np.geomspace(1.7,30,8)])
 theta=np.concatenate([np.linspace(.005,1.2,18),np.linspace(1.3,np.pi,6)])
 r1,u=np.meshgrid(R,np.exp(1j*theta))
 r1,u=r1.ravel(),u.ravel()
 A=(f(r1*u)-f(r1))/(1-u.real[:,None])+r1[:,None]*g(r1)
 A=np.vstack([A,R[:,None]*g(R),-R[:,None]**2*h(R)])
 B=np.full(len(A),.94)
 w=.5*np.exp(1j*np.linspace(.01,np.pi,40))
 j=-np.log(.5/np.abs(1-w))-.45*(.5*(D-1)-(.25*(D-1)/(1-w)).real)
 A=np.vstack([A,c,f(w),np.full((1,len(x)),2.)])
 B=np.concatenate([B,l,j*.95,[.94]])
 AA=np.block([[Z,-np.ones((len(Z),1))],[A,np.zeros((len(A),1))]])
 BB=np.concatenate([b,B])
 C=np.zeros(len(x)+1);C[-1]=1.
 res=linprog(C,A_ub=AA,b_ub=BB,A_eq=np.block([[g(.5),np.zeros((1,1))]]),b_eq=[0],bounds=[(0,None)]*len(x)+[(None,None)],method='highs',options={'threads':1})
 if not res.success:print(res.message);return
 v=res.x[:-1]
 I=np.where(v>1e-7)[0]
 print('score',res.fun,'degree',2*sum(v),'roots',len(I))
 for i in I:print('%9.5f %9.5f %9.5f'%(x[i],y[i],v[i]))
if __name__=='__main__':
 import sys
 D,r,d=map(float,sys.argv[1:])
 evaluate(*rootbank(r,d,.05),r,d,D)
