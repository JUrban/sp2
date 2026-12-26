"""Optional numerical search for the radial design, independent of proof replay.

Search uses the limiting d=2 expressions and floating point LP.
Round the selected roots and exponents to twelve decimal places.
Retain only axes and weights checked by the directed proof scripts.
"""
import numpy as np
from scipy.optimize import linprog
from capvals import rows
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options detected')

def grid(a,b):
 x,y=np.meshgrid(a,b)
 return (x+1j*y).ravel()
def capdata():
 caps=[(.3184,.1445),(.325,.1261),(.34,.09493),(.355,.07291),(.37,.05678),(.385,.0447),(.40,.03553),(.415,.02851),(.43,.02310)]
 caps.extend((float(x),float(y)) for x,y,z in rows)
 return list(zip([x for x,y in caps][1:]+[100],[y for x,y in caps]))
def target(D=2.034):
 g=(1+np.hypot(D,1)-D)/4
 H=np.arange(.31,1.56,.0005)
 K=H+g
 cap=[]
 for y,e in capdata():
  j=np.minimum(1,y*K)
  cap.append(e-j+1+np.log(j))
 cap=np.max(cap,axis=0)
 def vals(x):
  first=np.log(K)+.00001-x*H**2/K
  vals=1+np.log(x*H)-x*H-np.maximum(cap,first)
  i=vals.argmax()
  return vals[i],H[i],i
 return g,H,K,cap,vals
def assign(D):
 g,H,K,cap,vals=target(D)
 vec=[(1.5,.53),(.95,.62),(.7,.67),(.5,.688),(.435,.697),(.03+g,.727),(.021+g,.75),(.013+g,.787),(.009+g,.83),(.006+g,.92),(.003+g,1.04),(g,2.38),(.2,6)]
 l=.45
 out=[]
 for beta,h in vec:
  ts=np.linspace(l,h,101)
  goal=min(vals(x)[0]-(beta-g)*x for x in ts)
  out.append((beta,goal,l,h))
  l=h
 return out
def bank0(D,dense=0):
 g=(1+np.hypot(D,1)-D)/4
 A=[]
 for j,(offset,start,end,step) in enumerate([(0,.225,.66,.010),(.009,.17,.48,.015),(.022,.005,.38,.015),(.031,.01,.27,.025)]):
  A.extend(.5+(D-1)/(8*(g+offset-1j*np.arange(start,end,step))))
 A=np.r_[A,grid([.445,.455,.465,.47,.475,.48,.485,.49],np.arange(.025,.25,.02)),grid([.68,.74,.8,.86,.92,1.,1.1,1.25,1.45,1.7,2.1,2.5],[.31,.4,.52,.65,.82,1.,1.3,1.6,2.,2.8,4.])]
 return A

def solve(D=2.033):
 roots=bank0(D)
 a=roots.real
 b=roots.imag
 c=(D-1)/2
 terms=assign(D)
 mesh=[]
 for beta,l,_,_ in terms:
  u=1j*np.r_[np.linspace(0,.75,901 if beta<.35 else 181),np.linspace(.76,1.6,61)]
  mesh.append((u+beta,np.full(u.size,l)))
 w,L=(np.concatenate(x) for x in zip(*mesh))
 z=.5+c/(4*w)
 def f(z):
  t=np.asarray(z).reshape(-1,1)
  return np.log(np.maximum(1e-14,np.abs(((t-a)**2+b*b)/((.5-a)**2+b*b))))
 def g(z):
  t=np.asarray(z).reshape(-1,1)
  return 2*(t-a)/((t-a)**2+b*b)
 def h(z):
  t=np.asarray(z).reshape(-1,1)
  return 2/((t-a)**2+b*b)-g(z)**2
 R=np.r_[np.linspace(.05,1.45,151),np.geomspace(1.47,50,12)]
 theta=np.r_[np.arange(.01,1.1,.025),np.geomspace(1.12,12,24)]
 r1,u=np.meshgrid(R,theta)
 r1,u=r1.ravel(),u.ravel()
 A=(f(r1*(1+1j*u))-f(r1))/(.5*np.log1p(u*u)[:,None])
 A=np.vstack([A,-R[:,None]**2*h(R)])
 B=np.full(len(A),.96)
 B[-len(R):]=.90
 R=np.r_[np.linspace(0.001,1.45,155),np.geomspace(1.6,60,20)]
 A=np.vstack([A,np.array([2*np.ones(len(a))]),-f(R),-h(.5)])
 B=np.r_[B,.92,-.0004*np.minimum((R-.5)**2,1),-.0008]
 Z=f(z)
 t=(np.log(abs(w))+2*np.log(abs(2*z))+L)/2
 AA=np.block([[Z,-np.ones((len(Z),1))],[A,np.zeros((len(A),1))]])
 BB=np.concatenate([t,B])
 C=np.zeros(len(a)+1)
 C[-1]=1.
 eq=np.block([[g(.5),np.zeros((1,1))]])
 I=np.r_[np.arange(0,len(z),31),np.arange(len(z),len(AA)-len(R)-3,39),np.arange(len(AA)-len(R)-3,len(AA))]
 for j in range(40):
  res=linprog(C,A_ub=AA[I],b_ub=BB[I],A_eq=eq,b_eq=[0],bounds=[(0,None)]*len(a)+[(None,None)],method='highs',options={'threads':1})
  if not res.success:raise RuntimeError(res.message)
  err=AA@res.x-BB
  if err.max()<2e-7:break
  args=np.argsort(err)[::-1]
  I=np.unique(np.r_[I,args[err[args]>1e-7][:45]])
 v=res.x[:-1]
 I=np.where(np.abs(v)>1e-7)[0]
 print('score',res.fun,'degree',2*sum(v),'roots',len(I))
 for j in I:
  print('("%.12f","%.12f","%.12f"),'%(a[j],abs(b[j]),v[j]))
if __name__=='__main__':solve()
