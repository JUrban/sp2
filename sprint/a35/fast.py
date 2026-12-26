"""Numerical trials using a C++ helper."""
from search import *
from scipy.special import airy
import ctypes as ct
from pathlib import Path
from numpy.ctypeslib import ndpointer
here=Path(__file__).parent
relax=ct.CDLL(str((here/'relax.so').resolve())).relax
i,p,q=ct.c_int,ndpointer(np.int32,1,flags="C_CONTIGUOUS"),ndpointer(np.float64,1,flags="C_CONTIGUOUS")
relax.argtypes=[i,i,p,p,q,p,q,q,i,ct.c_double,ct.c_double,i]
def trial(n,k,m,L,J,H=0,width=None,depth=None,Hmax=None,t=120,g=.004,beta=.92,debug=0):
 start=clock()
 A,d,coords=graph(n,k,m,L,J,H,width,depth,Hmax)
 i,j,h=coords
 if Hmax is None:Hmax=h.max()
 zone=(n*h+j).astype(np.int32)
 b=np.exp(.5*(d-d.max()))
 x=(d.max()-d)/np.log1p(n/L)
 gam=2*sqrt(L*(L+n))/(n+2*L)*(1-k*(k+n)/(L*(L+n)))
 delta=gam*.5/((1-gam)*np.log1p(n/L))
 w=(n*delta)**(1/3)
 p=1+3.*sqrt(J+1)
 gaussian=(j-J)**2/p+0.9*(h-H)**2/sqrt(H+1)
 # interpolate Airy function for speed
 grid=np.arange(-2,depth+90 if depth is not None else x.max()+60,.5)
 shape=np.maximum(0,airy((grid-2)/w-2.3381)[0])
 z=np.exp(-gaussian)*np.interp(x,grid,shape)
 z/=np.linalg.norm(z)
 if debug:print("init",len(d),w,clock()-start,flush=True)
 ok=relax(n,len(d),A.indptr,A.indices,A.data,zone,b,z,t,g,beta,debug)
 if ok!=0:return np.inf,None
 lam=z@(A@z)/(z@z)
 s=lam-2*(1-lam)/n
 f=score(n,A,d,s,z)
 rms=z*z/(z@z)
 means=coords@rms
 dev=np.sqrt((coords**2)@rms-means**2)
 if debug:print("solve",f,clock()-start,means,dev)
 return f,dict(n=n,k=k,m=m,s=s,coords=coords[:,z>0],z=z[z>0],means=means,dev=dev)
if __name__=="__main__":
 for m,h,j,k in [(12,0,219,1930),(25,1,270,2020),(40,3,318,2099)]:
  for hmax in (0,2,6):
   f,w=trial(65536,k,m,14456,j,min(h,hmax),40,180,hmax,t=180,debug=40)
   print(m,hmax,round(f+.6041957587*log(2)*65536,5),flush=True)
