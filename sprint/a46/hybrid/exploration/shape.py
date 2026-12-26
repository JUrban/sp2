"""Exploratory radial envelope for clipping around one integral same-label side."""
from arc_explore import *
def mingap(s,D,K=27,verbose=False):
 x=np.r_[tuple(np.linspace(sqrt(h),2*D,K) for h in np.arange(.25,4*D*D+.00001,.25))]
 h=np.repeat(np.arange(.25,4*D*D+.00001,.25),K)
 g=h[None,:]
 h=h[:,None]
 c=np.maximum.reduce([2.5-h-g,h+g-2,np.where(h==g,.5,.25)])
 c[(h==g)&(h==.25)]=10
 y=x[None,:];x=x[:,None]
 ang=lambda x,y,h:np.arccos(np.clip((x*x+y*y-h)/(2*x*y),-1,1))
 b=ang(s,x,h); f=np.arccos(x/(2*D))
 m=ang(x,y,c)
 mask=(f+f.T<m-1e-8)|((x+y)**2<c-1e-8)
 a1=np.maximum.reduce([b-f+np.zeros_like(m), np.maximum(b+m,b.T)-f.T,np.zeros_like(m)])
 a2=np.maximum(b.T-f.T,0)+np.zeros_like(m)
 a2[a2>f-b+1e-8]=pi
 a=np.minimum(a1,a2)
 a[mask]=pi
 p=np.unravel_index(np.argmin(a),a.shape)
 if verbose:
  i,j=p
  print(s,D,a[p]*180/pi, h[i,0],h[j,0], x[i,0],x[j,0], b[i,0],b[j,0])
 return a[p]
if __name__=='__main__':
 for s in [1,1.05,1.1,1.15,1.2]:
  aa=np.arange(0,pi,.0005)
  zz=np.minimum(sqrt(.5),s/2/np.maximum(np.cos(aa),.01))
  for D in np.arange(sqrt(.5),.529,-.001):
   a=mingap(s,D)
   zz[aa>=a]=np.minimum(zz[aa>=a],D)
  cum=np.cumsum(zz**2-1/pi)*.0005
  print(s, np.c_[aa,zz,cum][::400,:])
 for D in [.535,.55,.57,.59,.61,.63,.65,.67,.69,.70]:
  mingap(1,D,verbose=True)
