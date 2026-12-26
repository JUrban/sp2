"""Numerical active-set search. Results require independent certification."""
from two import *
from scipy.sparse import eye

def step(A,d,s,v=None,maxit=30,debug=False):
 C=A-s*eye(len(d))
 if v is None:
  F=np.ones(len(d),dtype=bool)
 else:F=v>0
 b=np.exp(.5*(d-d.max()))
 for it in range(maxit):
  sel=np.where(F)[0]
  r=spsolve(C[sel,:][:,sel].tocsc(),b[sel])
  if debug: print(it,len(r),np.min(r),np.max(r),np.dot(r,b[sel]),np.sum(r<0))
  if not np.any(r>0) or not np.isfinite(r.max()):
   return None
  if np.any(r<=0):
   F[sel[r<=0]]=False
   continue
  v=np.zeros(len(d));v[sel]=r
  missing=(~F)&(C@v>b*1.00001)
  if not missing.any():return v
  F|=missing
 return None

def rate(n,k,A,d,s,v):
 if v is None:return np.inf
 b=np.exp(.5*(d-d.max()))
 Q=v@(A@v-s*v)
 if Q<=0:return np.inf
 return log(1-s)+d.max()+2*log(b@v)-log(Q)-dim(n-1,k)+(n/2)*log((1-s)/2)-log1p(-max(0,2*s-1)**n)
def perron(A):
 lam,v=eigsh(A, k=1,which='LA',v0=np.ones(A.shape[0]),tol=1e-12)
 return lam[0],np.abs(v[:,0])
def loadtable():
 with open('sprint/a06/certificates.csv') as f:
  return {int(r['dimension']):log(float(r['upper'].split('E')[0]))+log(10)*int(r['upper'].split('E')[1]) for r in csv.DictReader(f)}
if __name__=='__main__':
 B=loadtable()
 for n,k,L in [(500,4,64),(1000,9,129),(2000,32,320),(3000,48,480),(4096,66,655)]:
  depth=min(12,k)
  slope=3.5
  A,d=graph(n,k,L,depth,slope,60)
  lam,v=perron(A)
  s0=lam-2*(1-lam)/n
  print(n,k,L,'trial',s0,rate(n,k,A,d,s0,v)-B[n],flush=True)
  for t in (2.5,3,3.5,4,4.5,5,5.5,6,7,8,10,12,16,20,25):
   s=lam-t*(1-lam)/n
   z=step(A,d,s)
   if z is None:continue
   print(t,np.count_nonzero(z),round(rate(n,k,A,d,s,z)-B[n],5))
