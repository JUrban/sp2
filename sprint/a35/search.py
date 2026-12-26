"""Numerical active set exploration. Verify any resulting bounds separately."""
import numpy as np
from scipy.special import gammaln
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
from math import *
from time import perf_counter as clock
import asymptote

def logdim(n,*coords):
 d=0.
 for a,i in enumerate(coords):
  q=n-2*a-2
  d=d+np.log1p(2*i/q)+gammaln(i+q)-gammaln(i+1)-gammaln(q)
  for b in range(a+1,len(coords)):
   j=coords[b]
   d=d+np.log1p(-j/(i+b-a))+np.log1p(j/(i+n-2-a-b))
 return d

def matrix(n,k,m,coords):
 i,j,h=coords
 def index(i,j,h):return i+n*(j+n*h)
 code=index(i,j,h)
 assert np.all(code[:-1]<code[1:]) and i.max()<n
 I=[];J=[];W=[]
 for a in range(3):
  nex=code+n**a
  dst=np.minimum(np.searchsorted(code,nex),len(code)-1)
  src,=np.nonzero(code[dst]==nex)
  if not len(src): continue
  dst=dst[src]
  x=n+2.*coords[a,src]-2-2*a
  R=n-6
  w=np.sqrt((x+R)*(x+2-R)/(4*x*(x+2)))
  for b,y in enumerate((n-3+2*k,n-5+2*m)):
   w=w*(x+1-y)*(x+1+y)
  for b in range(3):
   if a!=b:
    y=n+2.*coords[b,src]-2-2*b
    w=w/np.sqrt((x-y)*(x+y)*(x+2-y)*(x+2+y))
  assert np.all(np.abs(w)<.5)
  I.append(src);J.append(dst);W.append(np.abs(w))
 A=coo_matrix((np.concatenate(W),(np.concatenate(I),np.concatenate(J))),shape=(len(i),)*2).tocsr()
 return A+A.T

def graph(n,k,m,L,J,H=0,width=None,depth=None,Hmax=None):
 center=logdim(n,L,J,H)
 if width is None:width=round(max(7,sqrt(3*J)))
 if depth is None:depth=round(4.5*(n*L*.00012)**(1/3))
 if Hmax is None:Hmax=min(m,round(3*H+2)) if H else 0
 h,j=np.indices((Hmax+1,min(k,J+width)-max(m,J-width)+1)).reshape(2,-1)
 j+=max(m,J-width)
 i=L+0.*j
 for t in range(3):
  i+=(center-logdim(n,i,j,h))/np.log1p(n/i)
 i=np.floor(i+1e-6).astype(int)
 lo=np.maximum(k,i-depth+1)
 cnt=i-lo+1
 assert min(cnt)>0
 offset=np.arange(cnt.sum())-np.repeat(cnt.cumsum()-cnt,cnt)
 i,j,h=(np.repeat(v,cnt) for v in (lo,j,h))
 i+=offset
 coords=np.array([i,j,h])
 d=logdim(n,*coords)-logdim(n-1,k,m)
 return matrix(n,k,m,coords),d,coords

def score(n,A,d,s,v):
 D=d.max()
 b=np.exp(.5*(d-D))
 Q=v@(A@v-s*v)
 if Q<=0:return np.inf
 return log(1-s)+D+2*log(b@v)-log(Q)+(n/2)*log((1-s)/2)-log1p(-max(0,2*s-1)**n)
def perron(A):
 lam,v=eigsh(A, k=1,which="LA",v0=np.ones(A.shape[0]),tol=1e-10)
 return lam[0],np.abs(v[:,0])

def solve(n,A,d,s,debug=False):
 C=A-s*eye(len(d))
 b=np.exp(.5*(d-d.max()))
 F=b>=0
 for it in range(50):
  sel=np.where(F)[0]
  r=spsolve(C[sel,:][:,sel].tocsc(),b[sel])
  if debug: print(it,len(r),np.min(r),np.max(r),np.dot(r,b[sel]),np.sum(r<0))
  if not np.any(r>0) or not np.isfinite(r.max()):return None
  if np.any(r<=0):
   F[sel[r<=0]]=False
   continue
  v=np.zeros(len(d));v[sel]=r
  missing=(~F)&(C@v>b*1.00001)
  if not missing.any():return v
  F|=missing
 return None

def evalpars(n,k,m,L,J,H=0,t=3.8,debug=False,**kw):
 start=clock()
 A,d,coords=graph(n,k,m,L,J,H,**kw)
 lam,v=perron(A)
 s=lam-t*(1-lam)/n
 old=score(n,A,d,lam-2*(1-lam)/n,v)
 if debug:print("perron",len(d),lam,s,old,clock()-start)
 z=solve(n,A,d,s,debug)
 if z is None:return np.inf,None
 f=score(n,A,d,s,z)
 rms=z*z/(z@z)
 means=coords@rms
 dev=np.sqrt((coords**2)@rms-means**2)
 if debug:print("solve",f,clock()-start,means,dev)
 return f,dict(n=n,k=k,m=m,s=s,coords=coords[:,z>0],z=z[z>0],means=means,dev=dev)
if __name__=="__main__":
 import sys
 n=int(sys.argv[1])
 for a in [.135,.16,.18,.2,.22,.24,.26]:
  for r in [2,3]:
   q,b=asymptote.branch(a,r,last=r==2)
   L,k,J,m,H=(list((q*n).round().astype(int))+[0,0])[:5]
   L+=round(1.5*(n*.25)**(1/3))
   start=clock()
   f,w=evalpars(n,k,m,L,J,width=max(12,round(sqrt(J)*2.5)),depth=round(n**(1/3)*4.2))
   print(n,a,r,L,k,J,m,round(f+.6041957587*log(2)*n,5),round(clock()-start,2),"" if w is None else [x.round(2) for x in [w['means'],w['dev']]],flush=True)
