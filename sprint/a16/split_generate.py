"""Optional LP search for integer two-stock certificates."""
from split_check import K, prove
import numpy as np
import json
from scipy.optimize import linprog
from collections import defaultdict
from scipy.sparse import csr_matrix
def model2(t,gs):
 k=28-t
 aa=[(i,j) for i in range(t+1) for j in range(k+1) if i+j==0 or (4*(i+j)>=32 and (i+j)%2==0)]
 bb=[j for j in range(k+1) if t+4*j>=32]
 ar=[]; br=[]; cr=[]; meta=[]
 for p in range(t+1):
  for q in range(k+1):
   if p>t-p or (p*2==t and 2*q>k):continue
   if p==q==0:continue
   a=np.array([K(t,p,i)*K(k,q,j) for i,j in aa])
   c=np.array([K(k,q,j) for j in bb])
   for x,y in [(1,0),(0,1)]+([] if p else [(x,y*s) for x,y in gs for s in [-1,1]]):
    h=1/(np.sqrt(a[0])*max(x,abs(y))**2)
    ar.append(x*x*h*a);br.append(y*y*h*a);cr.append(2*x*y*h*c);meta.append((p,q,x,y,h))
 if t==20:
  a=np.array([255]+[(-1 if j==0 else 0) for i,j in aa[1:]])
  for x,y in [(0,1),(1,0)]:
   ar.append(x*a);br.append(y*a);cr.append(np.zeros(len(bb)));meta.append((-1,0,x,y,1))
 A=-np.c_[ar,br,cr]
 E=np.zeros((3,A.shape[1]))
 E[0,:len(aa)]=1;E[1,len(aa):2*len(aa)]=1; E[2,2*len(aa):]=1
 return csr_matrix(A),E,len(aa),meta
gs=[(1,1),(2,1),(3,1),(4,1),(3,2),(4,3),(8,1),(16,1),(6,1),(5,2),(5,4),(12,1),(24,1),(32,1),(64,1)]
gs=gs+[(y,x) for x,y in gs if x!=y]

def make(t, goal=32768, last=32206):
 A,E,N,meta=model2(t,gs)
 def cert(u):
  v=goal-u
  c=np.zeros(A.shape[1]);c[0]=u/goal;c[N]=v/goal
  res=linprog(c,A,np.zeros(A.shape[0]),np.r_[E,np.eye(A.shape[1])[0,None]*(u/v)-np.eye(A.shape[1])[N,None]],np.r_[goal,goal,goal,0],options={"threads":1})
  assert res.success
  d=defaultdict(lambda:[0,0,0])
  for (p,q,x,y,h),z in zip(meta,res.ineqlin.marginals):
   val=round(-z*h*10**19)
   if val>0:
    d[p,q][0]+=val*x*x;d[p,q][1]+=val*y*y;d[p,q][2]+=val*x*y
  data=[[p,q,*v] for (p,q),v in sorted(d.items())]
  return data,prove(t,data)
 lo=16384
 out=[]
 while lo<=last:
  data,valid=cert(lo)
  assert valid(lo), (t,lo)
  hi=lo
  while hi<last and valid(hi+1):hi+=1
  if hi<last:
   bdata,bvalid=cert(hi)
   if bvalid(lo):
    data,valid=bdata,bvalid
    while hi<last and valid(hi+1):hi+=1
  print(t,lo,hi,len(data),flush=True)
  out.append([hi,data])
  lo=hi+1
 return out
if __name__=='__main__':
 from pathlib import Path
 result={}
 for t in (9,12,17,20):
  result[t]=make(t)
  Path(__file__).with_name('split.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
