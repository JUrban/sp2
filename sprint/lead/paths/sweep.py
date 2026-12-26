"""Look for graph supports with a large quotient. Use verify.py on the output."""
from solve import *
from pathlib import Path
import sys
import json
from time import time
def candidate(n,k,L,depth=12,slope=3.5,lower=65,samples=(3.8,),band=None,start=0):
 A,d,rows=graph(n,k,L,depth,slope,lower,True,band,start)
 lam,v=perron(A)
 best=np.inf
 data=None
 for t in samples:
  s=round(lam-t*(1-lam)/n,13)
  z=step(A,d,s)
  score=rate(n,k,A,d,s,z)
  if score<best:
   support=[p for p,u in zip(rows,z) if u>0]
   bounds=[]
   for j in range(depth+1):
    y=[i for i,jj in support if jj==j]
    if y:
     assert len(y)==max(y)-min(y)+1, y
     bounds.append((j,min(y),max(y)))
   best=score
   data=[n,k,s,bounds]
 return best,data
def probe(n):
 B=loadtable()
 def tgt(k,L):
  return candidate(n,k,L,12,3.55,65,(4.5,))[0]
 best=(np.inf,0,0)
 for k in range(round(.005*n),round(.027*n),max(round(.002*n),1)):
  lo=round(n*.072+3*k)
  hi=round(n*.14+4*k)
  r=minimize_scalar(lambda t:tgt(k,round(t)),bounds=(lo,hi),method='bounded',options={'xatol':3.0})
  L=round(r.x)
  best=min(best,(r.fun,k,L))
  print(n,k,L,r.fun-B.get(n,0),flush=True)
 f,k,L=best
 w=candidate(n,k,L,samples=(3.,4.,5.,6.,7.,8.))
 print('best',n,k,L,w[0]-B.get(n,0),w[1],flush=True)
if __name__=='__main__':
 for n in sys.argv[1:]:
  probe(int(n))
