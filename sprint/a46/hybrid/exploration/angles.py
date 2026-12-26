"""Exploratory angular distances for half-grid conflict sectors."""
from math import *
from itertools import product
from functools import lru_cache
import numpy as np
@lru_cache(None)
def H(q,r):return 2-(q^r).bit_count()/4 if q!=r else 1
qrs={(H(0,q),H(0,r),H(q,r)):(q,r) for q in range(1,128) for r in range(1,128) if q!=r and max(H(0,q),H(0,r),H(q,r))<=1}
def gap(x,y,c):return acos(max(-1,min(1,(x*x+y*y-c)/2/x/y)))
if __name__=="__main__":
 print(qrs)
 D=.6
 for (h,g,j),(q,r) in qrs.items():
  if h>g:continue
  for t in (0,1,2):
   vals=[]
   for s in range(128):
    Hs=H(0,s)
    if not s:
     if t!=2:continue
    elif Hs<=1:
     if t or s in [q,r]:continue
    elif t!=1:continue
    lo=sqrt(Hs);hi=2*D if t==0 else sqrt(2)
    if lo>hi:continue
    for v in np.linspace(lo,hi,4):
      d=min(gap(sqrt(h),v,H(q,s)),gap(2*D,v,H(q,s)))+min(gap(sqrt(g),v,H(r,s)),gap(2*D,v,H(r,s)))
      exact=gap(sqrt(h),v,H(q,s))+gap(sqrt(g),v,H(r,s))
      vals.append((exact,d,Hs,H(q,s),H(r,s),v))
   if vals:
    l=min(vals)
    print(h,g,j,t,tuple(round(x,4) for x in l),'limit=', round(acos(sqrt(h)/2/D)+acos(sqrt(g)/2/D),4))
