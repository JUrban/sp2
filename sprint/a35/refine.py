"""Numerical shape refinement. Rounded vectors go to the independent checker."""
from scan import *
from pathlib import Path
import json
def tune(n,a,m,mode=1,wide=0):
 args=arglist(n,a,m,mode=mode)
 args[6]+=wide
 args[9]=max(145,args[9])
 if n>16384:args[-1]=.94 if n<30000 else .951
 fitlist=[]
 def work(q):
  x,b=evaluate(*q)
  fitlist.append((x,q))
  return x
 f0=work(args)
 sigma=max(2,round(sqrt(args[1])*.15))
 def shift(delta):
  q=args[:];q[1]+=delta
  return q
 fm=work(shift(-sigma));fp=work(shift(sigma))
 ck=(fm-fp)*sigma/max(1e-8,2*(fm+fp-2*f0))
 dk=max(-2*sigma,min(2*sigma,round(ck)))
 if dk not in [0,-sigma,sigma]:work(shift(dk))
 best=min(fitlist)
 print("fit",round(a,5),*args[:6],round(ck,3),round(best[0],7),round(f0,6),round(fm,6),round(fp,6),flush=True)
 return best

def probe(n):
 for m,a in [(0,a) for a in [.167,.174,.18,.186,.192]]:
  tune(n,a,m)
 if n>=20000:
  for a in [.21,.23,.25,.27,.29]:
   m0=asymptote.branch(a,3)[0][3]*n
   for m in sorted(set([max(1,round(m0*t)) for t in [.55,.8,1.05]])):
    tune(n,a,m)
 else:
  for m in range(1,6):
   a0=.173+.024*m**.66
   for a in (a0-.01,a0,a0+.01):tune(n,a,m)

if __name__=="__main__":
 import sys
 for n in sys.argv[1:]:
  probe(int(n))
