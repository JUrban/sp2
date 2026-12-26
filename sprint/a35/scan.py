from fast import *
from functools import lru_cache

@lru_cache(None)
def fit(a,m):
 if m==0:return np.r_[asymptote.branch(a,2)[0],0.,0.]
 return asymptote.branch(a,3,m,True)[0]

def arglist(n,a,m,dk=0,dL=0,dJ=0,dH=0,mode=0):
 L,k,J,_,H=n*fit(a,m/n)
 k=max(m,round(k+dk))
 gam=2*sqrt(L*(L+n))/(n+2*L)*(1-k*(k+n)/(L*(L+n)))
 w=(n*gam*.5/((1-gam)*np.log1p(n/L)))**(1/3)
 L=round(L+1.4*w+dL)
 J=max(m,round(J+dJ))
 H=max(0,round(H+dH))
 width=round((2.3+.32*mode)*sqrt(J)+4+mode)
 depth=round((5.65+0.65*mode)*w+8)
 Hmax=min(m,round(H+(2.5+.55*mode)*sqrt(H+1)+.5*mode))
 g=.004*sqrt(65536/n)
 beta=min(.94,.88+.19*log10(n/32768))
 return [n,k,m,L,J,H,width,depth,Hmax,120+45*mode,g,beta]
def evaluate(*args,debug=0):
 f,w=trial(*args,debug=debug)
 b=f+.6041957587*log(2)*args[0]
 if w is None:return inf,None
 return b,w

def scan(n,alpha=.16):
 for a in np.arange(alpha,.285,.02):
  m0=asymptote.branch(a,3)[0][3]*n
  for m in sorted(set([0]+[max(1,round(m0*t)) for t in [.3,.65,1.]])):
   args=arglist(n,a,m)
   start=clock()
   f,w=evaluate(*args)
   print(n,round(a,3),m,round(f,6),*[int(i) for i in args[1:9]],round(clock()-start,3),"" if w is None else [x.round(2).tolist() for x in [w['means'],w['dev']]],flush=True)
if __name__=="__main__":
 for n in (3000,4096,8192,12288,16384,24576,32768,49152,65536):
  scan(n,.12 if n<=24576 else .16)
