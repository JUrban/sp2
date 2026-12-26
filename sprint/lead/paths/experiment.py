"""Find the scale of narrow tilted domains useful in large dimensions."""
from sweep import *
import fast
def design(n,k,shift=0):
 j=round(.0011*n*(k/n/.016)**1.55)
 h=round(5+.15*sqrt(n))
 start=max(0,j-h)
 depth=j+h
 slope=3.56
 width=round(2.4*n**(1/3))
 L=round(.073*n+5.78*k+3+shift)
 return L,depth,slope,100000,(3.5,),width,start
def try_n(n):
 for p in (.014,.016,.018,.02):
  k=round(n*p)
  x=design(n,k)
  def score(l):
   a=list(x);a[0]=round(l)
   return candidate(n,k,*a)[0]
  r=minimize_scalar(score,bounds=(x[0]-.009*n,x[0]+.009*n),method='bounded',options={'xatol':3.})
  L=round(r.x)
  x=design(n,k,L-x[0])
  r,b=candidate(n,k,*x)
  if b:
   t=time()
   print(n,k,*x,'score',r,-r/log(2)/n,'exact',fast.bound(*b).str(10,radius=False),time()-t,flush=True)
   print('support',b[3],flush=True)
  else:print(n,k,*x,'fail',flush=True)
if __name__=='__main__':
 for n in sys.argv[1:]:try_n(int(n))
