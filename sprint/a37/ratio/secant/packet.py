"""Directed Fourier and packet checks for the radial design."""
import sys
import data
from model import A,prepare
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from caps import get_caps
if not __debug__:raise RuntimeError('Enable assertions')
P=prepare([tuple(map(A,row)) for row in data.factors])
d=A('1.999999')
D=A(data.D)
g=(1+(1+D*D).sqrt()-D)/4
c=(D-1)/2
lam=c/(2*d)
lines=[tuple(map(A,x)) for x in data.lines]

def terms(beta):
 out=[(beta**2,A(0),d-1-2*d*sum(v for a,b,b2,c,v in P)),((beta+2*lam)**2,A(0),-d)]
 for a,b,b2,_,v in P:
  t=a-A('.5')
  jac=lam/(t*t+b2)
  x=(beta-t*jac)**2
  y=b*jac
  out.extend(((x,y,d*v),(x,-y,d*v)))
 return out

def cover(logs,B,l=A(0),h=A(6),depth=0):
 u=v=error=A(0)
 r=h-l
 for x,y,t in logs:
  # Lower bound for |w-W|^2
  if y<l:dist=x+(l-y)**2
  elif y>h:dist=x+(h-y)**2
  else:dist=x
  a=x+(l-y)**2
  b=x+(h-y)**2
  if t>0 and not dist>r*r/8:
   z=(a+b).upper()
   if b>a:z=b
   if a>b:z=a
   term=t*z.log()
   u+=term;v+=term
  else:
   if not dist>0:break
   u+=t*a.log();v+=t*b.log()
   error+=abs(t)/dist
 else:
  rem=r*r*error/8
  if u/2+rem<B and v/2+rem<B:return 1
 assert depth<35,(l,h,B,u/2+rem,v/2+rem)
 t=(l+h)/2
 return cover(logs,B,l,t,depth+1)+cover(logs,B,t,h,depth+1)

def vertical():
 for beta,B,l,u in lines:
  assert beta>0 and B>-A(6).log()
  print('Line',beta.str(11),cover(terms(beta),B),flush=True)

def short_and_tail():
 assert 4*A('.15')<A('.6366')
 beta,B,l,h=lines[0]
 assert l==A(15)/100 or data.lines[0][2]=='.15'
 caps=get_caps()
 for x in [l,h]:
  assert B+beta*x-1-x.log()+A('.00001')<A('-.001')
 beta,B,_,_=lines[1]
 for (_,e),(y,_) in zip(caps,caps[1:]):
  y=min(y,A('.45'))
  assert B+beta*y+e<A('-.001')
  if y>A('.449'):break
 for j in range(40):
  x=A(j)/10
  y=A(j+1)/10
  t=A('.5')+lam*6/(1+y*y)
  L=-(2*t).log()
  for a,b,b2,_,v in P:
   L+=v*(((t-a)**2+b2)/((A('.5')-a)**2+b2)).log()
  assert d*L-(1+x*x).log()/2<A('.28').log()
 assert 1/A(17).sqrt()<A('.28')
 print("Short and tail pass")

if __name__=='__main__':
 short_and_tail()
 vertical()
