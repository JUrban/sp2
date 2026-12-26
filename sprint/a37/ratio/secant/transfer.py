"""Directed residual checks. The floating arithmetic only chooses a candidate h."""
from packet import *
import numpy as np
from fractions import Fraction

caps=get_caps()
def cap_error(k):
 E=caps[-1][1]
 for (_,e),(y,_) in zip(caps,caps[1:]):
  t=k*y
  cost=t-1-t.log() if t<1 else A(0)
  E=max(E.upper(),(e-cost).upper())
 return E
def grid():
 x=np.arange(1550,7401)/5000.
 k=x+float(g)
 E=np.full(x.shape,float(caps[-1][1]))
 for (_,e),(y,_) in zip(caps,caps[1:]):
  z=np.minimum(1,k*float(y))
  E=np.maximum(E,float(e)-z+1+np.log(z))
 return x,k,E
X,K,F=grid()
def test(l,r,beta,B,depth=0):
 # candidate h chosen by smallest worst exponent at the endpoints
 scores=np.maximum(np.log(K)+1e-5-float(l)*X**2/K,F)
 u=X+float(beta-g)
 scores+=np.maximum(float(l)*u-np.log(float(l)*X),float(r)*u-np.log(float(r)*X))
 j=int(np.argmin(scores))+1550
 h=A(j)/5000
 k=h+g
 assert h>=g and h-g<A('1.2') and k<2
 E=[k.log()+A('.00001')-l*h*h/k, cap_error(k)]
 if all(B+(beta+h-g)*t-1-(h*t).log()+e<A('-1e-6') for e in E for t in (l,r)):
  return 1
 assert depth<24,(l,r,beta,B,j,E)
 t=(l+r)/2
 return test(l,t,beta,B,depth+1)+test(t,r,beta,B,depth+1)
if __name__=='__main__':
 R=(1+D*D).sqrt()
 assert D/R>A('.897') and R<A('2.265') and R-D<A('.233')
 assert A('.99')*A('1.897')*A('1.23')>A('2.309')
 assert A('.636615')<(2/A.pi())*(1-A('7e-6'))
 assert Fraction(data.lines[0][2])==Fraction('.15')
 assert Fraction(data.lines[0][3])==Fraction('.3184')
 end=Fraction('.45')
 count=0
 for (beta,B,l,r),(_,_,a,b) in zip(lines[1:],data.lines[1:]):
  assert Fraction(a)==end<Fraction(b)
  end=Fraction(b)
  n=test(l,r,beta,B)
  count+=n
  print(a,b,n,flush=True)
 assert end==6
 k=2*g
 assert A('.28').log()-g.log()+cap_error(k)<A('-.001')
 assert A('.28').log()+A(2).log()+A('.00001')-6*g*g/k<A('-.001')
 print("Long ranges",count,"tail with C=0 passes")
