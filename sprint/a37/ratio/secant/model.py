"""Directed bounds on the spectral factors for the rational packet."""
from flint import arb as A,ctx
import data
ctx.prec=96
H=A('.5')
pole=A('.49995')
if not __debug__:
 raise RuntimeError("Enable assertions")
def prepare(P):
 def edge(a,b):
  return 2*(H-a)/((H-a)**2+b*b)
 x,y,_=P[0]
 c=-sum(edge(a,b)*v for a,b,v in P[1:])/edge(x,y)
 return [(a,b,b*b,c,c+A('2.51e-13','2.51e-13')) for a,b,c in [(x,y,c)]+P[1:]]
P=prepare([tuple(map(A,row)) for row in data.factors])
positive=[x for x in P if x[-1]>0]
negative=[x for x in P if x[-1]<0 and x[1]>0]
rp=[x for x in P if x[1]==0]
assert len(rp)==1
alpha=-rp[0][-1]
assert alpha>A('.000004')
assert [row[0] for row in data.factors if A(row[1])==0]==['0.49995000000000']
assert len(positive)+len(negative)+1==len(P)
assert all(a<pole for a,_,_,_,_ in negative)
assert all(0<a<3 and 0<b<5 for a,b,b2,c,v in positive+negative)
assert A('.79')<2*sum(v for a,b,b2,c,v in P)<A('.81')
