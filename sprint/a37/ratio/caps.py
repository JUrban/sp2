"""Finite cap inequalities in the a55 version of a51."""
from flint import arb as A,ctx
from capvals2 import rows
ctx.prec=100
if not __debug__:
 raise RuntimeError("Enable assertions")
def ent(x):return (1+x)*(1+x).log()-x*x.log()
classic=[('.3184','.14445'),('.325','.1261'),('.34','.09493'),('.355','.07291'),('.37','.05678'),('.385','.0447'),('.40','.03553'),('.415','.02851'),('.43','.02310')]
def get_caps():
 return [(A(x),A(y)) for x,y in classic+[(r,e) for r,e,_ in rows]]
def verify():
 m=A(10**12);n=2*m+1
 eps=A('1e-9')
 w=30000
 assert (w+2)/n<A('1.6e-8')
 assert 1+(w/eps).log()<m*eps
 for X,Y in classic:
  x,y=A(X),A(Y)
  u=1-A('.3183')/x
  a=((1-u*u).rsqrt()-1)/2+A('3e-8')
  t=a-A('1.6e-8')
  assert 0<t<a<A('.25') and 0<u<1 and ent(a)<1
  assert 2*(1-A(5)/w**2)*(t*(1+t)).sqrt()/(1+2*a)>u+eps
  assert 2*ent(a)+eps < 1+x.log()+y
 caps=get_caps()
 assert all(x<y<1 and 0<d<e for (x,e),(y,d) in zip(caps,caps[1:]))
 assert 1+caps[0][0].log()+caps[0][1] < A('.00001')
 w=10000
 eta=A('1.001e-8')
 assert (2*w+10)/n<eta
 assert (10**80*n**3).log()<m*eps
 assert ent(A('.25'))<1 and A("2000001").log()<15
 for X,Y,raw in rows:
  x,y=A(X),A(Y)
  r=len(raw)//2
  a,b=tuple(map(A,raw[:r])),tuple(map(A,raw[r:]))
  assert 1<=r<=3 and len(b)==r
  assert a[0]<A(".25") and b[-1] > A("5e-7")+eta
  assert all(u-v > eta for u,v in zip(a,b))
  assert all(u-v > eta for u,v in zip(b,a[1:]))
  assert all(u-2*v > eta for u,v in zip(b,b[1:]))
  values = a+tuple(-1-u for u in a)+(A(0),)
  minors = b+tuple(-1-u for u in b)
  p = []
  for i,v in enumerate(values[:-1]):
   residue = A(1)
   for u in minors:
    assert abs(v-u)>eta
    residue *= abs(v-u)-eta
   for j,u in enumerate(values):
    if i!=j:
     assert abs(v-u)>eta
     residue /= abs(v-u)+eta
   p.append(residue)
  bound = 2*(1-A(5)/w**2)*sum((p[i]*p[i+r]).sqrt() for i in range(r))
  excess = bound-1+A('.3183075')/x
  loss = 2*sum(ent(u)-ent(v) for u,v in zip(a,b))
  slack = 1+x.log()+y-loss-eps
  assert excess>eps and slack>0,(x,excess,slack)
 print('Classical rows',len(classic),'additional rows',len(rows))
if __name__=='__main__':verify()
