"""Directed proof of vertical decay in the radial inversion."""
from model import *
eps=A('.0000005')
slack=1-2*sum(v for a,b,b2,c,v in P)-eps
gamma=2*alpha-eps
assert slack>0 and gamma>0
def geometry(x,r,rad):
 # x=1-pole/radius. The real pole is treated separately.
 y=1-x
 G=[]
 for a,b,b2,c,v in positive+negative:
  p=pole-a*y
  w=b2*y*y
  q=p*p+w
  if not q>0:return
  T=pole*pole/(q*q)
  dp=2*a*p; dw=-2*b2*y
  dT=-2*T*(dp+dw)/q
  dA=2*dT*(p*p-w)+2*T*(dp-dw)
  dB=dT*pole*pole
  g=pole-a*(1-r); w=b2*(1-r)**2
  q=g*g+w; T=pole*pole/(q*q)
  d=2*T*(g*g-w)-2
  e=T*pole*pole-1-d
  G.append((v,d,e,dA,dB,v<0))
 return G
def test(G,xh,l,h,rad):
 # tangent upper bound for positive factors, Taylor error for negative ones
 t=(l+h)/2 if l>0 else A(0)
 S=slack*((1-t).log()+t/(1-t))
 T=-slack/(1-t)
 U=dA=dB=extra=extra0=A(0)
 y=A((l+h)/2,(h-l)/2)
 for v,d,e,da,db,neg in G:
  q=1+t*(d+t*e)
  if neg:
   assert q>A('1e-8')
   D=abs((1-y)*da+y*db)
   if l>0:
    E=abs(d+(y+t)*e)*(h-l)/2
    delta=E+rad*h*D
    if not q>delta:
     return 2 if not q>E else 0
    extra-=v/2*(delta/(q-delta))**2
    extra0-=v/2*(E/(q-E))**2
   else:
    E=abs(d+y*e)
    delta=E+rad*D
    if not 1>h*delta:
     return 2 if not 1>h*E else 0
    extra-=v/2*(delta/(1-h*delta))**2
    extra0-=v/2*(E/(1-h*E))**2
  if not q>A('1e-8'):q=A('1e-8')
  f=v/q
  if l>0:S+=v*q.log()+f-v
  T+=f*d
  U+=f*e
  dA+=f*da; dB+=f*db
 err=rad*abs((1-y)*dA+y*dB)
 B=1/(xh*xh)-1
 if l==0:
  R=-gamma*(1+h*B).log()/h
  if T+err+R<0 and T+err+R+h*(U+extra)<0:return 1
  return 2 if T+R>0 or T+R+h*(U+extra0)>0 else 0
 loss=max(A(0),(-U).upper())*(h-l)**2/4
 val1=S+l*(T+l*U)-gamma*(1+l*B).log()+loss
 val2=S+h*(T+h*U)-gamma*(1+h*B).log()+loss
 if val1+extra+l*err<0 and val2+extra+h*err<0:return 1
 return 2 if val1+extra0>0 or val2+extra0>0 else 0
count=0
def cover(l=A(0),h=A(1),y=A(0),z=A(1),dep=0,G=None):
 global count
 x=(l+h)/2
 t=(y+z)/2
 if G is None:G=geometry(A(x,(h-l)/2),x,(h-l)/2)
 choice=test(G,h,y,z,(h-l)/2) if G else 0
 if choice==1:return 1
 count+=1
 if count%2000==0:print(count,dep,float(x),float(t),flush=True)
 assert dep<60,(l,h,y,z)
 if (choice==2 and (h-l)<16*(z-y)) or ((h-l)*40<z-y and G):
  return cover(l,h,y,t,dep+1,G)+cover(l,h,t,z,dep+1,G)
 return cover(l,x,y,z,dep+1)+cover(x,h,y,z,dep+1)
if __name__=='__main__':print('Angular cells',cover())
