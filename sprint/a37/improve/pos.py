"""Directed bounds on the spectral factors."""
from flint import arb as A,ctx
ctx.prec=100
H=A('.5')
if not __debug__:
 raise RuntimeError("Enable assertions")
def corrected(P):
 def edge(a,b):
  return 2*(H-a)/((H-a)**2+b*b)
 x,y,_=P[0]
 c=-sum(edge(a,b)*v for a,b,v in P[1:])/edge(x,y)
 return [(x,y,c)]+P[1:]
def prepare(P):
 return [(a,b,b*b,c,c+A('2.51e-13','2.51e-13')) for a,b,c in corrected(P)]
def check_real(P,x):
 t=1-x
 y=d=dd=T=A(0)
 for a,b,b2,c,v in P:
  r=x-a*t
  q=r*r+b2*t*t
  if not q>0:return None
  L=q/(((H-a)**2+b2)*t*t)
  if not L>0:return None
  y+=v*L.log()
  d+=2*v*r*t/q
  dd+=2*v*t*t*(b2*t*t-r*r)/(q*q)
  T+=2*v*x*r/q
 return y,d,dd,T
def real(P,l=A(0),h=A('.85'),dep=0):
 x=(l+h)/2
 z=check_real(P,A(x,(h-l)/2))
 if z:
  y,d,dd,_=z
  if y>0:return 1
  if l>A('.332') and h<A('.334') and dd>A('.5'):return 1
  if check_real(P,x)[0]>abs(d)*(h-l)/2/(1-h)**2:return 1
 assert dep<30,(l,h,z)
 return real(P,l,x,dep+1)+real(P,x,h,dep+1)
def curv(P,l=A(0),h=A(1),dep=0):
 r=(l+h)/2
 x=A(r,(h-l)/2)
 t=1-x
 b0=A(1);V=A(2)
 for a,b,b2,c,v in P:
  u=x-a*t
  q=u*u+b2*t*t
  if not q>0:break
  p=x*x/q
  b0-=2*v*p*(u*u-b2*t*t)/q
  V+=4*v*p*p.upper().sqrt()*A('1.04')
 else:
  if b0>A('.04') and b0<500 and V<5000*b0*b0.sqrt() and V<5000*b0:return 1
 assert dep<27,(l,h,b0,V)
 return curv(P,l,r,dep+1)+curv(P,r,h,dep+1)
def bounds(P,x,r):
 y=1-x
 B=[]
 for a,b,b2,c,v in P:
  p=x-a*y
  w=b2*y*y
  q=p*p+w
  if not q>0:return
  T=x*x/(q*q)
  dp=2*(1+a)*p; dw=-2*b2*y
  dT=2*x/(q*q)-2*T*(dp+dw)/q
  dA=2*dT*(p*p-w)+2*T*(dp-dw)
  dB=dT*x*x+2*x*T
  g=r-a*(1-r); w=b2*(1-r)**2
  q=g*g+w; T=r*r/(q*q)
  B.append((2*T*(g*g-w),T*r*r,v,dA,dB))
 return B
def test(B,l,h,rad,slack):
 # affine tangent in each logarithm, convex interpolation in t
 t=(l+h)/2 if l>0 else A(0)
 S=slack*((1-t).log()+t/(1-t))
 T=-slack/(1-t)
 U=dA=dB=A(0)
 for a,b,v,da,db in B:
  d=a-2; e=1-a+b
  q=1+t*(d+t*e)
  if not q>A('1e-6'):q=A('1e-6')
  f=v/q
  if l>0:S+=v*q.log()+f-v
  T+=f*d
  U+=f*e
  dA+=f*da; dB+=f*db
 y=A(t,(h-l)/2) if l>0 else A(h/2,h/2)
 original=T
 T+=rad*abs((1-y)*dA+y*dB)
 if S+h*(T+h*U)<0 and (l==0 or S+l*(T+l*U)<0):return 1
 return 2 if S+h*(original+h*U)>0 else 0
def angular(P,slack,l=A(0),h=A(1),y=A(0),z=A(1),dep=0,B=None):
 x=(l+h)/2
 t=(y+z)/2
 if B is None:B=bounds(P,A(x,(h-l)/2),x)
 choice=test(B,y,z,(h-l)/2,slack) if B else 0
 if choice==1:return 1
 assert dep<50,(l,h,y,z)
 if choice==2 or ((h-l)*40<z-y and B):
  return angular(P,slack,l,h,y,t,dep+1,B)+angular(P,slack,l,h,t,z,dep+1,B)
 return angular(P,slack,l,x,y,z,dep+1)+angular(P,slack,x,h,y,z,dep+1)
def verify():
 import data
 P=prepare([tuple(map(A,row)) for row in data.factors])
 assert all(0<a<3 and 0<b and a<151*b and 0<c for a,b,b2,c,v in P)
 slack=A('.99')-2*sum(v for a,b,b2,c,v in P)
 assert slack>0 and A('5.02e-13')*A('1.999999')*10**12>1
 assert check_real(P,A('.333','.001'))[2]>A('.5')
 assert sum(abs(1-2*a)/((H-a)**2+b2) for a,b,b2,c,v in P)<430
 print("Factors",len(P),"real cells",real(P),"curvature cells",curv(P),flush=True)
 print("Angular cells",angular(P,slack),flush=True)

if __name__=='__main__':verify()
