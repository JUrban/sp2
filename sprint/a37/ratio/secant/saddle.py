"""Interval checks for real-radial lower bound and vertical Laplace saddle."""
from model import *
N=A('1.999999')*10**12
def real(r,outer=False):
 y=d=dd=A(0)
 for a,b,b2,c,v in P:
  if outer and b==0:continue
  q=(r-a)*(r-a)+b2
  if not q>0:return None
  y+=v*(q/((H-a)**2+b2)).log()
  d+=2*v*(r-a)/q
  dd+=2*v*(b2-(r-a)*(r-a))/(q*q)
 return y,d,dd
def cover_real(l,h,n=0):
 r=(l+h)/2
 z=real(A(r,(h-l)/2))
 if z:
  y,d,dd=z
  if l>A('.499995') and h<A('.500005') and dd>A('.5'):return 1
  if y>0 or real(r)[0]>abs(d)*(h-l)/2:return 1
 assert n<30,(l,h,z)
 return cover_real(l,r,n+1)+cover_real(r,h,n+1)
def slopes(l=A(0),h=A('.1'),n=0):
 r=(l+h)/2
 t=A(r,(h-l)/2)
 e=A(0)
 for a,b,b2,c,v in P:
  q=(1-a*t)**2+b2*t*t
  if not q>0:break
  e+=2*v*(1-a*t)/q
 else:
  if e>0:return 1
 assert n<25,(l,h,e)
 return slopes(l,r,n+1)+slopes(r,h,n+1)
def near(l=A(0),h=A('.00001'),n=0):
 r=(l+h)/2
 z=real(pole+A(r,(h-l)/2),True)
 if z:
  # Lower bound for J(r)+(1/N)log((r-p)/r) in this range
  y=z[0]+(-2*alpha+1/N)*(h/(H-pole)).log()+((H-pole)/(pole+h)).log()/N
  if y>0:return 1
 assert n<25,(l,h,z)
 return near(l,r,n+1)+near(r,h,n+1)
def curv(l=A(0),h=A(1),n=0):
 # x=(r-p)/(1+r-p)
 r=(l+h)/2
 x=A(r,(h-l)/2)
 y=1-x
 p=x/(x+pole*y)
 beta=p*p+2*alpha
 D=C=2*p**3+4*alpha
 F=6*p**4+12*alpha
 for a,b,b2,c,v in positive+negative:
  t=x+(pole-a)*y
  q=t*t+b2*y*y
  if not q>0:break
  z=x*x/q
  beta-=2*v*z*(t*t-b2*y*y)/q
  D+=4*abs(v)*z*z.upper().sqrt()
  C-=4*v*x**3*t*(t*t-3*b2*y*y)/q**3
  F+=12*abs(v)*z*z
 else:
  M=min((2*D).upper(),(abs(C)+A('.026')*F).upper())
  if A('.000008')<beta<2 and M<105*beta and M<5000*beta*beta.sqrt():return 1
 assert n<30,(l,h,beta,D)
 return curv(l,r,n+1)+curv(r,h,n+1)
def saddle():
 pi=A.pi()
 assert (1-18*15000/N.sqrt())**-3<2
 assert (1-18*15000/N.sqrt())**-4*15000/N.sqrt()<A('.026')
 assert 105*15000/(6*N.sqrt())<A('.2')
 assert 5000*10**3/(6*N.sqrt())<1
 assert 15000*A('.000008').sqrt()>10
 z=5000/(6*N.sqrt())
 assert (-A('.5')-z).exp()*z.cos()>A('.6')
 assert (-A(30)).exp()/3<A('.001')
 eps=A('.0000005')
 assert A(2).sqrt()*(-eps*15000**2/4).exp()/(eps*15000/4)<A('.001')
 assert 2*A(2).sqrt()*N.sqrt()*2**(-N*eps/2)/(N*eps/2-1)<A('.001')
 assert A('1.19')/(2*pi*A(2).sqrt())>A('.1')
 assert A('.1')*(2*pi).sqrt()/A(12).exp()>A('1e-6')
 a=A('.999999')
 assert (1-a*a).rsqrt()*(1/(6*10**12*(1-a))).exp()<1000
 assert (10**12*A(10**12)**5).log()<A('1e-7')*10**12
 assert 4*2*10**9<300**4
 print("Saddle and prefactors pass")
def main():
 assert real(A('.5','.000005'))[2]>A('.5')
 assert sum(abs(1-2*a)/((H-a)**2+b2) for a,b,b2,c,v in P)<100000
 assert 100000**2<N/100
 assert A('.00001')/(pole+A('.00001'))>A('-10.9').exp()
 assert A('5.02e-13')*N>1
 assert max((1+((a-pole)/b)**2).sqrt().upper() for a,b,b2,c,v in positive+negative)<18
 print("Real regions",near(),cover_real(A('.49996'),A(10)),slopes(),flush=True)
 print("Curvature cells",curv(),flush=True)
 saddle()
if __name__=='__main__':main()
