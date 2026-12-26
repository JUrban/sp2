"""Curved slit certificate against the cap and residual estimates."""
from flint import arb as A, acb as C, ctx
import numpy as np
from caps import get_caps
if not __debug__:raise RuntimeError("Enable assertions")
ctx.prec=96
f=[A(s) for s in """
0.713790576349864 -0.90914164216766 0.269780258930904 -0.094053662803884
0.0326888729199957 -0.0121933303199984 0.00403623465770153 -0.00171342692713167
0.00039077674877106 -0.000323623111713826 -1.79405735476651e-05 -7.61653119093384e-05
-1.57122885086482e-05 -1.69184470035564e-05 -8.66713087749462e-06 -2.20752965387446e-06
1.66209179301557e-05 3.97567035613734e-05 5.65279585406113e-05 5.80320271680678e-05
4.60937046671377e-05 3.11391356552922e-05 2.34343608389575e-05 2.46318659165064e-05
2.68765965964091e-05 2.02543455087568e-05 1.50713264654912e-06 -2.18465398020774e-05
-3.82078080589707e-05 -4.0596961662536e-05 -3.29806723108069e-05 -2.58329615276857e-05
-2.65699636729939e-05 -3.32095612943613e-05 -3.52381203367953e-05 -2.39420710696329e-05
""".split()]
D=A('2.03025')
x=A('.6133')
a=A('.63776')
b=A('.0258')
g=(1+(1+D*D).sqrt()-D)/4
r=g+b
I=C(0,1)
def G(u):
 z=u*u
 w=C(0)
 for j in range(len(f)-1,0,-1):
  w=z*(w+f[j]/(2*j))
 return -f[0]*(2*abs(u)).log()-w.real
def W(z):
 v=I*(1-z*z).sqrt()
 u=1/(z+v)
 if not abs(u)<1:u=1/(z-v)
 assert abs(u)<1
 return G(u)
def potential(w,axis=None):
 q=I*(a*a-4*b*(w+r)).sqrt()
 U=W((q-I*a)/(2*b))+W((-q-I*a)/(2*b))
 if axis is not None:
  return U-G(axis)-W(I*(a/b)-axis.real)
 q=I*(a*a+4*b*(w-r)).sqrt()
 return U-W((q+I*a)/(2*b))-W((-q+I*a)/(2*b))
def margin(d):
 dh=(1+(1+d*d).sqrt()-d)/4
 return potential(C(x))-2*(1+((d-1)/2+2*(dh-g))/(2*x)).log()
def caps(n=8192):
 # Use floating point only to pick a single term for a lower bound
 table=get_caps()
 H=np.linspace(float(g),2.5,n+1)
 K=H+float(g)
 best=np.zeros_like(H); ids=np.zeros_like(H,dtype=int)
 for i,(X,E) in enumerate(table):
  t=np.minimum(1,K*float(X))
  q=float(E)+1-t+np.log(t)
  ids[q>best]=i
  best=np.maximum(best,q)
 L=[]
 for j in range(n+1):
  x,e=table[ids[j]]
  h=g+(A('2.5')-g)*j/n
  k=g+h
  t=k*x
  if t<1:E=e+1-t+t.log()
  elif t>=1:E=e
  else:E=e+1-t+t.log()
  y=E.exp() if E>0 else A(1)
  z=y/(h+(A('2.5')-g)/n) if j<n else A(0)
  L.append((y,z))
 return L
def verify(n):
 assert margin(D)>A('.000043')
 assert margin(A('2.03'))>A('.000172')
 assert g>A('.30') and g*A('.3184')>A('.09')
 assert 1+A('.3184').log()<A('-.09') and 1+A(6).log()<3
 for X,E in get_caps():
  t=(1+g)*X
  qi=E+1-t+t.log() if t<1 else E
  assert qi+(1+b).log()<A('.08')
 M=10**12
 assert (10*A(M).sqrt()).log()<A('1e-7')*M
 def norm(q):return (a+2*b)/q+((a+b)/q)**2
 bound=sum(2*j*abs(c) for j,c in enumerate(f))
 bound+=sum(map(abs,f))*(norm(2*g)+b/a+(b/a)**2)
 bound+=norm(g)+2*b/g+(b/g)**2
 assert bound<25
 assert 25*(A.pi()/(2*n))**2/8<A('.000002')
 print('Second derivative bound',bound,flush=True)
def main():
 print('Margins',margin(D),margin(A('2.030')),flush=True)
 lines=caps()
 n=2048
 verify(n)
 for j in range(n+1):
  s,c=(A.pi()*j/(2*n)).sin_cos()
  t=b*s*s
  w=C(g+t,a*c)
  u=potential(w,C(c,s))
  z=abs(w)*(u-A('.000012')).exp()
  if not all(z<y+t*v for y,v in lines):
   print(j,t,z,[(i,y+t*v) for i,(y,v) in enumerate(lines) if not z<y+t*v][:3]);raise AssertionError
 print('Boundary verified')
if __name__=='__main__':main()
