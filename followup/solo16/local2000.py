"""Rational comparisons for the radius-2000 theorem."""
from fractions import Fraction as Q

def need(ok):
    if not ok: raise ArithmeticError()

need(255*32**2>510**2)
need(255*280**2>256*279**2)
need((1+Q(4,31))/(1+Q(4,32))==Q(280,279))
need(255*Q(16,17)**2>225 and 226*33**2>256*31**2)
print("Frame and no-frame thresholds PASS")

a=Q(27,20)
n=16
# Volume recurrence using pi>3.14.
v=[Q(1),Q(2)]
for i in range(2,n+1):v.append(2*Q(314,100)*v[i-2]/i)
for q in range(1,n+1):need(v[q]*a**q>min(2**q,16))
need((7-4*a)**2>2 and 4*a<7)
need(n*a*a/3+2<Q(49,4))
need(Q(n*8,12)<Q(49,4))
need(2*72**2<105**2)
print("Local kernels PASS")
T=Q(122)
coef=[(k+1)*(Q(17,2)/T)**k*(1+(k+2)/T)**(n*(k+1)+1)/(1-2/T)**17
      for k in range(1,n+1)]
need(sum(coef)<Q(3,4))
print("Absorption <",int(-(-sum(coef)*10**9//1)),"/ 10^9")
need(T+Q(1,4)+n+2<141)
need(141*7+7+1+1<1000)
print("Radius PASS")
