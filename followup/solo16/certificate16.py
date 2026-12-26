from math import comb, factorial as fac
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")
z = [
 654497336,1114569785,324604138,-676347250,-435627313,
 415289249,439738460,-186336885,-325139543,94247112,
 249882381,-29060305,-174646030,5671159,127608040,
 10713240,-88647531,-14655794,63604921,17210392,
 -43901520,-15904644,31001617,14697424,-21163063,
 -12507834,14608460,10749827,-9618877,-8784357,
 6281245,7180002,-3856386,-5681799,2256947,4527097,
 -1080160,-3468638,352385,2608375,125149,-1876720,
 -380142,1322685,517609,-863896,-530766,525460,482089,
 -259357,-372444,93655,259312,8245,-139669,-35577,54416,31547]
d = len(z)-1
assert d == 57
I = range(d+1)
def poly(s):
    return [(-1)**i*(fac(d+7)//fac(i+7)) *
            sum(comb(j,i)*s**j*z[j] for j in range(i,d+1))
            for i in I]
p,h = poly(1),poly(-1)
assert p[0] > 0 and h[0] > 0
def positive(b,k):
    if min(b) >= 0:
        return 1
    assert k > 0
    l,r = [],[]
    for i in I:
        l.append(b[0]*2**(d-i))
        r.append(b[-1]*2**(d-i))
        b = [x+y for x,y in zip(b,b[1:])]
    return positive(l,k-1)+positive(r[::-1],k-1)
assert positive([h[i]*64**i*fac(i)*fac(d-i) for i in I],15) == 128
def coeff(x,i=0):
    return sum(comb(j,i)*p[j]*x**(j-i) for j in range(i,d+1))
assert all(coeff(6*m) <= 0 for m in range(2,256))
assert all(coeff(1536,i) <= 0 for i in I)
assert 0 < 32*coeff(6) < p[0]*sum(Q(3**i,fac(i)) for i in I)
def atan(k,n):
    return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
pi0 = Q(31415926,10**7)
assert 16*atan(5,6)-4*atan(239,3) > pi0
assert 255*p[0]**2 < (2*pi0/3)**16*h[0]**2
assert 255*32**2 > 510**2 and 255*280**2 > 256*279**2
assert 255*Q(16,17)**2 > 225 and 226*33**2 > 256*31**2
a = Q(27,20)
v = [1,2]
for j in range(2,17):
    v.append(2*Q(314,100)*v[j-2]/j)
assert all(v[j]*a**j > min(16,2**j) for j in range(1,17))
assert 4*a < 7 and (7-4*a)**2 > 2 and 16*a*a/3+2 < Q(49,4)
assert 141*7+7+1+1 < 1000 and 72**2*2 < 105**2
T = Q(122)
E = sum((k+1)*(17/(2*T))**k*(1+(k+2)/T)**(16*(k+1)+1)
        for k in range(1,17))/(1-2/T)**17
assert E < Q(738221,10**6)
print("All finite comparisons pass.")
