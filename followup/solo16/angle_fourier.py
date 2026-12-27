from math import comb, factorial as fac
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")
contacts = [
 9626085507,-5340507632,-3954933411,3895078864,1163421685,
 -1991362282,-287194969,998102791,64739228,-495683682,
 -5631656,268313958,3189941,-148756471,-5576446,
 87131392,9478842,-50903079,-10354000,29871146,
 9818046,-16992321,-8183555,9421276,6393685,
 -4932593,-4701680,2409792,3327600,-1010130,
 -2262571,296707,1491146,47864,-945573,
 -177181,577943,206091,-335338,-181285,
 182983,142063,-90336,-97238,38542,
 60535,-12289,-29862,1910,11080]
even = [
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
def atan(k,n):
    return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
pi0 = Q(31415926,10**7)
assert 16*atan(5,6)-4*atan(239,3) > pi0
for z in [contacts,even]:
    d = len(z)-1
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
    def ray(a):
        return positive([a[i]*64**i*fac(i)*fac(d-i) for i in I],20)
    def coeff(x,i=0):
        return sum(comb(j,i)*p[j]*x**(j-i) for j in range(i,d+1))
    def exp0(x):
        return sum(Q(x**i,fac(i)) for i in I)
    if z is contacts:
        assert d == 49 and ray(h) == 102 and coeff(16) > 0
        assert ray([-int(5**(d-i)*coeff(Q(119,5),i)) for i in I]) == 85
        assert ((pi0/2)**8*h[0]/16-p[0])*exp0(8) > 4256*coeff(16)
    else:
        assert d == 57 and ray(h) == 128
        assert all(coeff(6*m) <= 0 for m in range(2,256))
        assert all(coeff(1536,i) <= 0 for i in I)
        assert 0 < 32*coeff(6) < p[0]*exp0(3)
        assert 255*p[0]**2 < (2*pi0/3)**16*h[0]**2
print("Both Fourier certificates pass.")
