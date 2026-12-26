"""Directed estimates for the dual envelope. See envelope.md."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"product"))
from scalar import I, log, pi
from sine import upper_sum

T = pi/2
p = 1/T
m = I(5*10**10)
e = I(1).exp()
sigma = I(".000272")
chi = T*T/3


def saddle():
    assert m*sigma**3 > 1
    assert I(".31")-19*sigma > I(".3")
    assert I(".01")/(T/100).tanh()-p > I("1e-5") > 2*sigma**2
    assert (T*T+38*sigma)/2 < I("1.24")
    R = I(".4")
    fifth = 24*7/R**4+120*3*p/R**5
    assert fifth < 29000
    assert 7*pi**4/60+16*p*T**5/5+I(".001")*fifth < 100
    v = I(".001")
    assert sigma < v
    assert I("1.64") < 2*chi < I("1.65")
    assert T/I("2.97")<I(".55")
    assert I(".55")*T<I(".87")
    assert (I("1.64")-100*v-300*v*v-38*v)/2 > I(".75")
    assert (I("1.65")+100*v+300*v*v)/6 < I(".30")
    assert (p < T-38*v-150*I(".01")**2)
    assert (T-38*v-150*I(".01")**2)/2-19*sigma > I(".7")
    assert (I("1.65")+2800*v)/(6*(m*v**3).sqrt()) < I(".106")
    near = 1-I(".87")**2/(4*I(".75"))-15*I(".3")**2/(16*I(".75")**3)
    far = 1-15*I(".106")**2/(16*I(".3")**3)
    assert near > I(".54") and far > I(".54")
    for g,h,four in [(I(".7"),sigma,sigma),
                     (I(".3"),1/(m*v).sqrt(),1/(m*v*v))]:
        err = 2*h/g + (pi/g).sqrt()*(h*h/(2*g)+315*four/(4*g**2))
        print("Gaussian cost",err.display())
        assert err < I(".10")
    r = I(".01")/sigma
    assert I(".3")*r*r > log(1000*(pi*m).sqrt())
    assert I(".3")*r*r > log(1000/(I(".3")*r))
    floor = (I(".54")*(pi/I("1.24")).sqrt()-I(".102"))/(2*pi)
    assert floor > I(".1")
    print("Saddle coefficient floor",floor.display())


def sine():
    assert pi/3 < I("1.16")
    first = 3/(2*pi)-1/(3*pi*pi)
    assert 2/(3*I(3).sqrt()*pi)<I(".123")
    other = I(upper_sum())/10**12
    c = I("1.15")
    large = log(I("1.5"))+log(c)+4/(24*pi*c*(c*c-1))
    print("Sine costs", (first+other).display(),(first+large).display())
    assert first+other < I("1.16") and first+large < I("1.16")


def dilation():
    sm = m.sqrt()
    L,Y = I(24),2/sm.sqrt()
    assert L/sm < Y < I(".005")
    assert e*m*2/((m-1)/12)**2+4/(m/8) < 1
    assert (2*pi).sqrt()+25/sm < 3
    assert (pi/2).sqrt()/(L*(L**2/2)**2)*2 < I(".0001")
    assert 1/(1-2/sm)**2 < I("1.01")
    assert 2*T**5/15+7*pi**4/1800 + 192*(T+1)*Y**2/(1-4*Y**2) < 2
    costs = [I(".0001"),(29*L + I("2.4")*L**3/3)/sm+L*L/m,I("4.04")/L,
           6000/sm+2/(m*(log(2)-I(".5"))),6*(1+2/m)/(m*Y**3).sqrt(),
           (1+2/m)*(Y**2/2+2*Y+2*m*Y**5/5)]
    norm = pi/2-sum(costs)-I("1.16")*(1+2/m)
    assert sum(costs) < I(".382")
    assert norm*e/pi > I(".024")
    assert T/2-1-log(T/2)>I(".02")
    assert e*m*2/(I(".02")*(m-1))**2 < I(".001")
    assert 4*log(2)/I(".023") < 121
    assert 10*sm*(4+121*m)+121*m < m*m
    print("Mellin costs",*(x.display(8) for x in costs))
    print("Dilation mJ floor",(norm*e/pi).display())


if __name__ == "__main__":
    saddle()
    sine()
    dilation()
