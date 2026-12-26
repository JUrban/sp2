"""Directed checks for polynomial.md from the repository root.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 1 venv/bin/python sprint/a43/polynomial.py
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
pi = A.pi()
T = pi/2
p = 1/T
m = A(10)**14
sm = A(10)**7
sigma = m**(-A(1)/3)
chi = T*T/3
e = A(1).exp()

def saddle():
    assert 19*sigma < A(".01")
    assert A(".01")/(T/100).tanh()-p > A("1e-5") > 2*sigma**2
    assert sigma < A(".00005")
    assert (T*T+38*sigma)/2 < A("1.24")
    c = A(".3")
    assert sigma*(2/c + (pi/c).sqrt()*(1/(2*c)+A(105)*3/(4*c*c))) < A(".07")
    r = A(".01")/sigma
    assert (pi*m).sqrt()*(-c*r*r).exp() < A(".001")
    assert (-c*r*r).exp()/(c*r) < A(".001")
    v = A(".00005")
    assert 2*chi > A("1.64") and 2*chi < A("1.65")
    assert (A("1.64")-2500*v-300*v*v-38*v)/2 > A(".75")
    assert chi*T < A("1.3")
    assert (A("1.65")+2500*v+300*v*v)/6 < A(".3")
    assert (A("1.65")+2500*v+300*v)/(6*(m*v**3).sqrt()) < A(".09")
    assert 1-A("1.3")**2/3-15*c*c/(16*A(".75")**3) > A(".23")
    assert 1-15*A(".09")**2/(16*c**3) > A(".23")
    saddle_floor = A(".23")*(pi/A("1.24")).sqrt()-A(".072")
    assert saddle_floor/(2*pi)>A(".001")
    print("Saddle coefficient floor", (saddle_floor/(2*pi)).str(10))

def sine():
    initial = (A(3)/2).log()+3/(2*pi)
    assert initial < A(".884")
    for l,r,u in [(1,"1.6","1.47"),("1.6",2,"1.54")]:
        l,r,u = A(l),A(r),A(u)
        assert r*(3*u-u**3)/2 < 1
        assert u.log()+2/(3*A(3).sqrt()*pi*l) < A(".51")
    c = A("1.3")
    assert c.log()+2/(3*pi*c*(c*c-1)) < A(".51")
    assert A(".884")+A(".51") < A("1.4")
    print("Sine bound below 1.4")

def dilation():
    L = A(60)
    Y = 2/sm.sqrt()
    assert L/sm < Y < A(".001")
    assert e*m*(-(m-1)/12).exp() + 4*(-m/8).exp() < 1
    assert (2*pi).sqrt()+25/sm < 3
    assert T*chi < A("1.3")
    assert pi*pi/18 < A(".55")
    low = (29*L + (A("1.3")+A("1.1"))*L**3/3)/sm+L*L/m
    assert low < A(".018")
    assert (pi/2).sqrt()*(-L**2/2).exp()/L < A(".0001")
    assert (1-2/sm)**-2 < A("1.01")
    assert A("4.04")/L < A(".068")
    assert (2*T).tanh()/(2*T) > A(".25")
    assert pi*pi/(6+4*pi*pi) > A(".2")
    assert 6000/sm+2*(-m*(A(2).log()-A(".5"))).exp() < A(".001")
    assert 1-pi*pi/600 > A(".98")
    assert pi*pi/(6+pi*pi/100) > A("1.6")
    assert A(".99")*A("1.6")*A(".98")-A(".04")>1
    assert 6*(1+2/m)/(m*Y**3).sqrt() < A(".039")
    assert 2*T**5/15+7*pi**4/1800 + 192*(T+1)*Y**2/(1-4*Y**2) < 2
    assert (1+2/m)*(Y*Y/2+2*Y+2*m*Y**5/5)< A(".006")
    floor = pi/2-A(".0001")-A(".018")-A(".068")-A(".001")-A(".039")-A(".006")-A("1.4")*(1+2/m)
    assert e*floor/pi>A(".01")
    assert e*m*(-(m-1)*(T/2-1-(T/2).log())).exp() < A(".001")
    print("Dilation mJ floor",(e*floor/pi).str(10))
    assert 1000*sm*(4+500*m)+500*m < m*m

if __name__ == "__main__":
    saddle()
    sine()
    dilation()
