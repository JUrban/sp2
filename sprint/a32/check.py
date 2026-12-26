"""Directed scalar checks for improvements.md, from the project root.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 19 venv/bin/python sprint/a32/check.py
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 192
pi = A.pi()
T = pi / 2
p = 1 / T
m = A(10)**24
sqrtm = A(10)**12
k = A(64)
h = A("2e-8")
v0 = A("6e-5")
b0, b1 = A("2.11357e-11"), A("2e-10")
r0, r1 = A("4.59e-6"), A("1.415e-5")
tau = A(446)


def gamma_checks():
    assert 5*8 / (2*62*A(31).sqrt()) < A(".07")
    assert pi**2 / 18 < A(".55")
    assert A("2.2")+2*T**3/3 < 5
    assert (1-T/2) > 0 and T/2-1-(T/2).log() > A(".02")
    assert m.log()+1-A(".02")*(m-1) < A(".01").log()
    assert k.sqrt()*(-k).exp()*k**63/A.fac_ui(63) > A(".39")
    assert 1/(2*(1-1/k.sqrt())) < A(".58")
    assert A(".39")*A("-.58").exp() > A(".2")
    assert k*h/8/A("1.98") < -A(".9").log()
    assert (v0**2+(v0+h)**2).sqrt() < A(".000085")
    assert 2*T*T/3+300*v0*(v0+2*k*h)+4000*A(".000085") < 2
    assert (2+38*(v0+2*k*h))/2 < A("1.1")
    assert (388+38*(1+2*k*h))/2 < 220
    assert T-38*(2*v0+h) > A("1.5")
    assert 3*A(16)**(A(1)/3)-2 > 5
    assert 16/(3*5*A(5).sqrt()) + 16/(3*k.sqrt()) < A("1.2")
    assert (-A(16)).exp()/2 < A(".001")
    assert pi/2**31*A(500).sqrt()*A("-.436").exp() < A(".001")
    mv3 = m*v0**3
    assert 100*(388/(6*mv3.sqrt())+(k/mv3)**(A(3)/2)/(3*k.sqrt())) < A(".014")
    assert (-mv3/10).exp()*10/mv3.sqrt() < A(".001")
    assert 2*pi*(2*m).sqrt()*(-A("1e-13")*m*v0).exp() < A(".001")
    assert (pi/A("1.1")).sqrt()-A("1.202") > A(".1")
    assert (pi/220).sqrt()-A(".016") > A(".1")
    assert A(".1")/(2*pi*A(2).sqrt()) > A(".001")
    assert 1000*sqrtm*(4+40*m)+40*m < m*m
    print("Gamma margins pass")


def slit_checks():
    assert pi*A(".318")/(2*(pi*A("4.0222")).cosh()**2) > b0
    assert 1/(2*(pi*A("3.7")).cosh()**2) < b1
    assert r0 < b0.sqrt() and b1.sqrt() < r1
    assert m*b0**2 > tau
    assert A("7.25")*r0 > 60*b1
    assert A("7.25")*r1+(4+tau.log()/2)/tau < A(".046")
    assert p*(1-b1) > A(".6366")
    alpha = 32/(A(10)**16*b0)
    kappa = 6*r1+alpha
    assert 3*r1+alpha < A(".0002")
    assert kappa < A(".000237")
    assert A("1.00001")+kappa < A("1.01")
    assert 2*A("5.1")/A("1.7")**2 < 4
    assert 6*A("5.1")/A("1.7")**3 < 7
    assert A(".55")*A(".6")**2+A("1.01")/(T-38*A(".6")*r1) < A(".85")
    assert 4*A(3).sqrt()*A(".85")**(A(3)/2)/3 < 2
    assert 6*m*m*(-m*b0*(r0-b1)).exp() < b0/100
    assert 2+20000*b1-A("2.55") < A("-.546")
    assert 2000*(4*b1+A("1.7")**2) < 5800
    assert 2*T**3/3+300*(2*b1+A("1.7")*r1) < A("2.6")
    assert A("2.6")*p/2 < A(".83")
    assert A(".83")*A("1.046") < A(".87") < A("5.1")/(2*A("1.7")**2)
    assert 32200*r1+kappa*kappa/(2*r0) < A(".5")
    assert kappa+124*b1 < A(".01")
    assert 1-1416*b1 > A(".99")
    assert A("2.01")**2*(1/(A("1.98")*tau)).exp() < A("4.1")
    assert 4/b0**2*(-A(".495")*A(".99")**2*tau).exp() < 1
    assert T*T+1317*r1/A(".6") < A("2.5")
    assert 1+(176+1240+38*A("2.02"))*b1 < A("2.5")
    print("Tilt and curvature margins pass")


def saddle_checks():
    mv = A(".6")*m*r0
    ell = 1/mv.sqrt()
    assert 2/(A("2.25")*tau) < A(".002")
    assert 4/mv < A(".002")
    assert m*r0**3 > A("9.6e7")
    assert 2*T**2/3+300*(A(".823e-8")+A("2.02")*b1)+4000*A(".00023")+A(".036")+36000*r1 < 4
    for J, mv3 in [(4,A(".6")**3*A("9.6e7")), (400,A("1e12"))]:
        assert 21*ell+30*ell**2+100*J/(6*mv3.sqrt()) < A(".015")
    assert 7*mv.sqrt()*(-A("2e-11")*mv).exp() < A(".0001")
    assert 32*pi*(2*m).sqrt()/b0**2*(-A(".13")*m).exp() < A(".0001")
    r = A(".0002")*mv.sqrt()
    assert 10/r*(-r*r/10).exp() < A(".0001")
    coeff = (A(".97")*(pi/A("1.25")).sqrt()-A(".016"))/(2*pi)
    assert coeff > A(".24")
    assert A(".52")/A(".24") < A("2.2")
    delta = A(".5")/sqrtm
    assert delta < A(".024")*b0
    assert (2*delta+delta**2).exp()/(1-A(".024")/A("1.5"))**2 < A("1.1")
    assert A("2.5")*(1+2*b1)+400*(A(".001")+delta) < 3
    assert 200*delta < A(".01")*A(".24")
    assert 16*delta < A("4e-10")*A(".24")
    shifted = A("1.1")*A(".375").exp()/pi*(pi/A(".09")).sqrt()
    assert shifted < A("3.02")
    assert 7*mv.sqrt()*(-A("1e-10")*mv).exp() < A(".0001")
    assert (1+2*b1).sqrt() < A("1.01")
    assert A("4.1")*(A("2.2")*(A("3.1")+A("1.01"))+1/tau.sqrt()) < 38
    assert A(64)/3*(32*r1/A("2.25")).sqrt() < A(".31")
    assert 38*A("-3.69").exp() < A(".95")
    print("Saddle and pole margins pass", coeff.str(12), shifted.str(12))


def endpoint(y, c, gain1, gain2, ratio):
    y, c = A(y), A(c)
    t = (-pi*y).exp()
    assert c < 1/pi-A("1.025")*y*y*t
    x = (y+t/2)/(1-2*y*t)
    assert x-1/(4*x) > A(ratio)
    b = pi*c/(2*(pi*y).cosh()**2)
    for m0, floor in [(m,gain1), (500*m,gain2)]:
        t0 = m0*b*b
        eta = A("7.25")*b.sqrt()+(4+t0.log()/2)/t0
        gain = (1-eta)*b/(2*A(2).log())
        assert gain > A(floor)
        print("Y", y.str(7), "n", (2*m0).str(5), "gain", gain.str(16))


if __name__ == "__main__":
    gamma_checks()
    slit_checks()
    saddle_checks()
    endpoint("4.0222", ".318", "1.5005e-11", "1.52450e-11", "3.96")
    endpoint("3.9541", ".31824", "2.3238e-11", "2.3404e-11", "3.891")
