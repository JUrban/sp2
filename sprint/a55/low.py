"""Directed crossing audit for 15c0937. Run with -B and with assertions enabled."""
from bank import I, pi, ln2

p = 2/pi
T = pi/2
m = I(10**14)
l = I("1.36e-6")
h = I("7e-6")
rho = I(".00265")
v0 = I(".000699")
tau0 = I("184.9")
delta = I(".5")/m.sqrt()


def log(x):
    # Positive x, range reduction into (1/2, 2].
    k = 0
    while x > 2:
        x /= 2
        k += 1
    while x < 1:
        x *= 2
        k -= 1
    return x.log() + k*ln2


def check_parameters():
    assert pi*I(".3")/(2*(I("2.25")*pi).cosh()**2) > l
    assert 1/(2*(2*pi).cosh()**2) < h
    assert I(".6")*l.sqrt() > v0 and h.sqrt() < rho
    assert I("2.2")*rho < I(".009")
    assert m*l*l > tau0
    assert p*(1-h) > I(".6366")
    split = I("1.7e-6")
    for a,b in [(l,split),(split,h)]:
        tau = m*a*a
        loss = (5+log(tau)/2) / tau
        assert I("5.2")*b.sqrt()+650*b+loss < I(".05")
    # Real-axis cutoff, Taylor at zero, final quadratic minimum.
    assert -I("1.5")+44*I("1.5")**2*h+I("1.01") < 0
    r = I(".985")
    assert 1-r-(44*r*r+6*r)*h-I("5.2")*rho > 0
    assert I(88)*8/6+6*2 < 132
    assert 132+I("5.2")**2/2 < 150
    print("Low slit range and real minimum pass")


def check_left():
    d = 2*h
    assert pi.tanh()/2-8*d > I(".48")
    assert pi.tanh()-5*d > I(".98")
    # Large heights: Cauchy circle estimates on Z-i at all y >= 2.
    assert (1+I("1.25")/2)*3*2*(-pi*I("1.6")).exp()+I("1.25") < 2
    for j,c in [(1,17),(2,80),(3,626)]:
        k = (1,1,2,6)[j]
        assert I((0,8,38,300)[j])/I(".48") < c
        assert 2*k/(I(".4")**j*I(".98")) < c
    assert 88+626+3*17*80+2*17**3 < 15000
    assert 2+20000*h-4 < -I(".55")
    assert I("5.1")*I(".01")**2/(I("1.7")**2*h+I(".01")**2) > 4
    distance = (d*d+I(".01")**2).sqrt()
    assert T+38*distance < 2
    assert T-2*distance > I("1.5")
    assert 2*T**3/3+300*distance < I("5.60")
    assert 88+300/I("1.5")+6*I("5.60")/I("1.5")**2+2*(2/I("1.5"))**3 < 310
    assert I(310)*8/6 < 414
    assert I("5.1")/2 - I("2.55") > (414-500)*l
    assert I("1.7")*rho < I(".01")
    assert 12*(4*h+I("1.7")**2) < 35
    assert 2*T**3/3+300*d+300/I(".18")*I("1.7")**2*h < I("2.63")
    assert I("2.63")/pi < I(".84")
    assert 2+I("1.05")**3/2 < 3
    assert I(".84")*I("1.05") < I("5.1")/(2*I("1.7")**2)
    assert 414+70+3 < 500
    print("Displaced edge passes")


def check_other():
    assert 1-T**2*I(".1")**2/6 > I(".99")
    assert T/(3*I(".99")) < I(".55")
    assert I(".55")*I(".6")**2+I("1.01")/(T-38*I(".6")*rho) < I(".87")
    assert p-I(".87")*h > I(".5")
    assert 4*I(3).sqrt()*I(".87")*I(".87").sqrt()/3 < 2
    assert I(1).exp()*pi.sqrt()/(2*pi) < 1
    assert (4*h*h).exp()/2 < I(".51")
    assert m*l*l.sqrt() > 150000
    z = m*l*l.sqrt()*(I(".2")-rho)
    assert z > log(6*m*m/(I(".01")*l))
    print("Banks, cutoff and right edge pass")


def check_kernel():
    assert 88+300*p+500*h+7*rho < 400
    assert I(".1")*4000+6 > 400
    cauchy = (88+300*p)/I(".09")
    assert 2*T**2/3+300*I("2.02")*h+cauchy*I(".001")+24*h+7*rho < 6
    assert cauchy+30 < 4000
    assert 2*(1+2*h) < I("2.1")
    assert (10*pi).sqrt()*5 < 30
    r = (m*v0).sqrt()
    ell = 1/r
    error = 21*ell+30*ell*ell+100*(6+4000*v0)/(6*v0*r)
    assert error < I(".81")
    # Check upper bound prefactor exp(-z) < 1e-5, with z>=1 throughout.
    for prefactor, z in [
        (I("3.8")*r, I("5e-10")*m*v0),
        (10/(I(".001")*r), I("1e-7")*m*v0),
        (100*m.sqrt()/(l*l), I(".2")*m),
    ]:
        assert z > log(prefactor*10**5) and z > 1
    assert 2*I(1).exp()*(1+2*h+pi.sqrt()/2)*4*I("1.01") < 100
    assert 2/(I("2.25")*tau0) < I(".0049") and 4/(m*v0) < I(".0049")
    assert 1-3*I(".0049")/I(".2") > I(".92")
    K = (I(".92")*(pi/I("1.25")).sqrt()-I(".811"))/(2*pi)
    assert K > I(".09") and I(".52")/I(".09") < 6
    print("Kernel cubic cost <=", error.display(), "normalized K >=", K.display())


def check_reconstruction():
    assert 1-(176+10)*h > I(".99")
    c = I("2.015")
    assert c*c*(1/(c*c*I(".495")*tau0)).exp() < I("4.1")
    assert log(4/l**2) < I(".495")*I(".985")**2*tau0
    assert delta < I(".037")*l
    assert I(".75")+delta < 1-I(".24")
    assert (2*delta+delta**2).exp()/(1-I(".037")/I("1.5"))**2 < I("1.1")
    assert 18+38*p+124*h < 62
    assert I("2.5")*(1+2*h)+400*(I(".001")+delta) < 3
    assert 200*delta+31*delta**2*10**6 < I(".0001")*I(".24")
    assert 16*delta < I(".0001")*I(".24")
    c = I("1.1")*I(".375").exp()*(pi/I(".09")).sqrt()/pi
    assert c < I("3.02")
    assert I("4e-10")*m*v0 > log(4*(m*v0).sqrt()*10**4)
    assert (1+2*h).sqrt() < I("1.01")
    assert I("4.1")*(6*I("4.21")+1/tau0.sqrt()) < 105
    assert 105*I(-5).exp() < I(".71")
    assert 1/(3*(I(2).sqrt()-1)) < I(".81")
    assert I(".81")**10 + I(".71") < 1
    assert 2*(-2/m).exp() > 1
    print("Reconstruction passes, normalized small-height cost <=", c.display())


def samples():
    for Y,c,ratio in [("2.2238",".31406243","2.1215"), ("2.237",".313","2.135")]:
        y = I(Y)
        t = (-pi*y).exp()
        x = (y+t/2)/(1-2*y*t)
        assert x-1/(4*x) > I(ratio)
        b = pi*I(c)/(2*(pi*y).cosh()**2)
        for k in (14,15,16,20):
            tau = 10**k*b*b
            eta = I("5.2")*b.sqrt()+650*b+(5+log(tau)/2)/tau
            print("Y",Y,"m 1e"+str(k),"gain",((1-eta)*b/(2*ln2)).display(22))


if __name__ == "__main__":
    check_parameters()
    check_left()
    check_other()
    check_kernel()
    check_reconstruction()
    samples()
