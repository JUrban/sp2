"""Directed margins at m >= 2*10^12, tau >= 5.5 for crossing.md."""
from low import I, T, p, pi, l, h, rho, v0, log, ln2
from envelope import M

tau = I("5.5")
delta = I(".5")/M.sqrt()
K = I("4.44")
u = I("1.85")
quota = I("1.8")
kappa = I("3.65")


def eta(b,m):
    t = m*b*b
    return kappa*b.sqrt()+112*b+(4+log(t)/2)/t


def parameters():
    assert 3*K*2/u**3 < 7 and 2*K/u**2 < 4
    assert I("1.25") * rho < I(".009")
    assert kappa*rho+112*h+(4+log(tau)/2)/tau < I(".9")
    assert 1-I("1.01")+44*I("1.01")**2*h < 0
    assert 1-I(".98")-50*h-kappa*rho > 0
    assert I(88)/6*I("1.01")**3 + kappa**2/2 < 22
    assert I(10**14)*l*l > tau
    assert 3*I(10**12)*l*l > tau


def boundaries():
    # The left edge.
    d = 2*h
    assert K/(1+u*u*h/I(".01")**2) > I("3.55")
    assert 2+20000*h-I("3.55") < -I("1.4")
    assert K*quota/(u*u+quota) > I("1.5")
    assert 414*h+24*(4*h*h+I(".01")**2) < I(".01")
    r = (quota*h + d*d).sqrt()
    assert r < I(".00356")
    assert 7*6/I(".4")**3 < 657 and 3*24/I(".4")**4 < 2813
    assert pi*pi/3+657*r < 6
    assert 2*T**3+2813*r < 18
    assert 2*T**3/3+18*r < I("2.65")
    assert 6+18/I("1.5")+6*I("2.65")/I("1.5")**2+2*(2/I("1.5"))**3 < 31
    assert I(31)*8/6 < 42
    assert 24*(4*h+quota) < 44
    assert 2*T**3/3+300*d+2813*quota*h/2 < I("2.63")
    assert I("2.63")/pi < I(".84") < K/(u**2+quota)
    assert 2+I(".5")+I(".9") < 4
    assert 42+44+4 == 90
    # The right edge.
    assert p-I(".87")*h > 1/I("1.58")
    assert I(".87")*h < I(".5")*I(".01")**2
    excess = 2*I(2).sqrt()*I("1.58")/3*I(".87")*I(".87").sqrt()
    assert excess < I("1.21")
    assert M*l*l.sqrt()*(I(".04")-I("1.4")*rho) > log(6*M*M/(I(".001")*l))
    assert (4*h*h).exp()/2 < I(".501")
    print("Right-edge excess", excess.display())


def kernel():
    assert I(".31")-327*h > I(".3")
    assert (1/(1+I(".01")**2)-164*2*h)/2 > (1+2*h)*I(".31")
    assert (pi/I(".3")).sqrt()/I(".6") < 6
    r = (M*v0).sqrt()
    err = 7/r+6/r**2+(6+4000*v0)/(I(".54")*r*v0)
    far = 7/r+6/r**2+400/(I(".54")*(M*I(".1")**3).sqrt())
    assert err < I(".625") and far < I(".018")
    assert 1-5*400/(M*v0) > I(".999")
    assert 1-5/(I(".95")*I("1.99")**2*tau) > I(".75")
    assert I(".3")*I(".001")**2 > I(".0005")*I(".01")**2
    assert I("5e-8")*r*r > log(4*r*10**5)
    assert I("3e-7")*r*r > log(10/(I(".001")*r)*10**5)
    assert I(".2")*M > log(100*M.sqrt()/l**2*10**5)
    near_floor = (I(".999")*(pi/I("1.25")).sqrt()-I(".626"))/(2*pi)
    far_floor = (I(".75")*(pi/I("1.25")).sqrt()-I(".019"))/(2*pi)
    assert near_floor > I(".15") and far_floor > I(".15")
    assert I(".502")/I(".15") < I("3.35")
    print("Kernel costs", err.display(), far.display())
    print("Kernel coefficient floors", near_floor.display(), far_floor.display())


def reconstruction():
    assert 1-88*I(".001")-10*h > I(".9")
    c = I("2.02")
    assert c*c*(1/(c*c*I(".45")*tau)).exp() < I("4.52")
    assert log(4/l**2) < I(".45")*M*I(".001")**2
    assert I(".5")/tau.sqrt() < I(".214")
    assert I(".75")+delta < 1-I(".24")
    assert (2*delta+delta**2).exp()/(1-I(".214")/I("1.99"))**2 < I("1.26")
    assert I("2.5")*(1+2*h)+400*(I(".001")+delta) < 3
    assert 200*delta+31*delta**2*10**6 < I(".001")*I(".24")
    assert 200*delta+31*delta**2*10**4 < I(".0003")*I(".24")
    assert 16*delta < I(".0003")*I(".24")
    c = I("1.26")*I(".375").exp()*(pi/I(".299")).sqrt()/pi
    assert c < I("1.90")
    assert I("2e-8")*M*v0 > log(4*(M*v0).sqrt()*10**4)
    coeff = I("4.52")*(I("3.35")*I("2.92")+I(".502")/tau.sqrt())
    assert coeff < 46
    assert 46*I(-4).exp() < I(".85")
    assert I(".81")**10 + I(".85") < 1
    print("Reconstruction coefficient", coeff.display())


def samples():
    for Y,c,ratio in [("2.17363",".31354298","2.070"), ("2.18727",".31368981","2.084"),
                       ("2.2068",".3133","2.104"), ("2.2238",".31406243","2.1215")]:
        y = I(Y)
        t = (-pi*y).exp()
        x = (y+t/2)/(1-2*y*t)
        assert x-1/(4*x) > I(ratio)
        if c == ".3133":
            lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                              -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
            assert lower > I(c)
        b = pi*I(c)/(2*(pi*y).cosh()**2)
        assert M*b*b > tau
        print("Y",Y,"ratio", (x-1/(4*x)).display(), "b",b.display(15))
        for m in (2*10**12,10**13,10**14,10**15,10**16):
            gain = (1-eta(b,m))*b/(2*ln2)
            print("m",m,"gain",gain.display(16))


if __name__ == "__main__":
    parameters()
    boundaries()
    kernel()
    reconstruction()
    samples()
