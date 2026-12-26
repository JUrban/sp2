"""Directed margins at m >= 10^12, tau >= 4.45 for crossing.md."""
from low import I, T, p, pi, l, h, rho, v0, log, ln2
from envelope import M

tau = I("4.45")
right = M.sqrt().sqrt()*tau.sqrt().sqrt()**3
mv = I(".6")*M.sqrt().sqrt()**3*tau.sqrt().sqrt()
mv3 = I(".6")**3*right
delta = I(".5")/M.sqrt()
K = I("4.44")
u = I("1.85")
quota = I("1.8")
kappa = I("3.65")


def eta(b,m):
    t = m*b*b
    return kappa*b.sqrt()+112*b+(I("3.35")+log(t)/2)/t


def parameters():
    assert 3*K*2/u**3 < 7 and 2*K/u**2 < 4
    assert I("1.25") * rho < I(".009")
    assert kappa*rho+112*h+(I("3.35")+log(tau)/2)/tau < I(".94")
    assert 1-I("1.01")+44*I("1.01")**2*h < 0
    assert 1-I(".98")-50*h-kappa*rho > 0
    assert I(88)/6*I("1.01")**3 + kappa**2/2 < 22
    assert I(10**14)*l*l > tau
    assert 3*I(10**12)*l*l > tau


def boundaries():
    # The left edge.
    d = 2*h
    assert K/(1+u*u*h/I(".01")**2) > I("3.581")
    assert 2+20000*h-I("3.581") < -I("1.44")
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
    assert 2+I(".5")+I(".94") < 4
    assert 42+44+4 == 90
    # The right edge.
    assert p-I(".87")*h > 1/I("1.58")
    assert I(".87")*h < I(".5")*I(".01")**2
    excess = 2*I(2).sqrt()*I("1.58")/3*I(".87")*I(".87").sqrt()
    assert excess < I("1.21")
    assert right*(I(".04")-I("1.44")*rho) > log(6*M*M/(I(".001")*l))
    assert (4*h*h).exp()/2 < I(".501")
    print("Right-edge excess", excess.display())


def kernel():
    assert I(".31")-327*h > I(".3")
    assert (1/(1+I(".01")**2)-164*2*h)/2 > (1+2*h)*I(".31")
    assert (pi/I(".3")).sqrt()/I(".6") < 6
    r = mv.sqrt()
    assert 2*T*T/3+300*I("2.02")*h+24*h+7*rho < I("1.7")
    assert 42/I(".4")**3+72*p/I(".4")**4 < 2500
    err = 7/r+6/r**2+(I("1.7")/mv3.sqrt()+300*I("1.01")/M.sqrt()+
                     2500*(1/mv+I("1e-6")/mv3).sqrt())/I(".54")
    assert err < I(".365")
    assert (1+88*I(".001")+10*h+I("2.02")*h*38)/(2*I(".999")) < I(".55")
    assert 1-5*10**6/mv > I(".994")
    assert 1-5/(I(".999")*I("1.99")**2*tau) > I(".71")
    assert I(".3")*I(".001")**2 > I(".0005")*I(".01")**2
    assert I("5e-8")*r*r > log(4*r*10**5)
    assert I("3e-7")*r*r > log(10/(I(".001")*r)*10**5)
    assert I(".2")*M > log(100*M.sqrt()/l**2*10**5)
    left_floor = (I(".71")*(pi/I(".55")).sqrt()-I(".366"))/(2*pi)
    right_floor = (I(".994")*(pi/I("1.25")).sqrt()-I(".366"))/(2*pi)
    assert left_floor > I(".19") and right_floor > I(".19")
    assert I(".502")/I(".19") < I("2.65")
    print("Kernel cost", err.display())
    print("Kernel coefficient floors", left_floor.display(), right_floor.display())


def reconstruction():
    assert 1-88*I(".001")-10*h > I(".9")
    c = I("2.02")
    assert c*c*(1/(c*c*I(".45")*tau)).exp() < I("4.62")
    assert log(4/l**2) < I(".45")*M*I(".001")**2
    assert I(".5")/tau.sqrt() < I(".238")
    assert I(".75")+delta < 1-I(".24")
    assert (2*delta+delta**2).exp()/(1-I(".238")/I("1.99"))**2 < I("1.30")
    assert I("2.5")*(1+2*h)+400*(I(".001")+delta) < 3
    assert 88+300*p+500*h+7*rho < 280
    assert 140*delta+31*delta**2*10**6 < I(".001")*I(".24")
    assert 140*delta+31*delta**2*10**4 < I(".0003")*I(".24")
    assert 16*delta < I(".0003")*I(".24")
    mass = (pi/I(".299")).sqrt()
    integral = (1+2*h).sqrt()*log(mass+(1+mass*mass).sqrt())
    c = I("1.30")*I(".375").exp()*integral/pi
    assert c < I("1.14")
    assert I("2e-8")*mv > log(4*mv.sqrt()*250)
    coeff = I("4.62")*(I("2.65")*I("2.16")+I(".502")/tau.sqrt())
    assert coeff < 28
    assert 28*I("-3.35").exp() < I(".99")
    assert I(".81")**25 + I(".99") < 1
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
        assert M*b*b > tau if y < I("2.19") else 2*M*b*b > tau
        print("Y",Y,"ratio", (x-1/(4*x)).display(), "b",b.display(15))
        for m in (10**12,12*10**11,2*10**12,10**13,10**14,10**15,10**16):
            if m*b*b < tau:
                continue
            assert m*b*b > tau
            gain = (1-eta(b,m))*b/(2*ln2)
            print("m",m,"gain",gain.display(16))


if __name__ == "__main__":
    parameters()
    boundaries()
    kernel()
    reconstruction()
    samples()
