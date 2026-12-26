"""Directed integer checks on constants for the crossing, a55/wide/notch.md."""
from shape import I, T, p, pi, chi, r, eps, lam, lo, hi, a, b, log, upper_exp_neg

# b above is an upper bound on rho. Use hi for the slope bound.
m = I(39*10**8)
A, L = I("1.42"), I("1.54")
vmin = I(".0021")
Y = I(".001")/a


def local():
    # Circle radius .8 about one. Lower bounds on sin(.8*pi) and cos(.8*T).
    def sine(t):
        return t-t**3/6
    assert pi*I("1.8")/sine(pi/5)+I("1.25") < 11
    assert I("2.25")*(T*I(".8")).sinh()/sine(T/5) < 12
    R = I(".74")
    assert R+I(".051") < I(".8")
    D4, Z4 = 7*pi**4/60, 16*T**5/5
    D5, Z5 = 264/R**4, 1440/R**5
    assert D4+p*Z4+I(".051")*(D5+p*Z5) < 300
    for radius, bound in [(".0251", "2.85"), (".05", "3.5")]:
        z = I(radius)
        assert 2*T**3/3+2*T**3*z+Z4*z*z/2+Z5*z**3/6 < I(bound)
    assert 8*I("3.4")*b < p
    print("Cauchy constants pass")


def descent():
    assert chi*L**2/2 < 1 and I("1.01")*b < eps
    assert I("1.01")-44*I("1.01")**2*hi > 1
    assert 1-lam-I(".5")-6*hi-I(".4")-44*hi > 0
    assert 1+lam+L**2*hi/2 < I("1.02")
    assert 2*L**2*hi < 1
    assert I(".5")-88*I("1.01")*hi/6 > I(".49")
    assert I(".001")+b/(4*I(".49")) < I(".002")
    assert 250+2*I("1.02")*19*2 < 328
    assert I(".31")-328*hi > I(".3") and I(".011")-328*hi > I(".008")
    assert (1/(1+I(".01")**2)-164*I("1.01")*hi)/2 > I(".31")*(1+I("1.01")*hi)
    assert I(".0012")+hi+I("2.04")*hi*6 < I(".0013")
    assert (T-I("3.5")*I(".05")-I(".015"))/2-328*hi > I(".65")
    assert (I(".011")-I(".0005"))*I(".13") > I(".0013")
    assert I(".0048")-I(".0013") > I(".0005")
    assert I("1.01")*hi**2+lam*hi+b**3 < I("1e-6")
    assert 7+38*I("2.04") < 87
    assert (6+38*I("2.04"))*hi+b/A < (I("2.5")-T*T)/2
    assert T*T+87*hi/I(".02") < I("2.5")
    assert I(".7")*T*T+87*hi/vmin < I("2.5")
    assert 1+88*I(".001")+6*hi+b/A+38*I("2.04")*hi < I("1.1")*I(".999")
    for height, bound in [("1.9", "-.60"), ("2.2", "-.77")]:
        y = I(height)
        cost = -log(y)+I("1.0001")*pi*(1+y*y).sqrt()/(pi*y).sinh()
        assert cost+I(".0012")+I("1.01")*lam*hi**2 < I(bound)
    assert I("2.2")/(1+I("2.2")**2)-8*I("1.01")*hi > I(".35")
    assert I("-.6")-I(".35")*p < log(T)-1-I(".200001")
    assert I("-.77") < log(T)-1-I(".200001")
    print("Descent and real minimum pass")


def boundary():
    v = I("1.4")*b
    assert I("1.4")*a > vmin and v < I(".01")
    assert I(".55")*I("1.4")**2+I("1.02")/(T-I("3.5")*v) < I("1.76")
    assert p-I("1.76")*hi > 1/I("1.58") and I("1.76")*hi < I(".5")*I(".01")**2
    assert 2*I("1.58")*(2*I("1.76")**3).sqrt()/3 < I("3.49")
    assert lam-I("3.49")*b > I(".46")*lam
    assert (1+r)**2*L**2*hi/I(".46")**2 < I(".001")
    power = m*lo*(I(".46")*lam-I(".002")*b)
    margin = power-log(10*m*m*10**6/a)
    assert margin > 0 and power > I("2.5")
    assert 1/(I("1.4")*b) > 4 and 3-b > I("1.4")
    print("Right and bank log margin", margin.display())


def windows():
    assert 2*Y**2 < A*A
    assert 88+300*p+24*hi+3/(A*A-Y**2) < 282
    assert 3*(L*hi)**2/(4*I(".95")**4) < I(".001")
    assert 2*chi+300*I("2.04")*hi+24*hi+I(".001") < I("1.67")
    assert b*(r+1+eps/A)+1/A < 1+r
    assert (1+2*L*L*hi)**2 < I("1.01")
    assert (1-Y**2/A**2).sqrt() > I(".88")
    assert ((1+r)/(r+I(".88")))**2 < I("1.19")
    assert I("1.19")*(I("2.01")*b+2/((r+I(".88"))*A)) < I("1.5")
    assert I("1.01")*(I("2.01")+4) < 7
    assert 1-88*I(".001")-6*hi > I(".9")
    assert 2/(lo*A**2) < I(".45")*m
    assert (2*eps**2/A**2).exp() < I("1.001")
    assert I(".45")*m*I(".0005")**2 > log(1000/lo)
    print("Window and derivative bounds pass")


def kernels():
    for v0, U, g, M in [(".999", I("1.5")/a, ".3", "9"),
                        (".5", I("1.5")/a, ".3", "9"),
                        (".05", I(7), ".3", "9"),
                        (".0021", I(7), ".65", "1.01")]:
        v, g, M = I(v0), I(g), I(M)
        R = (m*v).sqrt()
        cv = (m*v**3).sqrt()
        J = 282/cv
        if v0 == ".0021":
            J = I("1.67")/cv+300/m.sqrt()+300*(1/(m*v)+I("1e-6")/(m*v**3)).sqrt()
        assert I(".001")*R > 1
        assert I(".0005")*R*R > log(18*R*10**6)
        assert I(".2")*m > log(1000*m.sqrt()/lo*10**6)
        tail = (M+1)*upper_exp_neg(g*I("1e-6")*R*R)/(g*I(".001")*R)
        tail += M*upper_exp_neg(I("8e-7")*R*R)/(I("8e-5")*R)+I("2e-6")
        cost = U/(R*g)+J/(6*g*g)+tail
        pole = ((pi/g).sqrt()*(U/R+J/(12*g))+tail)/(2*pi)
        print(v0, "kernel", cost.display(), "pole", pole.display())
        assert cost < I(".80") and pole < I(".2")
        if v0 == ".999":
            assert cost < I(".07") and pole < I(".012")
    assert (pi/I(".55")).sqrt()-I(".07") > 2*pi*I(".365")
    assert (pi/I("1.25")).sqrt()-I(".80") > 2*pi*I(".12")
    assert I("1.001")*I("1.012")*(1+I("1.01")*hi).sqrt()/I(".365") < I("2.8")
    assert I("1.70")*I(".001")/I(".12") < I("2.8")
    assert ((pi/I(".3")).sqrt()+I(".80"))*I("1.001")/(I(".001")*pi*m.sqrt()*I(".12")) < I("2.8")
    assert I("1.001")/I("1.4") < I(".72")
    assert 1/(3*(I(2).sqrt()-1)) < I(".81") and I(".81")**25+I(".99") < 1
    print("Signed comparison passes")


if __name__ == "__main__":
    local()
    descent()
    boundary()
    windows()
    kernels()
