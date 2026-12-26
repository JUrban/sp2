"""Directed wide-contour margins at m >= 5*10^10, d=A*b, 3 <= A <= 34."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"product"))
from scalar import I,pi,log,log2,sq

m = I(5*10**10)
T,p = pi/2,2/pi
l,b = I("2.26742e-6"),I("2.46902e-6")
rho = b.sqrt()
d = 34*b
dmin = 3*l
lam = I(".008")
K = I(".88")  # coefficient and pole scale
t0 = I("1.15")
tau = I(284)
ms = m.sqrt()
v0 = I(".0021")
delta = I(".5")/ms


def parameters():
    assert d < I(".000084") and rho < I(".001572")
    assert pi*d/(1-sq(pi*d)/2) < I(".001") < (pi*I("1.5")).tanh()
    assert p*(1-b) > I(".6366")
    kappa = lam + 34*d.sqrt()
    assert kappa < I(".32")
    assert 4*K*K*34*d*d.sqrt() + 1+lam < I("1.01")
    assert 16*K*K*34*d*d.sqrt() < 1
    assert 2*d/K < I(".0002")
    assert 6*d.sqrt()/(K*K)<I(".072")
    assert 1-I("1.01")+44*I("1.01")**2*b < 0
    assert 1-I(".65")-50*b-kappa>0
    assert 88*I("1.01")**3/6 < 16
    assert p-38*d > I(".5")
    assert 2*I("1.01")*19*2 < 77
    assert I(".011")-327*b>I(".008") and I(".31")-327*b>I(".3")
    assert (1/(1+I(".01")**2)-164*d)/2>I(".31")*(1+d)
    assert (I(".5")-164*d)/2>I(".011")*(1+d)
    assert log(2)/2-26*d>I(".011")*(1+d)
    assert I(".0012")+b+I("2.02")*b*6<I(".0013")
    assert I(".011")*I(".13")-I(".0013")>I(".13")/2000
    assert I(".0048")>I(".0013")+(1+d)/2000
    assert 1+88*d+6*b+I(".0002")+38*I("2.02")*b<I("2.5")
    assert I(".0002")+(6+38*I("2.02"))*b<(I("2.5")-T*T)/2
    assert 7+38*I("2.02") < 87 and I(".7")*T*T+87*b/v0<I("2.5")
    assert 87*b/I(".02") < I("2.5")-T*T
    assert 88+300*p+500*b+I(".072") < 280
    assert 18+38*p+120*b+I(".0002") < 62
    assert 7+8+I(".0012")/I(".05")+kappa*b < 16
    assert b*d+lam*b*(1+d)+K*d**2<I("1e-6")
    assert 1+d<I("1.0001") and I("2.2")/(1+I("2.2")**2)-8*d>I(".35")


def series():
    # Bound D', Z on |w-1| <= .8 and fifth derivatives closer to 1.
    z = I(".8")
    sinsmall = pi/5
    assert 1/z+pi*(1+z)/(sinsmall-sinsmall**3/6)<11
    t = T*z
    assert (1+z)/z*t.sinh()/(1-t*t/2+t**4/24-t**6/720)<12
    radius = I(".77")
    D4,Z4 = 7*pi**4/60,16*T**5/5
    for s,R in [(I(".0251"),radius),(I(".05"),I(".74"))]:
        assert s+R < z
        D3change = D4*s+24*11/R**4*s*s/2
        Z3change = Z4*s+120*12/R**5*s*s/2
        Z3 = 2*T**3+Z3change
        Z2 = 2*T**3/3+Z3*s
        if s < I(".03"):
            assert pi*pi/3+D3change < 4
            assert Z3change < 2*T**3
            assert Z3 < I("10.3") and Z2 < I("2.85")
            assert Z4+120*12/R**5*s < 166
            assert T+Z2*s < I("1.65") and T-I("1.65")*s>I("1.5")
            assert (4+3*I("1.65")*I("2.85")/I("1.5")**2)/6<I("1.8")
        else:
            assert Z2 < I("3.5")


def displaced():
    assert pi.tanh()/2-8*d>I(".48")
    assert pi.tanh()-5*d>I(".98")
    assert 88+626+3*17*80+2*17**3<15000
    y0 = I(".025")
    # For 3 <= A <= 34, replace d by A*b_max first and use convexity of
    # .5 + 2500*d + 1/A - K + K^3*d/y0^2.
    for A in (3,34):
        assert I(".5")+2500*A*b+I(1)/A-K+K**3*A*b/sq(y0)<0
    assert (d*d+y0*y0).sqrt()<I(".0251")
    assert 2*I(3)/I(".48")**2<32
    assert I("1.8")*d+16*(d*d+y0*y0)/3+I(".5") < K*t0/(K*K+t0)
    assert (2*T**3/3+I("10.3")*d+83*t0*d)/pi < I(".83")
    c = I(".83")
    # K >= (c+16b - (c^2/2)t)(K^2+t) by the concave quadratic maximum.
    assert c*t0<1
    assert sq(c+16*b+c*c*K*K/2)/(2*c*c)<K
    assert I("1.8")+I(".5")+16*b < I("2.4")


def right():
    assert I("1.4")*l.sqrt() > v0
    assert I("1.4")*rho < I(".01")
    assert I(".55")*I("1.4")**2+I("1.01")/(T-38*I("1.4")*rho)<I("1.76")
    assert p-I("1.76")*b > 1/I("1.58")
    assert I("1.76")*b < I(".5")*I(".01")**2
    cost = 2*I(2).sqrt()/3*I("1.58")*I("1.76")*I("1.76").sqrt()
    assert cost < I("3.49")
    assert lam/rho-cost > I("1.5")
    assert I(".46")*lam/rho>I("1.5")
    assert 10**4+1<m**2
    assert (I("1.5")-34*rho)*m*l*l.sqrt() > log(10*m*m/(I(".001")*dmin))
    assert 2*(d*d).exp()<I("2.001")


def kernel():
    r = (m*v0).sqrt()
    assert (T-I("3.5")*I(".05")-I(".015"))/2-327*b>I(".65")
    assert 2*T*T/3+300*I("2.02")*b+24*b+I(".072") < I("1.75")
    assert (pi/I(".3")).sqrt()/I(".6") < 6
    for v,g in [(v0,I(".65")),(I(".05"),I(".3"))]:
        scaled = (I("1.75")/(m*v**3).sqrt()+300*I("1.01")/ms+
                   2500*(1/(m*v)+I("1e-6")/(m*v**3)).sqrt())
        err = 7/r+6/r**2+scaled/(6*g*g)
        assert err < I(".15")
        print("Kernel cubic comparison bound", err.display())
    assert I(".3")*I(".001")**2*r*r > log(4*r*10**5)
    assert I(".008")*I(".01")**2 > I(".3")*I(".001")**2
    assert I(".2")*m > log(100*ms/dmin**2*10**5)
    assert 1-5*10**6/r**2>I(".95")
    assert 1-5/(I(".999")*(2-I("1.01")/3)**2*tau)>I(".993")
    assert (I(".95")*(pi/I("1.25")).sqrt()-I(".151"))/(2*pi)>I(".20")
    assert (1+88*I(".001")+6*b+I(".0002")+38*I("2.02")*b)/(2*I(".999"))<I(".55")
    assert 7/(m*I(".999")).sqrt()+6/(m*I(".999"))+I(280)/(I(".54")*(m*I(".999")**3).sqrt())<I(".003")
    assert (I(".993")*(pi/I(".55")).sqrt()-I(".004"))/(2*pi)>I(".37")


def pole():
    assert 1-88*I(".001")-6*b-I(".0002") > I(".9")
    assert (1/(I("1.8")*tau)).exp()<I("1.003")
    assert I(".45")*I(".001")**2*m > log(1000/dmin**2)
    assert I(".5")/tau.sqrt()<I(".03")
    assert I(".75")+delta < 1-I(".24")
    assert (2*delta+delta**2).exp()/(1-I(".03")/(2-I("1.01")/3))**2<I("1.04")
    assert I("2.5")*(1+d)+280*(I(".001")+delta)<3
    assert 140*delta+31*delta**2*10**6<I(".002")*I(".24")
    assert 140*delta+31*delta**2*10**4<I(".002")*I(".24")
    assert 16*delta<I(".0002")*I(".24")
    L = (pi/I(".298")).sqrt()
    shift = I("1.04")*I(".375").exp()*(1+d).sqrt()*log(L+(1+L*L).sqrt())/pi
    print("Shift coefficient",shift.display())
    assert shift<I(".92")
    r = (m*v0).sqrt()
    assert I(".298")*I(".001")**2*m*v0>log(4*r*10**5)
    assert I(".006")*I(".01")**2>I(".298")*I(".001")**2
    assert (1+d).sqrt()<I("1.001")
    assert I("1.003")*(I(".93")+I("1.001"))/I(".37")<I("5.25")
    assert (I("1.003")*I(".93")+I(".001")*I("1.001"))/I(".20")<I("5.25")
    assert I("1.003")*I("2.002")*3/2<I("3.02")
    assert I("3.02")/tau.sqrt()+I("5.25")*I("2.002")<11
    assert 11*I("-2.41").exp()<I(".99")
    assert I(".81")**25+I(".99")<1


if __name__ == "__main__":
    for f in (parameters,series,displaced,right,kernel,pole):
        f()
        print(f.__name__,"PASS")
