"""Numerical audit of the effective conversion for the three-row input only.

Independent interval calculations. m in this file denotes the lower endpoint
of the applicable range. See conversion.md for the analytic reductions.
"""
from flint import arb as A, ctx
from math import factorial
from sys import argv

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 192
m = A(10**24)
pi = A.pi()
T = pi/2
p = 1/T
sharpen = "--sharper" in argv
Y = A("3.9365497" if sharpen else "3.93656")
c = A(".31824227" if sharpen else ".318242")
t = (-pi*Y).exp()
b = pi*c/(2*(pi*Y).cosh()**2)
r = b.sqrt()
tau = m*b*b
alpha = 32/(10**16*b)
kap = 6*r+alpha
eta = A("7.25")*r+(4+tau.log()/2)/tau
eps = A("1e-4")


def strip():
    assert 2+3*T<7
    for norm,limits in [(3,(8,38,300,2813)),(7,(18,88,657))]:
        for j,L in enumerate(limits,1):
            assert norm*factorial(j)/A(".4")**j < L
    assert 657+2813<4000
    assert p/25>A(".01") and T/pi.cosh()**2>A(".01")
    assert pi.cosh()<12 and pi**3/6>5 and pi**2/6<2
    assert (pi/4).cos()/(100*(pi/8).cosh())>A(".005")
    assert p-38*eps>A(".5")
    assert (A(".4")*(p-A(".038"))-4154*b)/2>A(".1")
    assert (A(".5")-164*eps-4154*b*(1+eps))/2>A(".1")*(1+eps)
    assert A(".002")-4154*b>A(".0019")
    assert ((1-p)**2/2)-9*A(".05")**2>A(".00005")
    assert 2*c/(pi*Y).cosh()+6*A("2.02")*b<A(".000025")
    y = A("3.5")
    assert (1+2*b)/y**2+pi*(1+y**2).sqrt()/(pi*y).sinh()<A(".084")
    assert -y.log()+(1+2*b)*A(".084")+c/(pi*Y).cosh()<A("-1.14")
    print("Analytic strip and descent constants verified")


def gamma():
    k = A(64)
    h = A("2e-8")
    # Dilation by [1,2], with an exact evaluation of the window moment.
    moment = A(3)/2
    integral = moment.gamma()*(32-moment).gamma()/A(factorial(31))
    cost = (4*pi**2/18+2*T**3/3)*8*integral/(2*pi)
    assert cost<A(".07")
    assert (1/m).exp()<2
    assert T/2-1-(T/2).log()>A(".02")
    assert m.log()+1-A(".02")*(m-1)<A("1e-4").log()
    assert k.sqrt()/(m*h)<A(".01")
    g_peak = k**63*(-k).exp()/A(factorial(63))
    g_min = g_peak*(-1/(2*(1-1/k.sqrt()))).exp()
    f_min = (-k/(m*h*h*A("1.98"))).exp()
    margin = g_min*k.sqrt()*f_min-cost-A("1e-4")
    assert margin>A(".1")
    assert pi*h/(2*pi)<1
    assert 1000*m.sqrt()*(4+40*m)+40*m<m*m

    # Gamma saddle. Bound M m^(-2/3) by minimization.
    v0 = A(".00006")
    d0 = v0+h
    assert k/(m*h*h)<1 and m*h**3>A("7.99")
    J = 2*T*T/3+300*v0*(v0+2*k*h)+4000*(v0*v0+d0*d0).sqrt()
    assert J<2 and T-38*(2*v0+h)>A("1.5")
    assert (J+38*(v0+2*k*h))/2<A("1.1")
    minimum = 3*A(16).root(3)-2
    assert minimum>5
    err_s = (2/(6*minimum**A("1.5"))+1/(3*k.sqrt()))*16
    assert err_s<A("1.2")
    tail_s = 4/k.sqrt()*(-k/4).exp()+pi*A(500).sqrt()*A("-.436").exp()/2**31
    assert tail_s<A(".001")
    assert (388+38*(1+2*k*h))/2<220
    mv3 = m*v0**3
    err_l = 100*(388/(6*mv3.sqrt())+(k/mv3)**A("1.5")/(3*k.sqrt()))
    tail_l = (10/mv3.sqrt()+2*pi*(2*m).sqrt())*(-mv3/1000).exp()
    assert err_l<A(".014") and tail_l<A(".001")
    for a0,err,tail in [(A("1.1"),err_s,tail_s),(220,err_l,tail_l)]:
        assert (pi/a0).sqrt()-err-tail>A(".1")
    assert A(".1")/(2*pi*A(2).sqrt())>A(".001")
    print("Gamma dilation margin",margin.str(12),"large-v cubic cost",err_l.str(12))


def bank_and_tilt():
    x = (Y+t/2)/(1-2*Y*t)
    ratio = x-1/(4*x)
    assert ratio>A("3.87317852" if sharpen else "3.87318899")
    assert 2*Y*t<1 and (pi/2+2*pi*Y*Y)*t<A(".001")
    # Uniform after division by Y^2*t^2.
    assert (2/Y+p/Y**2)*t+1/(2*Y**2)+2/(1-2*Y*t)<A("2.05")
    assert 1/pi-A("1.025")*Y**2*t-c > A("4.77e-9" if sharpen else "2.76e-7")
    if sharpen:
        assert A("3.6229895e-11")<b<A("3.6229896e-11")
    else:
        assert A("3.6227519e-11")<b<A("3.6227521e-11")
    assert p*(1-b)>A(".6366197") and tau>1312
    assert kap<A(".000237") and 7*r<eta<A(".006")
    assert p*(1-b)*(T+T*b-19*b*b)>1-14*b*b
    assert A("7.25")*r>60*b
    assert 1/(3*(A(2).sqrt()-1))<A(".81")
    assert A(".81")**m+A(".95")<1
    # Global U bounds, up to 1.1 for derivatives.
    M = (pi*Y).cosh()
    assert M>54000 and c/M<A("6e-6")
    u = (A("1.1")*pi).cosh()
    d = (1-u**2/M**2).sqrt()
    assert 2*u/(d*(1+d))<20
    assert 2/(d*(1+d))+kap<A("1.01")
    assert 2*A("5.1")/A("1.7")**2<4
    assert 6*A("5.1")/A("1.7")**3<7
    # At height one bound U'' by direct differentiation.
    d1 = pi.cosh()
    assert 2*pi*d1/(d*(1+d))+2*pi*d1**3*4/(M**2*d**3*(1+d)**2)<40
    print("Midline D",ratio.str(16),"b",b.str(16),"bank slack",(1/pi-A("1.025")*Y**2*t-c).str(10))


def left_and_right():
    # Normal jets of J at and near 1+iy.
    assert pi.tanh()/2-16*b>A(".48")
    assert A("1.25")+3*A("3.25")*(-A("1.6")*pi).exp()<2
    assert pi.tanh()-10*b>A(".98")
    for j,M,L in [(1,8,17),(2,38,80),(3,300,626)]:
        assert M/A(".48")<L and 2*factorial(j)/(A(".4")**j*A(".98"))<L
    assert (88+626+3*17*80+2*17**3)*8<20000*6
    assert 2+20000*b-A("2.55")<-A(".5")-eta
    assert 2000*(4*b+A("1.7")**2)<5800
    assert 2*T**3/3+300*(2*b+A("1.7")*r)<A("2.6")
    assert p*A("2.6")/2<A(".83")
    assert p*(1-b)*(T+2*T*b-76*b*b)>1+b-60*b*b
    assert (1+eta)*A(".83")<A(".87")<A("5.1")/(2*A("1.7")**2)
    assert 60+(1+eta)**3/2<62 and 20000+11600+62<32000
    assert 88*A(8)/6+40*2<200
    assert 32200*b+kap**2/2<r/2
    assert kap+124*b<A(".01") and 1-1416*b>A(".99")
    assert A("2.01")**2*(1/(A("1.98")*tau)).exp()<A("4.1")
    assert 4/b**2*(-A(".495")*A(".99")**2*tau).exp()<1
    v = A(".6")*r
    assert p-A(".85")*b>A(".5")
    assert (T*v).sin() > A(".99")*T*v
    assert T/(3*A(".99"))<A(".55")
    assert A(".55")*v**2+A("1.01")*b/(T-38*v)<A(".85")*b
    assert 4*A(3).sqrt()*A(".85")**A("1.5")/3<2
    assert (6*m*m).log()-m*(b*r-b*b)<(b/100).log()
    print("Left exponent and high-energy cutoff verified")


def localization():
    # All normalizations below keep the 2*pi in the contour measure.
    mv = A(".6")*r*m
    ell = 1/mv.sqrt()
    assert T*T+1317*b/(A(".6")*r)<A("2.5")
    assert 1+(176+1240+38*A("2.02"))*b<A("2.5")
    assert A(".036")+7*r+388<400
    assert A(".036")+7*r+2*T*T/3+300*(A(".823e-8")+A("2.02")*b)+4000*A(".00023")<4
    assert 2/(A("2.25")*tau)<A(".002") and 4/mv<A(".002")
    tail = 7/ell*(-A("2e-11")*mv).exp()
    tail += 32*pi*(2*m).sqrt()/b**2*(-A(".13")*m).exp()
    tail += 10*ell/A(".0002")*(-A("4e-9")*mv).exp()
    assert tail<A(".001")
    for J,v in [(4,A(".6")*r),(400,A(".0001"))]:
        err = 21*ell+30*ell*ell+100*J/(6*(m*v**3).sqrt())+tail
        assert err<A(".016")
    saddle = (A(".97")*(pi/A("1.25")).sqrt()-A(".016"))/(2*pi)
    assert saddle>A(".24")
    assert (2*b*2*b).exp()/2<A(".51")
    assert A(".52")/saddle<A("2.2")
    delta = A(".5")/m.sqrt()
    assert delta<A(".024")*b
    Wshift = (2*delta+delta**2).exp()/(1-delta/(A("1.5")*b))**2
    assert Wshift<A("1.1")
    assert A("2.5")*(1+2*b)+400*(A(".001")+delta)<3
    assert 200*delta<A(".01")*A(".24") and 16*delta<A("4e-10")*A(".24")
    pole = Wshift*A(".375").exp()*(pi/A(".09")).sqrt()/pi
    assert pole+tail<A("3.1")
    assert (1+2*b).sqrt()<A("1.01")
    coeff = A("4.1")*(A("2.2")*(A("3.1")+A("1.01"))+1/tau.sqrt())
    penalty = A(64)/3*(32*r/A("2.25")).sqrt()
    assert coeff<38 and penalty<A(".31")
    assert 38*A("-3.69").exp()<A(".95")
    print("Saddle and pole factors",saddle.str(10),pole.str(10),
          "reconstruction <=",(coeff*(-4+penalty).exp()).str(10))


def gains():
    targets = (("2.59820879e-11","2.61327787e-11","2.61332046e-11") if sharpen else
               ("2.59803659e-11","2.61310653e-11","2.61314913e-11"))
    for factor,target in zip((1,500,None),targets):
        e = A("7.25")*r
        if factor:
            t0 = factor*tau
            e += (4+t0.log()/2)/t0
        gain = (1-e)*b/(2*A(2).log())
        assert gain>A(target)
        print("n",2*factor*10**24 if factor else "infinity", "gamma gain",gain.str(17))
    for height,ratio,targets in [("3.93656","3.87318",("2.5691e-11","2.6100e-11")),
                                 ("3.94512","3.88175",("2.4303e-11","2.4734e-11"))]:
        y = A(height)
        z = (-pi*y).exp()
        x = (y+z/2)/(1-2*y*z)
        assert x-1/(4*x)>A(ratio)
        b0 = A(".318")*pi/(2*(pi*y).cosh()**2)
        assert p*(1-b0)>A(".6366197")
        for factor,target in zip((1,500),targets):
            t0 = factor*m*b0*b0
            e = 71*b0.sqrt()+(17+t0.log()/2)/t0
            assert (1-e)*b0/(2*A(2).log())>A(target)
    print("Earlier substitution arithmetic verified")


if __name__=="__main__":
    strip()
    gamma()
    bank_and_tilt()
    left_and_right()
    localization()
    gains()
