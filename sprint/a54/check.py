"""Exact scalar and symbolic checks for the uniform and finite extensions."""
from fractions import Fraction as Q
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_interval(x):
    """Enclose exp(x) for rational 0 <= x <= 80 via a geometric tail."""
    x = Q(x)
    assert 0 <= x <= 80
    term = total = Q(1)
    for i in range(1, 161):
        term *= x/i
        total += term
    return total, total + term*x/(161-x)


def lo(x):
    return exp_interval(x)[0]


def hi(x):
    return exp_interval(x)[1]


def symbolic():
    g, z, w, d = sp.symbols("g z w d")
    u = g-z/2
    lam = sp.Rational(1, 2)-w
    t = g+z/2
    ratio = (z+w)*(z+2*w)/((2*lam+z)*(2*lam+z+w))
    ratio *= (2*lam+t)/(lam+w+t)*u/(lam+u-w)
    for a in (g-d, g+d):
        ratio *= (lam+t-a)/(t-a+w)
    f = (z+w)/(z+2*w)/(1-4*d**2/(z+2*w)**2)
    f *= ((1+z-2*w)**2-4*d**2)/((1+z-2*w)*(1+z-w))
    f *= (1-2*w+z+u)/(lam+w+z+u)*u/(lam-w+u)
    assert sp.cancel(ratio-f) == 0
    right = sp.cancel(f.subs({w: 0, d: 0}))
    a = z/(1+2*z)
    W = a*a/right + 2*a*(1-a) + (1-a)**2*right
    sigma2 = 4*g*(1+g)/(1+2*g)**2
    x = (1+2*g+z)/(2+2*g+z)*(2*g-z)/(1+2*g-z)*(1+g)/g
    assert sp.cancel(W-sigma2*(1+x)**2/(4*x)) == 0
    s, r = sp.symbols("s r")
    assert sp.cancel(((1/r**2+1/r)**2/(1-s)*r**3/(1+r**2)).subs(
        s, 2*r/(1+r**2))-(1+r)**2/(r*(1-r)**2)) == 0
    # Uniform law, Jacobi recurrence and discrete energy.
    left, right, y, v, t = sp.symbols("left right y v t")
    def energy(a, u, v):
        return a**2*(u**2+v**2)-t*a*u*v
    assert sp.cancel(energy(right, y, (t*y-left*v)/right)
                     -energy(left, v, y)-(right**2-left**2)*y**2) == 0
    print("PASS product factorization, row sum, quotient, energy")


w = Q("1e-8")
mu = Q("5e-7")
glo, ghi = Q(".060"), Q(".078")


def ends():
    rmin, rmax = Q(".23"), Q(".27")
    assert rmin**2 < glo/(1+glo)
    assert rmax**2 > ghi/(1+ghi)
    assert (1-2*w)*(1-4*w)*Q("1.00000004")**2 > 1
    assert 4*ghi*(1+ghi)/(1+2*ghi)**2 < Q(".253")
    assert Q(".253")*Q("1.00000004")**2 < Q(".51")**2
    g = Q(".06126")
    assert 4*g*(1+g)/(1+2*g)**2*Q("1.00000004")**2 < Q(".5")**2
    assert (1+2*ghi-2*w)/ghi/rmax > 50
    assert (1+2*ghi-2*w)/ghi*rmin > 1
    assert (1-2*w)**2 > Q(".99")
    assert Q(".99")/2*Q(".029")/Q(".58")*50 > 1
    assert 3*(1+1/rmin)**2 < 108
    assert Q(".58")/Q(".029") <= 20
    assert 2*108+2*2*20 < 300
    # Low rows.
    g = Q(".05999")
    z = Q(".060")
    assert 1-z/(2*g) > Q(".499")
    x = Q(".499")
    assert Q(".253")*(1+x)**2/(4*x) < Q(".286")
    assert (1+ghi+z/2)/(Q(".5")+ghi+z/2)*(g-z/2)/(Q(".5")+g-z/2) > Q(".1")
    assert (1-w/(1-w))*(1-w*w/(1-2*w)**2) > Q(".9999999")
    assert (1-2*w)*Q(".9999999")*Q(".9999") > Q(".9998")
    assert 1/(1-4*w) < Q("1.0001")
    assert (1+3*w)**2/Q(".9998") < Q("1.001")
    assert Q(".0001")**2*(1+3*w)**2/(Q(".49")*Q(".1")) < Q(".000001")
    assert Q("1.001")*Q(".286")+6*w+Q(".000001") < Q(".30")
    assert 6*mu < Q(".002")
    b = Q("6.75")*Q(".30")**2*Q("1.30")
    assert 50*b**50 < Q(".000375") and 51*b < 50
    assert 1-Q(".000375")*(300+Q(".30")) > Q(".85")
    assert (lo(3)/Q("13.5"))**50 > 50
    # High rows.
    z = 2*glo-Q(".0042")
    assert 1/(1-4*w*w/z**2) < Q("1.000001")
    assert (1+z)/(Q(".5")+z) < Q("1.813")
    assert Q("1.000001")*Q("1.813")*(Q(".0042")+w)/(1-4*w) < Q(".0077")
    assert (z-w)/(1+2*z) > Q(".093")
    assert Q(".093")**2 > Q("1.1")*Q(".0077")
    assert 120*mu+2*w < Q(".0002")
    assert Q("1.1")**57 > hi(4)
    print("PASS root bracket, low and high inequalities")


def middle():
    # Input and output widths, relative slopes.
    assert 6*mu+w < Q(".0002")
    assert 1/(Q(".0038")-Q(".0002")-6*w) < 280
    assert 1/(Q(".056")-Q(".0002")-6*w) < 18
    assert 280+6*18+9*2 < 410
    # Large row sums in modulus.
    R = 34*2*mu
    assert 1/(1-410*R)-1 < Q(".0143")
    assert 410/(1-410*R)**2 < 425
    assert Q(".060")-Q(".0143")-Q("1.015")*Q(".015") > Q(1,33)
    assert Q("1.015")**2*33 < 34
    assert Q("1.015")**2*33*425 < 15000
    assert 15000*2*mu <= Q(".015")
    # Small row sums.
    assert 1/(1-410*16*2*mu)-1 < Q(".0067")
    assert max(Q(".060")+Q(".0067"),Q("1.007")/16)/Q(".94") < Q(".071")
    assert 1/(1-410*8*mu) < Q("1.002")
    assert Q("1.002")/Q(".94") < Q("1.066")
    assert Q(".071")*Q("6.75")*Q("1.066")**2*hi(".60") < 1
    print("PASS middle shifts, Taylor norms and signs")


def residual():
    alpha, z = Q(".0002"), Q(".056")
    top = (1+ghi)/(1+ghi+z/2)*(Q(".5")+glo+z/2)/(Q(".5")+glo-z/2)*(ghi-z/2)/ghi
    assert top < Q(".691")
    assert 1+(alpha+2*w)/(Q(".5")-2*w) < Q("1.0005")
    assert top*Q("1.0005")/(1-4*w)**2 < Q(".70")
    assert 2*Q("1.00000004")*glo/(glo-alpha) < Q("2.0068")
    assert 1-2*w/(1+glo) > Q(".9999")
    assert Q("3.00000008")*glo/(glo-w) < Q("3.1")
    def step(v):
        return Q("2.0068")-Q(".9999")/v
    v = Q("3.1")
    for j in range(3,51):
        v = step(v)
        assert 0 < v < 4
    assert v < Q("1.095") and step(Q("1.095")) < Q("1.095")
    assert 20*4**49 < lo(80)
    assert Q(".99")**2*Q(".0018")/Q(".6")*lo(6) > 1
    assert 8 < lo(6)
    assert 2*10**20 < lo(50)
    assert Q("1.095")/Q(".23") < 5
    assert 1/(Q(".70")*Q(".23")**2) < 28
    assert 4*5*5*28*2 < lo(20)
    assert Q("1.095")**2*Q(".70")*hi(".16") < 1
    assert 150*w+22*mu < Q(".08")*(alpha-w)
    assert 2 < lo(1)
    print("PASS truncation ratios, transfer, residual")


def quotient():
    assert 1+w/(Q(".5")-2*w) < Q("1.000001")
    assert 1-2*w > Q(".999999")
    assert 1-Q(".00000004")*Q(".51")/Q(".49") > Q(".999999")
    assert Q("1.000001")**2*Q("1.27")**2/(Q(".999999")**2*Q(".23")*Q(".73")**2) < 14
    assert lo(21) > 100
    assert 14*Q("1.01")/Q(".85") < 17 < lo(3)
    assert Q(".08")*50-1 >= 3
    print("PASS quotient and floor, n >= 100000000, saving 1/4000000")


if __name__ == "__main__":
    symbolic()
    ends()
    middle()
    residual()
    quotient()
