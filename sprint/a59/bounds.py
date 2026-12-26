"""Fixed point verification for the transfer to both crossing versions."""
from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parents[1] / "a52"))
from enclose import I, pi

if not __debug__:
    raise RuntimeError("Enable assertions.")

ln2 = I(2).log()
lo, hi = I("1.36e-6"), I("7e-6")


def log(x):
    k = 0
    while x > 2:
        x /= 2
        k += 1
    while x < 1:
        x *= 2
        k -= 1
    return x.log()+k*ln2


def geometry():
    y, Y = I("2.1736"), I("2.4")
    t, u = I(".0011"), I(".04")
    q = I(".99999")
    assert pi > I("3.14")
    assert (461/(pi*I(".01")).cosh())**2 > 460**2+1
    theta = pi*2*hi
    assert theta/(1-theta**2/2) < I(".00005") < (pi*I(".01")).tanh()
    assert (pi*I("1.95")).cosh() < I(461)/2
    assert (pi*I("1.5")).cosh() < 56
    assert (pi*I(".51")).cosh() < I("2.6")
    assert (I(461)/56)**2 > 65
    for z, goal in [(I("2.6"), 3), (I(56), 60)]:
        e = (z/461)**2
        assert z*(1+I("1.25")*e)/(1-e)**2/(1-e).sqrt() < goal
    assert (1-(pi*I(".0001"))**2/2)/I("1.072076") > I(".9")
    assert 2*(1-I(".72")**2) > I(".55")**2*(1+I(".72")**2)**2
    assert I(".55")**2+I(".194")**2 < I(".6")**2
    assert (-pi*y).exp() < t and (pi*y).tanh() > q
    assert (pi*Y).cosh()**2 > 483**2/I(".69")+1
    assert I(".6")/(pi*I(".69")*q) < I(".3")
    assert (I(".55")+2*I(".194"))*I(".3") < 1
    assert y/(Y**2+(Y**2+u**2)**2) > I(".05")
    assert (Y+t/2)/(1-2*Y*t) < I("2.42")
    assert (1-pi*(2*y*y+I(".5"))*t)*(1+1/(4*I("2.42")**2)) > 1
    assert pi**2*t*(1+t**2)/(1-t**2)**2 < I(".012")
    assert 2*t/(1-t*t) < y/Y**2
    assert 1/(Y*Y+I(".54")**2) > I(".007") > 2*pi*t/(1-t*t)
    assert 1/(y*y+I(".25")) < I(".202") and I(".202")*I("1.53") < I(".31")
    assert I(".54")**2+Y**2 < I("2.5")**2
    assert (2*u)**2+4*Y**2 < 5**2
    assert 1+5*t < y*(1-t)
    z = I(".202")*u/2
    assert (2*z).exp() < I("1.01") and (-2*z).exp() > I(".99")
    assert z.sinh()/z < I("1.00001")
    cost = 2*pi*t
    for a, b in [(5, 2), (1, 0)]:
        cost += (a*pi**2+2*b*pi)*a*t**2/(1-a*t)+((a*pi+b)*t/(1-a*t))**2
    cost += 2*pi*t**3*(1+3*pi*I("2.5"))/(1-t**2)**2
    assert cost < I(".008")
    B = y*y+I(".25")
    loss = I("1.00001")*((B+u*u)*(1+t*t)).sqrt()/((1-5*t)*B)
    assert loss < I(".451")
    assert I(".004")+I(".451")**2/(2*(1-(I(".451")*u)**2)) < I(".106")
    assert I(".106")*483/I(".312")/(pi*q)**2 < I("16.8")
    print("Curvature", cost.display(), "modulus loss", loss.display())


def packet():
    d, D = I("2.07"), I("2.105")
    assert d/(1+d*d).sqrt() > I(".9")
    assert (1+d*d).sqrt()-d < I(".23") and (1+D*D).sqrt() < I("2.331")
    assert d > 2*I("1.01")
    assert I("1.53")*I(".99")+1-D-I(".005") > 0
    assert I("1.53")*I(".99")+2-D-I(".01") > 0
    assert I("1.01")*I(".23") < I(".99")**2
    assert (D-1)/(2*I("1.998")*I(".25")) < I("1.2")
    assert 2*I(".99")*I(".9")*I("1.53") > 2*I("1.331")+I(".01")
    assert I("1.2")*I(".23") < (d-1-I(".005"))/2
    assert (1-hi)*2/pi > I(".6366")
    print("Packet comparison and gap pass")


def boundaries():
    # Bound the sum of high energies and subtracted term, four banks, four arcs.
    for m, tau, rate, debit, allowance in [
        (10**14, "184.9", ".2", "1", ".01"),
        (10**12, "4.45", ".04", "1.44", ".001")
    ]:
        power = (I(rate)-I(debit)*I(".00265"))*(I(m)*I(tau)**3).sqrt().sqrt()
        assert power > 8
        margin = power-log(10*m*m/(lo*I(allowance)))
        assert margin > 0
        print("m", m, "log savings on integrated boundaries", margin.display())


def gains(Y, coeff, D, targets):
    y, c = I(Y), I(coeff)
    t = (-pi*y).exp()
    A = (pi*y).cosh()
    x = (y+t/2)/(1-2*y*t)
    lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                     -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    b = pi*c*I("1.072076")/(2*A*A)
    assert 461 < A < 483 and I(".312") < c < I(".314")
    assert x-1/(4*x) > I(D) and lower > c
    assert lo < b < hi and b.sqrt() < I(".00265")
    print("Y", Y, "C_- slack", (lower-c).display(16), "b", b.display(17))
    assert 10**12*b*b > I("4.45")
    for m in [10**12, 2*10**12, 10**13, 10**14, 10**15, 10**16]:
        tau = m*b*b
        if m >= 10**14:
            eta = I("5.2")*b.sqrt()+650*b+(5+log(tau)/2)/tau
            gain = (1-eta)*b/(2*ln2)
            assert gain > I(targets.pop(0))/10**6
            print("  low.md", m, gain.display(16))
        eta = I("3.65")*b.sqrt()+112*b+(I("3.35")+log(tau)/2)/tau
        gain = (1-eta)*b/(2*ln2)
        assert 2*b < eta < I(".94")
        print("  a55", m, gain.display(16))


if __name__ == "__main__":
    geometry()
    packet()
    boundaries()
    gains("2.17363", ".3129091", "2.070", ["1.73963", "1.76087", "1.76330"])
    gains("2.18727", ".3130743", "2.084", ["1.59454", "1.61743", "1.62005"])
