"""Directed integer enclosures for the proof at commit 4620df8."""
import sys
from pathlib import Path
from polygon import terms, N, parameters

sys.path.append(str(Path(__file__).resolve().parents[2] / "a52"))
from enclose import I, pi

if not __debug__:
    raise RuntimeError("Enable assertions")

ln2 = I(2).log()
y = I("2.13758")
A = (pi*y).cosh()
c = I(".3124486")
slope = 1+I(4)*sum(d for _, _, d in terms)/N
b = pi*c*slope/(2*A*A)
top = I("2.4")
T = I(".001213")
q = I(".99999")
u = I(".04")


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
    t = (-pi*y).exp()
    x = (y+t/2)/(1-2*y*t)
    lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                     -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    assert 412 < A < 413
    assert t < T and (pi*y).tanh() > q
    assert 1-2*y*t > 0 and x-1/(4*x) > I("2.03300795") and lower > c
    assert pi > I("3.14")
    assert 2*(1-I(".73")**2) > I(".55")**2*(1+I(".73")**2)**2
    assert I(".55")**2+I(".2334")**2 < I(".6")**2
    assert (pi*top).cosh()**2 > A*A/I(".69")+1
    assert I(".6")/(pi*I(".69")*q) < I(".3")
    assert (I(".55")+2*I(".2334"))*I(".3") < 1
    print("A", A.display(14), "ratio", (x-1/(4*x)).display(14),
          "C_- minus c", (lower-c).display(18))


def off_axis():
    assert 2*T/(1-T*T) < y/top**2
    assert y/(top**2+(top**2+u**2)**2) > I(".05")
    assert pi**2*T*(1+T**2)/(1-T**2)**2 < I(".013")
    assert (top+T/2)/(1-2*top*T) < I("2.42")
    assert (1-pi*(2*y*y+I(".5"))*T)*(1+1/(4*I("2.42")**2)) > 1
    assert 1/(top*top+I(".54")**2) > 2*pi*T/(1-T*T)
    assert 1/(y*y+I(".25")) < I(".208") and I(".208")*I("1.48") < I(".31")
    assert I(".54")**2+top**2 < I("2.5")**2
    assert (2*u)**2+4*top**2 < 5**2
    assert 1+5*T < y*(1-T)
    z = I(".208")*u/2
    assert (2*z).exp() < I("1.01") and (-2*z).exp() > I(".99")
    assert z.sinh()/z < I("1.00001")
    cost = 2*pi*T
    cost += (5*pi*pi+4*pi)*5*T*T/(1-5*T) + ((5*pi+2)*T/(1-5*T))**2
    # Use (1-T)^2 here, as in the two-sided proof, for the log(1-xi) remainder.
    cost += 2*pi*pi*T*T/(1-T)**2
    cost += 2*pi*T**3*(1+3*pi*I("2.5"))/(1-T**2)**2
    assert cost < I(".009")
    B = y*y+I(".25")
    loss = I("1.00001")*((B+u*u)*(1+T*T)).sqrt()/((1-5*T)*B)
    assert loss < I(".46")
    assert I(".0045")+I(".46")**2/(2*(1-(I(".46")*u)**2)) < I(".111")
    multiplier = I(".111")*413/c/(pi*q)**2
    assert multiplier < I("14.9")
    print("Curvature", cost.display(14), "modulus loss", loss.display(14),
          "detour multiplier", multiplier.display(14))


def derivatives():
    assert c/A < I(".0012")
    theta = pi*I("14e-6")
    assert theta/(1-theta**2/2) < I(".00005") < (pi*I("1.5")).tanh()
    assert (I(412)/56)**2-1 > 49
    assert (pi*I("1.5")).cosh() < I("55.67")
    assert (pi*I(".51")).cosh() < I("2.6")
    e = (I("55.67")/412)**2
    M = (1+I("1.345")*e)/(1-e)**2/(1-e).sqrt()
    assert I("55.67")*M < 60 and I("2.6")*M < 3
    assert (pi*I("1.95")).cosh()/412 < I(".56")
    z = I(".56")
    assert z*(1+z*z).sqrt()/(1-z*z) < 1
    assert c/A*(1+(slope-1)/2) < I(".0012")
    h = I(".000006")
    assert 1/(A*A) < h and I("1.345")**2*h < 2
    # |R(1-kv^2)^2-1| <= h+(2+h)h for real v and |k|<1.
    err = (I("1.345")+3+h)*h/(1-h)**2/(1-h).sqrt()
    assert err < I(".001")
    assert (1-(pi*I(".0001"))**2/2)/slope > I(".9")
    print("Derivative bounds", (I("55.67")*M).display(), (I("2.6")*M).display(),
          "real error", err.display())


def crossing():
    m = I(10**12)
    tau = m*b*b
    assert I("1.36e-6") < b < I("7e-6") and b.sqrt() < I(".00265")
    assert 2/pi*(1-b) > I(".6366")
    assert tau > I("4.45")
    # Boundary comparison for all larger m follows by differentiation.
    assert I(".46")*I("1.25") > I(".57") > I(".04")
    debit = (I(".04")-I("1.44")*b.sqrt())*m*b*b.sqrt()
    assert debit > 2 and debit > log(10*m*m/(I(".001")*b))
    print("b", b.display(20), "minimum tau", tau.display(14))
    beta = (log(2*pi)-1)/(2*ln2)
    assert I(".60440054429167") < beta < I(".60440054429168")
    gains = [(10**12, 1231449), (2*10**12, 1706170), (10**13, 2130943),
             (10**14, 2244584), (10**15, 2258318), (10**16, 2259928),
             (10**20, 2260136)]
    for m, target in gains:
        tau = m*b*b
        eta = I("3.65")*b.sqrt()+112*b+(I("3.35")+log(tau)/2)/tau
        gain = (1-eta)*b/(2*ln2)
        assert 2*b < eta < I(".94")
        assert gain*10**12 > target
        if m >= 10**15:
            assert beta+gain > I(".6044028")
        print("n", 2*m, "gain", gain.display(19), "exponent", (beta+gain).display(17))


if __name__ == "__main__":
    parameters()
    geometry()
    off_axis()
    derivatives()
    crossing()
