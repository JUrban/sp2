"""Directed checks for a41/slit.md, with table entries read from the proof."""
from pathlib import Path
from enclose import I, pi

T, p = pi/2, 2/pi
b, rho, lam = I(".000007"), I(".00265"), I(".009")
d = 2*b


def banks():
    base = (2*pi).cosh()
    assert base > 267 and 1/(2*base**2) < b < rho*rho
    assert 1/(pi*base) < I(".0012")
    t = (-2*pi).exp()
    assert (1+t*t)*(2+1/(5*pi))*t**4/5 < I("5.1e-12")
    assert 1/(1-4*t)+I(1)/16+(2+1/pi)*t/4 < I("1.08")
    assert 1/pi > I("1.08")*4*t
    assert I(".92")*pi*2 > 2 and pi/2 > 3*t
    assert 1 > pi*I("8.5")*t
    table = Path(__file__).parent.parent / "a41/slit.md"
    count = 0
    for line in table.read_text().splitlines():
        if line.startswith("| ") and line[2].isdigit():
            y, c, ratio = map(I, (s.strip() for s in line.strip("|").split("|")))
            t = (-pi*y).exp()
            lower = (1+t*t)*(1/pi-(3*pi*y+1)*t*t/(9*pi)
                                + (2*(1-2*y*t).log()-(1+t*t).log())/(4*t)+y)
            x = (2*y+t)/(2-4*y*t)
            assert lower > c and x-1/(4*x) > ratio, line
            print(line, "C_- margin", (lower-c).display(), "ratio margin", (x-1/(4*x)-ratio).display())
            count += 1
    assert count == 13


def central():
    # Allow all of the alternative rational terms and a doubled derivative cost.
    assert 7+8+2*I(".0012")/I(".05")+(lam+100*rho)*b < 16
    assert 12*b*b+lam*b*(1+d) < I("1e-6") and d < I(".0001")
    for height, target in [("1.9","-.60"),("2.2","-.77")]:
        y = I(height)
        bound = -y.log()+I("1.0001")*pi*(1+y*y).sqrt()/(pi*y).sinh()+I(".0012")
        assert bound < I(target)
        print("Tail bound at", height, bound.display())
    y = I("2.2")
    assert y/(1+y*y)-8*d > I(".35")
    for x in (I(0), p):
        low = -I("1e-6")+(T.log()-1)*x/p-I(".2")
        assert low > I("-.60")-I(".35")*x and low > I("-.77")


def descent():
    # Harmonic comparison and the independent endpoint lower bound.
    assert pi**2 < 10 and pi**3/6 > 5 and 2*pi/3 > 2 and pi.cosh() < 12
    assert p/4 > I(".159") and T/T.cosh()**2 > I(".159")
    coeff = I(".4")*I(".159")*(p-p*p)/(pi/4).cosh()
    assert coeff > I(".011") and I(".2")*(p-I(".038")) > I(".119")
    assert p-38*d > I(".5")
    assert (I(".5")-164*d)/2 > I(".119")*(1+d)
    assert I(2).log()/2-26*d > I(".011")*(1+d)
    assert (1-p)**2/2 > I(1)/18
    assert T.cosh()/T.sinh() + I(2).sqrt()*T/T.sinh()**2 < 2
    assert I(1)/18-3*I(".13")**2 > I(".0048")
    print("Unperturbed drop coefficient", coeff.display())
    # The first derivative 5.1/1.7 = 3 is exact.
    assert 2*I("5.1")/I("1.7")**2 < 4 and 6*I("5.1")/I("1.7")**3 < 7
    assert 4*I("5.1")*I("1.7") < 35
    assert lam+100*rho < I("1.01") and 1+lam+200*rho*b < I("1.01")
    rr = I(".977")
    assert (pi*I("1.5")).cosh() < 56 and 1-(I(56)/267)**2 > rr**2
    assert 112/(rr*(1+rr)) < 60 and (pi*I(".51")).cosh() < I("2.6")
    assert I("5.2")/(rr*(1+rr)) < 3
    assert 4*I("1.01")*19 < 77
    assert I(".011")-327*b > I(".0005")+b/(20*I(".0001"))
    assert I(".119")-327*b > I(".1")+b/(20*I(".0001"))
    assert 1-(pi*I(".0001"))**2/2 > I(".9")
    assert I(5)/13-300*I(".0001") > I(".3") and I(".9")*I(".15")/2 > I(".05")
    assert I(".0012")+b+6*I("2.02")*b < I(".0013")
    need = I(".13")/2000+b/20+I(".0013")
    assert I(".011")*I(".13") > need and I(".0048") > need


def curvature():
    assert 800*rho*b < 1 and 10+38*I("2.02") < 87
    assert 87*b/I(".02") < I("2.5")-T*T
    assert 1-(T*I(".02"))**2/2 > I(".99")
    assert 1-I(".33")*I(".99") < I(".7")
    assert I(".7")*T*T+87*rho/I(".6") < I("2.5")
    assert 2006+I("2.02")*38 < 2083 and 2083*b < (I("2.5")-T*T)/2
    assert 1+(176+2083)*b < I("2.5")
    third = 88+300*p+24*b+45000*rho
    assert third < 400
    assert I(".0001")**2+I(".0002")**2 < I(".00023")**2
    assert 2*T*T/3+300*(I("1e-8")+I("2.02")*b)+4000*I(".00023")+24*b+4800*rho*b*b < 4
    print("Third derivative upper bound", third.display())


if __name__ == "__main__":
    banks()
    central()
    descent()
    curvature()
