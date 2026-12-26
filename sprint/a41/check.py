"""Directed scalar checks and bank endpoint values for slit.md.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python sprint/a41/check.py
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 192
pi = A.pi()
T = pi/2
p = 1/T
b = A(".000007")
rho = A(".00265")
d = 2*b
lam = A(".009")


def bank_checks():
    a = (2*pi).cosh()
    assert a > 267
    assert 1/(2*a*a) < b
    assert b.sqrt() < rho
    assert 1/(pi*a) < A(".0012")
    t = (-2*pi).exp()
    assert (1+t*t)*(2+1/(5*pi))*t**4/5 < A("5.1e-12")
    assert 1/(1-4*t) + A(1)/16 + (2+1/pi)*t/4 < A("1.08")
    assert 1/pi > A("1.08")*4*t
    assert A(".92")*pi*2 > 2 and pi/2 > 3*t
    assert 1-pi*A("8.5")*t > 0
    print("Bank constants pass")


def endpoint(height, coefficient, ratio):
    y = A(height)
    t = (-pi*y).exp()
    x = (y+t/2)/(1-2*y*t)
    lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                      -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    assert lower > A(coefficient)
    assert x-1/(4*x) > A(ratio)
    print("Y", height, "C_-", lower.str(15), "ratio", (x-1/(4*x)).str(15))


def connector_checks():
    assert 7+8+A(".0012")/A(".05")+(lam+3*rho)*b < 16
    assert (2+A("5.1"))*b**2 + lam*b*(1+d) < A("1e-6")
    assert 1+d < A("1.0001")
    for y, bound in [(A("1.9"), A("-.60")), (A("2.2"), A("-.77"))]:
        assert -y.log()+A("1.0001")*pi*(1+y*y).sqrt()/(pi*y).sinh()+A(".0012") < bound
    assert A("2.2")/(1+A("2.2")**2)-8*d > A(".35")
    for x in [A(0), p]:
        lower = A("-1e-6")+(T.log()-1)*x/p
        assert lower - A(".2") > A("-.60")-A(".35")*x
        assert lower - A(".2") > A("-.77")
    print("Central height and connector constants pass")


def descent_checks():
    assert p/4 > A(".159")
    assert T/T.cosh()**2 > A(".159")
    assert A(".4")*A(".159")/(pi/4).cosh()*(p-p*p) > A(".011")
    assert A(".2")*(p-A(".038")) > A(".119")
    assert (A(".5")-164*d)/2 > A(".119")*(1+d)
    assert A(2).log()/2-26*d > A(".011")*(1+d)
    assert A(1)/18-3*A(".13")**2 > A(".0048")
    assert T.cosh()/T.sinh()+A(2).sqrt()*T/T.sinh()**2 < 2
    assert A("5.1")/A("1.7") <= A("3.00001")
    assert 2*A("5.1")/A("1.7")**2 < 4
    assert 6*A("5.1")/A("1.7")**3 < 7
    assert 4*A("5.1")*A("1.7") < 35
    assert lam+3*rho < A("1.01")
    assert 1+lam+35*rho*b < A("1.01")
    assert (pi*A("1.5")).cosh() < 56
    r = A(".977")
    assert (1-(A(56)/267)**2).sqrt() > r
    assert 2*56/(r*(1+r)) < 60
    assert (pi*A(".51")).cosh() < A("2.6")
    assert 2*A("2.6")/(r*(1+r)) < 3
    assert 2*A("1.01")*19*2 < 77
    assert A(".011")-327*b > A(".0005")+b/(20*A(".0001"))
    assert A(".119")-327*b > A(".1")+b/(20*A(".0001"))
    assert (pi*A(".0001")).cos() > A(".9")
    assert A(".9")*A(".15")/2 > A(".05")
    assert A(".0012")+b+6*A("2.02")*b < A(".0013")
    assert A(".011")*A(".13")-A(".0013") > A(".13")/2000+b/20
    assert A(".0048")-A(".0013") > A(".13")/2000+b/20
    assert 10+38*A("2.02") < 87
    assert 87*b/A(".02") < A("2.5")-T*T
    assert (T*A(".02")).cos() > A(".99")
    assert 1-A(".33")*A(".99") < A(".7")
    assert A(".7")*T*T+87*rho/A(".6") < A("2.5")
    assert 1+(176+10+38*A("2.02"))*b < A("2.5")
    assert 88+300*p+24*b+7*rho < 400
    assert lam+100*rho < A("1.01")
    assert 1+lam+200*rho*b < A("1.01")
    assert 800*rho*b < 1 and 4800*rho*b < 1
    assert 7+8+2*A(".0012")/A(".05")+(lam+100*rho)*b < 16
    assert 12*b**2 + lam*b*(1+d) < A("1e-6")
    assert 2083*b < (A("2.5")-T*T)/2
    assert 1+(176+2006+38*A("2.02"))*b < A("2.5")
    assert 88+300*p+24*b+45000*rho < 400
    assert 2*T*T/3+300*(A("1e-8")+A("2.02")*b)+4000*A(".00023")+24*b+4800*rho*b*b < 4
    print("Descent and curvature constants pass")


if __name__ == "__main__":
    bank_checks()
    connector_checks()
    descent_checks()
    endpoint("2", ".31033448", "1.89198")
    endpoint("2.1055", ".31200836", "2.00009")
    endpoint("2.2238", ".31349395", "2.121510")
    endpoint("2.23694", ".31363701", "2.135004")
    endpoint("2.4", ".31511025", "2.30251")
    endpoint("2.4949", ".31575254", "2.400018")
    endpoint("2.49543", ".31575576", "2.400563")
    endpoint("2.49545", ".31575588", "2.400583")
    endpoint("2.4959", ".31575861", "2.401046")
    endpoint("2.496", ".31575921", "2.401148")
    endpoint("2.5", ".31578333", "2.405258")
    endpoint("3.082", ".31770168", "3.002132")
    endpoint("3.7", ".31818512", "3.632686")
