"""Directed bounds for the maximal slope on the fixed slit.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python sprint/a41/optimal.py
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
pi = A.pi()


def derivative_checks():
    r = A(".11")
    assert A(56)/(267*A("1.977")) < r
    assert (A(".009")/A(".31"))*3/(1-r**2)**2 < A(".1")
    assert 2*56/(A(".977")*A("1.977"))*(1+A(".1")*r*r) < 60
    assert 2*A("2.6")/(A(".977")*A("1.977"))*(1+A(".1")*r*r) < 3
    assert (pi*A(".0001")).cos()*(1-A(".1")*r*r) > A(".9")
    t = (-2*pi).exp()
    assert 1/pi-A("1.08")*4*t > A(".31")
    assert 1/pi-A(".31") < A(".009")
    assert pi*A("8.5")*t < A(".05")
    assert (1+t*t)/(1-4*t) < A("1.01")
    assert (2*pi*t*t+8*pi*t+pi*pi*A("8.5")*t+A("1.01")*4*pi*t)/(1-4*t) < A(".25")
    assert pi/267**2+pi*A(".05")+A(".25") < A(".5")
    assert 1/(pi*(2*pi).tanh()) < A(1)/3
    assert A(".018")+A(".05")*5/3+A(".5")/9 < A(".16")
    assert pi*pi*A(".16")/48 < A(".033")
    print("Slope and quadrature constants pass")


def endpoint(height, coefficient, ratio, n=4096):
    y0 = A(height)
    t0 = (-pi*y0).exp()
    a = (pi*y0).cosh()
    x = (y0+t0/2)/(1-2*y0*t0)
    assert x-1/(4*x) > A(ratio)
    total = A(0)
    for k in range(n):
        u = (pi*(2*k+1)/(4*n)).cos()
        y = (a/u).acosh()/pi
        t = (-pi*y).exp()
        lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                          -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
        total += u*u*(lower-A(".31"))
    middle = A(".31")+2*total/n
    lower_bound = middle-A(".033")/n**2
    upper_bound = middle+A(".033")/n**2+A("1.02e-11")
    c = A(coefficient)
    assert lower_bound > c
    assert upper_bound < c+A("2e-8")
    print("Y", height, "c in", lower_bound.str(15), upper_bound.str(15),
          "ratio", (x-1/(4*x)).str(15), "b", (pi*c/(2*a*a)).str(15))


if __name__ == "__main__":
    derivative_checks()
    endpoint("2", ".31125012", "1.89198")
    endpoint("2.1055", ".31274184", "2.00009")
    endpoint("2.2238", ".31406243", "2.121510")
    endpoint("2.4", ".31549500", "2.30251")
    endpoint("2.49543", ".31606567", "2.400563")
    endpoint("2.5", ".31609003", "2.405258")
    endpoint("3.082", ".31777875", "3.002132")
    endpoint("3.7", ".31820142", "3.632686")
