"""Recompute the optimal harmonic table by integer intervals.

Run from repository root with venv/bin/python -B sprint/a55/bank.py
"""
from pathlib import Path
import sys
from math import factorial

here = Path(__file__).resolve().parent
sys.path.append(str(here.parent / "a52"))
from enclose import I, Interval, S, pi

if not __debug__:
    raise RuntimeError("Enable assertions")


def derivative_constants():
    # Bound the normalized Q' error, followed by U' on three strips.
    theta = pi * I(".0001")
    assert (2 * pi).cosh() > 267
    assert 1 / (pi * 267) < I(".0012")
    assert (I("1.5") * pi).cosh() < 56
    assert (I(".51") * pi).cosh() < I("2.6")
    assert (1 - (I(56) / 267) ** 2).sqrt() > I(".977")
    r = I(".11")
    assert I(56) / (267 * I("1.977")) < r
    assert I(".009") * 3 / ((1 - r**2)**2 * I(".31")) < I(".1")
    factor = 2 * (1 + I(".1") * r**2) / (I(".977") * I("1.977"))
    assert 56 * factor < 60 and I("2.6") * factor < 3
    assert (1 - theta**2/2) * (1 - I(".1")*r**2) > I(".9")
    assert I("1.1") / 267**2 < I(".5")
    b = I("7e-6")
    assert 7 + 8 + 2 * I(".0012") / I(".05") + (I(".009") + 100*b.sqrt())*b < 16
    assert I(".0012")+b+6*I("2.02")*b < I(".0013")

    t = (-2*pi).exp()
    assert 1/pi - I("1.08")*4*t > I(".31")
    assert 1/pi - I(".31") < I(".009")
    assert (1+t*t)*(2+1/(5*pi))*t**4/5 < I("5.1e-12")
    assert 1-pi*I("8.5")*t > I(".95") and (1+t*t)/(1-4*t) < I("1.01")
    cost = 2*pi*t*t + 8*pi*t + pi**2*I("8.5")*t + I("1.01")*4*pi*t
    assert cost/(1-4*t) < I(".25")
    assert pi/267**2 + pi*I(".05") + I(".25") < I(".5")
    assert 1 / (pi*(2*pi).tanh()) < I(1)/3
    assert I(".018") + I(".05")*5/3 + I(".5")/9 < I(".16")
    assert I(".16") * pi**2/48 < I(".033")


def costheta(x):
    # Taylor to degree 36, bounded by the degree 38 term.
    assert 0 < x < I("1.58")
    a = -x*x
    val = I(0)
    for k in reversed(range(19)):
        val = val*a + I(1)/factorial(2*k)
    rem = (x**38/factorial(38)).hi
    return val + Interval(-rem, rem)


ln2 = I(2).log()


def log_small(x):
    # Normalize into [1,2.1], then use atanh through degree 51.
    assert 0 < x < 1
    k = (S//x.lo).bit_length()
    y = (2**k) * x
    assert y.lo >= S and y < I("2.1")
    u = (y-1)/(y+1)
    assert u < I(".36")
    assert 3 * I(".36")**53 < I("1e-22")
    h = u*u
    v = I(0)
    for i in reversed(range(26)):
        v = I(2)/(2*i+1) + h*v
    return u*v - k*ln2 + Interval(0, S//10**22)


def bank(t):
    # C_- in a form with no division by t.
    y = -log_small(t)/pi
    q = 2*y*t
    assert q < I(".008")
    # log(1+t^2)/(4t) = t/4 * (1 - t^2/2 + t^4/3 - ...)
    assert t < I(".002")
    a = t/4 * (1 - t**2/2 + t**4/3)
    # -log(1-q)/(2t)-y = y q * (1/2 + q/3 + ...).
    v = I(0)
    for i in reversed(range(2, 9)):
        v = 1/I(i) + q*v
    # The omitted terms are bounded in magnitude by t^7/16 and y*q^8/(1-q).
    err = t**7/16 + y*q**8/(1-q)
    lower = (1+t*t)*(1/pi - (y+1/(3*pi))*t*t/3 - a - y*q*v)
    return lower + (1+t*t)*Interval(-err.hi, err.hi) + Interval(0, 51*S//10**13)


def check_table(n=5000):
    cosine = [costheta(pi*(2*i+1)/(4*n)) for i in range(n)]
    error = (I(".033") / (n*n)).hi
    rows = (here.parent / "a41" / "optimal.md").read_text().splitlines()
    rows += ["| 2.17363 | .31354298 | 2.070 |", "| 2.18727 | .31368981 | 2.084 |"]
    num = 0
    for row in rows:
        if not row.startswith("| ") or not row[2].isdigit():
            continue
        y_text, c_text, ratio_text = (a.strip() for a in row.split("|")[1:4])
        y = I(y_text)
        t = (-pi*y).exp()
        x = (y+t/2)/(1-2*y*t)
        ratio = x - 1/(4*x)
        assert ratio > I(ratio_text)
        a = (pi*y).cosh()
        total = I(0)
        for u in cosine:
            v = u / a
            t = v/(1+(1-v*v).sqrt())
            total += u*u*(bank(t)-I(".31"))
        cstar = I(".31") + 2*total/n + Interval(-error, error)
        assert I(c_text) < cstar < I(c_text)+I("2e-8")
        print(y_text, "c*", cstar.display(12), "ratio", ratio.display(12), flush=True)
        num += 1
    assert num >= 10


if __name__ == "__main__":
    derivative_constants()
    check_table()
