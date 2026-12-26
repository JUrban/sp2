"""Verify slit heights, harmonic slopes and gains by rational interval sums."""
from scalar import I, Interval, S, log, sq, pi, log2
from math import factorial

cells = 4608
assert 2**62*S < factorial(62)


def cosine(t):
    assert 0 < t < 2
    z = -sq(t)
    v = I(1)
    for j in reversed(range(1,31)):
        v = 1+v*z/(2*j*(2*j-1))
    return v+Interval(-1,1)


def slopes():
    t = (-2*pi).exp()
    assert 1/pi-I("1.08")*4*t > I(".31") and 1/pi-I(".31") < I(".009")
    assert pi*I("8.5")*t < I(".05")
    assert (1+t*t)/(1-4*t) < I("1.01")
    assert (2*pi*t*t+8*pi*t+I("8.5")*sq(pi)*t+I("4.04")*pi*t)/(1-4*t) < I(".25")
    assert pi/267**2+pi*I(".05")+I(".25") < I(".5")
    assert pi*(2*pi).tanh() > 3
    assert I(".018")+I(".05")*5/3+I(".5")/9 < I(".16")
    assert sq(pi)*I(".16")/48 < I(".033")
    r = I(".11")
    assert I(56)/(267*I("1.977")) < r
    assert I(".009")/I(".31")*3/sq(1-sq(r)) < I(".1")
    for a,b in [(I(56),60),(I("2.6"),3)]:
        assert 2*a*(1+I(".1")*r*r)/(I(".977")*I("1.977")) < b
    assert cosine(pi/10000)*(1-I(".1")*r*r)>I(".9")


def Cminus(A,u):
    # Evaluate t without acosh or cancellation.
    t = u/(A+(sq(A)-sq(u)).sqrt())
    Y = -log(t)/pi
    return (1+t*t)*(1/pi-(Y+1/(3*pi))*t*t/3
           +(2*log(1-2*Y*t)-log(1+t*t))/(4*t)+Y)


def test(y,c,D,g1,g2,mid):
    y,c,D = map(I,(y,c,D))
    t = (-pi*y).exp()
    A = (1+t*t)/(2*t)
    x = (y+t/2)/(1-2*y*t)
    assert x-1/(4*x) > D
    low = 2*sum(sq(u)*Cminus(A,u) for u in mid)/cells-I(".033")/cells**2
    assert low > c
    b = pi*c/(2*sq(A))
    print("Height",y.display(5),"slope floor", low.display(14), "b", b.display(17))
    for m, target in [(I(10**14),I(g1)), (I(10**16),I(g2))]:
        tau = m*sq(b)
        eta = I("5.2")*b.sqrt()+650*b+(5+log(tau)/2)/tau
        gain = (1-eta)*b/(2*log2)
        assert 0 < eta < I(".05") and 2/pi*(1-b) > I(".6366")
        assert gain > target
        print("Gain",gain.display(17),flush=True)


if __name__ == "__main__":
    slopes()
    mid = [cosine(pi*(2*j+1)/(4*cells)) for j in range(cells)]
    test("2.17363",".31354298","2.070","1.62355e-6","1.64867e-6",mid)
    test("2.18727",".31368981","2.084","1.48754e-6","1.51460e-6",mid)
