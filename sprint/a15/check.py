"""Directed scalar margin checks for the finite envelope and slit proofs.

Requires python-flint. The analytic proofs and monotonicity arguments are
in the linked Markdown notes. All comparisons must be decided by Arb.
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")
ctx.prec = 192
pi = A.pi()
T = pi/2
p = 1/T
e = A(1).exp()
m = A(10)**24
sqrtm = m.sqrt()
logm = m.log()
chi = T**2/3


def check_mellin():
    assert A("1.54") * (3-A("1.54")**2) < 1
    assert 3/(2*pi)+A("1.5").log() < A(".884")
    assert A("1.54").log()+2/(3*A(3).sqrt()*pi) < A(".56")
    c = A("1.3")
    assert c.log()+2/(3*pi*c*(c*c-1))+1/(3*A(3).sqrt()*pi) < A(".562")
    assert A(".884") + A(".562") < A("1.45")
    # Normalized density replacement and Gaussian Fourier integral
    fourth = sqrtm.sqrt()
    rel = (4/fourth).exp()-1
    tail = e*sqrtm*(-A("0.24")*10**4).exp() + 2*(-A(5000)).exp()
    assert rel*(2*pi).sqrt()+tail < 20/fourth
    assert (2*pi).sqrt()+20/fourth < 3
    L = A(200)
    assert 20*L/fourth+(2*L**3+2*L**4)/sqrtm < A(".008")
    assert 3*(L**3/(3*sqrtm)+L**2+L**4/2) < 2*L**4
    assert 1/(1-2/sqrtm)**2 < A("1.01")
    assert A("1.01")*5 < 6
    # Tail away from the turning point
    assert pi**2/(6+4*pi**2) > A(".2")
    assert pi**2/(6+pi**2/100) > A("1.6")
    assert pi**2/3 < 4 and 1-pi**2/600 > A(".98")
    assert A(".98")*A(".99")*A("1.6")-A(".04") > 1
    assert pi.tanh()/pi > A(".25")
    assert 6000/sqrtm+2*(-m*A(".19")).exp() < A(".0001")
    Y = 1/fourth
    assert 9/(m*Y**3).sqrt() < A(".009001")
    assert 2*(Y**2/2+2*Y+40*m*Y**5) < A(".0001")
    loss = A(".008") + A(".0001") + 6/L + A(".009") + 2*A(".0001")
    val = (pi/2-A("1.45")*(1+2/m)-loss)*e/pi
    assert val > A(".01")
    assert T/2-1-(T/2).log() > A(".02")
    assert 1-(m-1)*A(".02") < A(".001").log()-logm
    print("Mellin lower bound for m J(x)", val.str(12))


def check_saddle():
    assert chi < A(".823")
    assert (p-A(".038"))*A(".2")-19*chi*A("1e-8") > A(".1")
    assert A(".001")-19*chi*A("1e-8") > A(".0005")
    assert 42/A(".4")**3 + 72/A(".4")**4 < 4000
    assert 20+(5+167*75)*(pi*10).sqrt() < 80000
    small = A("1e-5")
    ecc = 4000*small+300*chi*small**2
    da = (38*chi*small+ecc)/2
    assert chi-da > A(".80") and chi+da < A(".85")
    assert 2*chi > ecc and (2*chi+ecc)/6 < A(".29")
    assert chi*(T+38*small) < A("1.31")
    assert 65/(m*small**3).sqrt() < A(".003")
    for a,b,c in [(A(".8"),A("1.31"),A(".29")), (A(".1"),A(0),A(".003"))]:
        assert 1-b*b/(4*a)-15*c*c/(16*a**3) > A(".3")
    val = A(".3")*(pi/220).sqrt()-A(".001")
    assert val/(2*pi) > A(".001")
    print("Saddle lower coefficient", (val/(2*pi)).str(12))


def check_envelope():
    assert 4*A(2).log()/A(".009") < 500
    assert 1000*sqrtm*(4+500*m)+500*m < m*m
    assert m*(4+500*m)+m**3*A(15).exp() < m**4
    d = (logm/m).sqrt()
    assert 8-88*64*d/6 > 7 and 4*p+19*16*d < A("2.6")
    assert 2*(p+A("2.6")*d) < A("1.4")
    assert 2*m**4+m*m < m**6
    assert (1+A(2).sqrt())/3 < A(".81")
    assert 4*(100*A(10).log()/A(10)**100).sqrt() < A("1e-48")
    print("One-sided gap error at m = 10^24", (4*d).str(12))


def check_radial():
    a = A("1e-9")
    n = 2*m
    assert (1/(1-A(".93")**2).sqrt()-1)/2 < A(".87")
    assert 4*a*(1-A(".93")**2)-4/n > a/2
    assert 27000/(n*n*a) < (a/50)**3
    def entropy(t):
        return (1+t)*(1+t).log()-t*t.log()
    assert entropy(2*a) < A("4.3e-8")
    assert (A(2).log()+entropy(A(".87"))+(2*m+1)*entropy(2*a))/m < A("1e-7")
    assert 1-A(".3183")/4 < A(".93")
    assert A(40000).log() < m*(A(".0015")-A("1e-7"))
    assert A(40002).log() < m*(A(".0002")-A("1e-7"))
    print("Finite spherical-code constants OK")


def check_slit():
    bmax = A("2e-10")
    rhomax = bmax.sqrt()
    assert pi*A(".318")/(2*(pi*A("3.7")).cosh()**2) < bmax
    assert p*(1-bmax) > A(".6366")
    assert T-38*rhomax > 1
    assert 1240*bmax < A(".0001")
    assert (388+38*chi+(38*A("2.02")+1240)*rhomax)/2 < 220
    assert (A(".4")*(p-A(".038"))-4154*bmax)/2 > A(".1")
    assert 388+A(".036")+36000*rhomax < 400
    assert logm/bmax > A("2.7e11")
    # m v >= m^(4/5) and m>=10^24 imply l <= 1e-9
    ell = A("1e-9")
    assert 21*ell+30*ell**2+6700/A("2.7e11").sqrt() < A(".014")
    assert (pi/220).sqrt() > A(".119")
    assert (A(".119")-A(".02"))/(2*pi*(1+2*bmax).sqrt()) > A(".01")
    assert A(16).exp()+4 < sqrtm
    assert 2*m+m*sqrtm*m+m < m**3
    for y, ratio, n0, gain in [
            ("4.0222", A("3.96"), 10**29, "1.5239e-11"),
            ("4.2943", 2+A(5).sqrt(), 10**31, "2.7579e-12")]:
        y = A(y)
        assert y-1/(4*y) > ratio
        b = pi*A(".318")/(2*(pi*y).cosh()**2)
        m0 = A(n0)/2
        test = m0*b**2*b.sqrt()/m0.log()
        bits = (1-100*b.sqrt())*b/(2*A(2).log())
        assert test > 1 and bits > A(gain)
        print("n >=", n0, "b", b.str(14), "dimension margin", test.str(10), "bits", bits.str(14))


if __name__ == "__main__":
    check_mellin()
    check_saddle()
    check_envelope()
    check_radial()
    check_slit()
