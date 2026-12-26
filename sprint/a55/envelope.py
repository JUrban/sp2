"""Directed bounds for the changes from a43/polynomial.md at m >= 2*10^12."""
from low import I, pi, T, p, log

M = I(2*10**12)
sigma = I(".00008")  # strict upper bound for M^(-1/3)
e = I(1).exp()
root = M.sqrt()


def check_saddle():
    assert M*sigma**3 > 1
    assert I(".31") - 19*sigma > I(".3")
    assert I(".01")/(T/100).tanh()-p > I("1e-5") > 2*sigma**2
    assert (T*T+38*sigma)/2 < I("1.24")
    c = I(".3")
    err = sigma*(2/c + (pi/c).sqrt()*(1/(2*c)+315/(4*c**2)))
    assert err < I(".23")
    r = I(".01")/sigma
    assert c*r*r > log(1000*(pi*M).sqrt())
    assert c*r*r > log(1000/(c*r))
    v = I(".0002")
    assert I("1.64") < 2*T*T/3 < I("1.65")
    assert 1-(T*v)**2/6 > I(".99")
    assert T/(3*I(".99")) < I(".55") and I(".55")*T < I(".87")
    assert (I("1.64")-1250*v-300*v*v-38*v)/2 > I(".69")
    assert (I("1.65")+2500*v+300*v*v)/6 < I(".36")
    assert (I("1.65")+2800*v)/(6*(M*v**3).sqrt()) < I(".1")
    near = 1-I(".87")**2/(4*I(".69"))-15*I(".36")**2/(16*I(".69")**3)
    far = 1-15*I(".1")**2/(16*c**3)
    assert near > I(".35") and far > I(".35")
    floor = (I(".35")*(pi/I("1.24")).sqrt()-I(".232"))/(2*pi)
    assert floor > I(".05")
    print("Saddle coefficient floor", floor.display())


def check_sine():
    assert pi/3 < I("1.33")
    chord = 3/(2*pi)-1/(3*pi*pi)
    for lower,upper,split in [(1,"1.6","1.47"),("1.6",2,"1.54")]:
        u = I(split)
        assert 0 < I(upper)*(3*u-u**3)/2 < 1
        assert u.log()+2/(3*I(3).sqrt()*pi*I(lower)) < I(".51")
    c = I("1.3")
    tail = 2/(3*pi*c*(c*c-1))
    costs = (chord+(I(13)/9).log()+I(".51"),
             chord+((3-(I(4)/15)**2)/2).log()+c.log()+tail,
             chord+I("1.5").log()+c.log()+4*tail/5)
    assert all(x < I("1.33") for x in costs)
    print("Sine costs", *(x.display() for x in costs))


def check_dilation():
    L = I(38)
    Y = 2/root.sqrt()
    assert L/root < Y < I(".002")
    assert e*M*2/((M-1)/12)**2+4/(M/8) < 1
    assert (2*pi).sqrt()+25/root < 3
    assert (29*L + I("2.4")*L**3/3)/root+L*L/M < I(".032")
    assert (pi/2).sqrt()/(L*(L**2/2)) < I(".0001")
    assert 1/(1-2/root)**2 < I("1.01")
    assert I("4.04")/L < I(".107")
    assert 6000/root + 2/(M*(I(2).log()-I(".5"))) < I(".0043")
    assert 6*(1+2/M)/(M*Y**3).sqrt() < I(".062")
    assert 2*T**5/15+7*pi**4/1800 + 192*(T+1)*Y**2/(1-4*Y**2) < 2
    assert (1+2/M)*(Y**2/2+2*Y+2*M*Y**5/5) < I(".0142")
    norm = pi/2-sum(I(s) for s in [".0001",".032",".107",".0043",".062",".0142"])-I("1.33")*(1+2/M)
    assert norm > I(".021")
    assert norm*e/pi > I(".018")
    assert T/2-1-(T/2).log() > I(".02")
    assert e*M*2/(I(".02")*(M-1))**2 < I(".001")
    assert 1000*root*(4+500*M)+500*M < M*M
    print("Dilation mJ floor", (norm*e/pi).display())


if __name__ == "__main__":
    check_saddle()
    check_sine()
    check_dilation()
