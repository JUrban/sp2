"""Independent integer interval replay of a43/polynomial.md at m >= 10^14."""
from enclose import I, pi

T, p, e = pi/2, 2/pi, I(1).exp()
chi = T*T/3
m, root = I(10**14), I(10**7)
sigma = I(".00002155")  # upper bound at the initial m


def saddle():
    R = I(".4")
    assert 2+3*T < 7 and 3/R < 8 and 6/R**2 < 38 and 18/R**3 < 300
    assert 7/R < 18 and 14/R**2 < 88
    fourth = 42/R**3 + 72*p/R**4
    assert fourth < 2500 and I(2500)/24 < 105
    assert e < 2*pi.sqrt() and 1 < 3*chi < 3
    assert m*sigma**3 > 1
    y = I(".01")
    # Local gamma estimate and plateau above y = .01
    u = pi*y
    assert (u.cosh()-1)/u**2 < I(".51") and pi > I("3.06")
    assert p-150*y*y > I(".62")
    c = I(".3")
    assert I(".31")-19*sigma > c
    assert y/(T*y).tanh()-p > I("1e-5") > 2*sigma**2
    assert (T*T+38*sigma)/2 < I("1.24")
    # Chord comparison and model cosine
    err = sigma*(2/c + (pi/c).sqrt()*(1/(2*c)+315/(4*c**2)))
    assert err < I(".07")
    r = y/sigma
    assert (pi*m).sqrt()*6/(c*r*r)**3 < I(".001")
    assert 6/(c*r*r)**3/(c*r) < I(".001")
    v = I(".00005")
    assert v > sigma
    assert I("1.64") < 2*chi < I("1.65")
    loss = 2500*v+300*v*v
    assert (I("1.64")-loss-38*v)/2 > I(".75")
    assert (I("1.65")+loss)/6 < c and T*chi < I("1.3")
    assert (I("1.65")+2800*v)/(6*(m*v**3).sqrt()) < I(".09")
    near = 1-I("1.3")**2/3-15*c*c/(16*I(".75")**3)
    far = 1-15*I(".09")**2/(16*c**3)
    assert near > I(".23") and far > I(".23")
    floor = (I(".23")*(pi/I("1.24")).sqrt()-I(".072"))/(2*pi)
    assert floor > I(".0468")
    print("Saddle quartic error bound", err.display())
    print("Saddle coefficient floor", floor.display())


def sine():
    assert pi/3 < I("1.4")
    negative = I("1.5").log()+3/(2*pi)
    assert negative < I(".884")
    for a,b,u in [(1,"1.6","1.47"),("1.6",2,"1.54")]:
        u = I(u)
        assert 0 < I(b)*(3*u-u**3)/2 < 1
        rest = u.log()+2/(3*I(3).sqrt()*pi*I(a))
        assert rest < I(".51")
    c = I("1.3")
    assert c.log()+2/(3*pi*c*(c*c-1)) < I(".51")
    assert negative+I(".51") < I("1.4")


def dilation():
    L, Y = I(60), 2/root.sqrt()
    assert L/root < Y < I(".001")
    assert e*m*2/((m-1)/12)**2+4/(m/8) < 1
    assert (2*pi).sqrt()+25/root < 3
    assert T*chi < I("1.3") and pi*pi/18 < I(".55")
    small = (29*L + I("2.4")*L**3/3)/root+L*L/m
    assert small < I(".018")
    assert (pi/2).sqrt()/(L*(L**2/2)) < I(".0001")
    assert 1/(1-2/root)**2 < I("1.01")
    assert I("4.04")/L < I(".068")
    assert pi.tanh()/pi > I(".25")
    assert pi*pi/(6+4*pi*pi) > I(".2")
    assert 6000/root + 2/(m*(I(2).log()-I(".5"))) < I(".001")
    assert pi*pi/3 < 4 and 1-pi*pi/600 > I(".98")
    assert pi*pi/(6+pi*pi/100) > I("1.6")
    assert I(".99")*I("1.6")*I(".98")-I(".04") > 1
    large = 6*(1+2/m)/(m*Y**3).sqrt()
    assert large < I(".039")
    # Radius 1/2 for even series of a and d
    assert (T/2).sinh()/(T/2)/(1-T*T/8) < 3 and T < 3
    rema = 2*T**5/15+7*pi**4/1800 + 192*(T+1)*Y**2/(1-4*Y**2)
    assert rema < 2
    cubic = (1+2/m)*(Y**2/2+2*Y+2*m*Y**5/5)
    assert cubic < I(".006")
    norm = pi/2-sum(I(s) for s in [".0001",".018",".068",".001",".039",".006"])-I("1.4")*(1+2/m)
    assert norm > I(".038")
    floor = norm*e/pi
    assert floor > I(".03348")
    assert T/2-1-(T/2).log() > I(".02")
    assert e*m*2/(I(".02")*(m-1))**2 < I(".000001")
    print("Dilation low, stationary and cubic error bounds", small.display(), large.display(), cubic.display())
    print("Dilation mJ floor", floor.display())


def assemble():
    assert 4*I(2).log()/I(".009") < 500
    assert 1000*root*(4+500*m)+500*m < m*m
    # Extra margin available from the same estimates.
    assert 4*I(2).log()/I(".03347") < 83
    assert (4/m+83)/I(".0468")+83/root < 1800


if __name__ == "__main__":
    saddle()
    sine()
    dilation()
    assemble()
