"""Refinement using the remaining positive radial factor in a four-cap integral."""
from refined import *

target = Q(11548,10**7)

def radial_factor():
    # sqrt(1+x) >= 1+33x/80 for x in [0,1].
    assert (1+Q(33,80))**2<2
    k = Q(33,80)*Q(8,11)
    assert k==Q(3,10)
    f = X**4*(1+k*(1-X))
    nonnegative(f.derivative(),Q(0),Q(1))
    nonnegative(f.derivative().derivative(),Q(0),Q(1))
    z = Q(9493,10000)
    assert z**2*(1+t(225))<(2-z)**2
    assert z>t(90)*35/(4*28)
    assert t(800)+4*t(230)+Q(9,2)*t(456)/t(90)+t(90)*35/z<28
    base = 2*t(90)**4*t(300)*f(z)/(945*Q(5591,10000)*t(400)**4)
    v,h = Q(2399,10**9),Q(2383,10**9)
    assert base>v and h<=v-Q(7,5)*Q(11,10**9)
    assert 5600*h/24+28*v*36<t(3)
    assert (4800*h/24+t(120)/45)*17/4+28*v*204<t(30)
    assert 4889*h/24+Q(670,10**6)>target
    print('improved four-cap prefactor',float(base))

def improve():
    radial_factor()
    new_marks(target)
    frame(target)
    new_pairs(2383)
    v = 8*arb.pi()**2/15
    crop = radius**5*v-loss+target
    assert crop>arb(Q(1043612664706035,10**14))
    assert v/crop<arb(Q(504381480977622,10**15))
    assert v/crop*Q(124999,125000)<arb(Q(504377445925774,10**15))
    print('sharp crop',crop)
    print('alone',v/crop)
    print('p=8e-6',v/crop*Q(124999,125000))

if __name__=='__main__':
    improve()
