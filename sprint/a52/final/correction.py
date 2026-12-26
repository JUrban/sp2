"""Directed check of the two-scale correction, including the a41 transfer."""
from scalars import I,b as actual_b,log,pi,sq

m=I(10**16)
b=I("3.3e-6")
tau=m*sq(I("3.1e-6"))
r=b.sqrt()
eta=I('2.41')*r+112*b+(I('3.35')+log(tau)/2)/tau
coeff=[(I('1.03'),I(1)),(I(4),I(32))]
def R(t):
    t=I(t)
    return sum(k*t/(v*v+t) for k,v in coeff)

assert I('3.1e-6')<actual_b<b and r<I('.00182')
assert tau>I(96100)-1 and 2*b<I("2.41")*r<eta<I('.005')
print("Universal tau floor and eta ceiling",tau.display(9),eta.display())
for j,f,limit in [(1,1,'1.16'),(2,2,'4'),(3,6,'7')]:
    bound=f*sum(k/(v**j) for k,v in coeff)
    assert bound<I(limit)
    print("Rational derivative",j,bound.display())
assert 1+I('2.41')*r<I('1.01')
weighted=sum(k*v for k,v in coeff)
assert 10+2*I('1.01')*38<87
assert 4*weighted<517 and 16*weighted*r*b<1
assert 1+I('1.25')*r+517*r*b<I('1.01')
assert 1-I('1.01')+44*I('1.01')**2*b<0
assert I('.02')-50*b-I('2.41')*r>0
assert I('2.41')**2/2+I(88)/6*I('1.01')**3<22
assert 2*sq(b)+I('1.25')*r*b*(1+2*b)+I('5.03')*sq(b)<I('1e-6')
assert 6/I('.44')**2<32
assert (I('.07')**2/b)>1480 and R(1480)>3
assert 2+20000*b-R(1480)<I('-.505')
assert (I('.01')**2/b)>30 and R(30)>I('.99')
assert 20000*b+32*(4*b*b+I('.07')**2)<I('.23')
assert I('.23')-R(30)<I('-.505')
assert 414*b+24*(4*b*b+I('.01')**2)<I('.01')
assert I('.01')-R('1.12')<I('-.505')
assert 24*(4*b+I('1.12'))<44
assert 1-I('.84')*I('1.12')-2*b>0
assert 2*I('1.005')+I('1.005')**3/2<4
assert I('.84')*I('1.005')<I('.845')
a,c=I('.845'),I('.3528')
assert a+sq(a-c)/(4*c)<I('1.03')
print("Upper costs in the three outer ranges",*(t.display() for t in
    (2+20000*b-R(1480),I('.23')-R(30),I('.01')-R('1.12'))))
print("Quadratic comparison upper bound",(a+sq(a-c)/(4*c)).display())
