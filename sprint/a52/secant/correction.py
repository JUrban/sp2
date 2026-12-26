"""Directed check of the two-scale correction, including the a41 transfer."""
from scalars import I,b as actual_b,log,pi,sq

m=I(10**16)
b=I("3.3e-6")
tau=m*sq(I("3.1e-6"))
r=b.sqrt()
eta=I('2.17')*r+112*b+(I('3.35')+log(tau)/2)/tau
coeff=[(I('1.03'),I(1)),(I(4),I(32))]
def R(t):
    t=I(t)
    return sum(k*t/(v*v+t) for k,v in coeff)

assert I('3.1e-6')<actual_b<b and r<I('.00182')
assert tau.lo==tau.hi==I(96100).lo and 2*b<I("2.17")*r<eta<I('.005')
print("Universal tau floor and eta ceiling",tau.display(9),eta.display())
for j,f,limit in [(1,1,'1.16'),(2,2,'4'),(3,6,'7')]:
    bound=f*sum(k/(v**j) for k,v in coeff)
    assert bound<I(limit)
    print("Rational derivative",j,bound.display())
assert 1+I('2.17')*r<I('1.01')
weighted=sum(k*v for k,v in coeff)
assert 10+2*I('1.01')*38<87
assert 4*weighted<517 and 16*weighted*r*b<1
assert 1+I('1.01')*r+517*r*b<I('1.01')
assert 1-I('1.01')+44*I('1.01')**2*b<0
assert I('.02')-50*b-I('2.17')*r>0
assert I('2.17')**2/2+I(88)/6*I('1.01')**3<22
assert 2*sq(b)+I('1.01')*r*b*(1+2*b)+I('5.03')*sq(b)<I('1e-6')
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

# New transition. Keep the two-scale lemma uniform over the original b interval.
v=I('.000699')
assert I('.4')*I('3.1e-6').sqrt()>v
assert I('.7')*pi*pi/4+87*r/I('.4')<I('2.5')
assert I('.4')*r<I('.01')
cut=I('.55')*I('.4')**2+I('1.01')/(pi/2-38*I('.4')*r)
assert cut<I('.744')
assert 2/pi-I('.744')*b>1/I('1.58') and I('.744')*b<I('.5')*I('.01')**2
high=2*I(2).sqrt()/3*I('1.58')*I('.744')*I('.744').sqrt()
assert high<I('.97')
assert I('1.01')-high>I('.04') and I('.46')*I('1.01')>I('.46')
print("Cutoff and dual excess",cut.display(), high.display())
J=I('1.7')+300*sq(v)+2500*(sq(v)+I('1e-6')).sqrt()
assert J<5 and 300*(1+2*b)<2500
ell=1/(m*v).sqrt()
err=7*ell+6*ell*ell+J/(I('.54')*(m*v**3).sqrt())
loose=7*ell+6*ell*ell+5/(I('.54')*(m*v**3).sqrt())
assert err<9/(m*v**3).sqrt()<I('.005')
assert loose<I('.006')
print("Cubic bound, full cost, loose cost",J.display(),err.display(),loose.display())
assert m*v>I(10**12)*I('.000699')
assert I('2e-8')*m*v>log(4000*(m*v).sqrt())
assert I('5e-8')*m*v>log(40000*(m*v).sqrt())
