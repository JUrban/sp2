"""Directed scalar checks for the lower slit."""
from flint import arb as a, ctx
if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")
ctx.prec=128
pi=a.pi()
T=pi/2
p=1/T
Y=a("2.49545")
A=(pi*Y).cosh()
c=a(".31575")
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>a("2.40058")
assert 1/pi-t*(a(".25")+Y**2/(1-2*Y*t)+(Y+1/pi)*t)>c+a("3e-6")
assert A>1269 and c/A<a(".00025")
b=pi*c/(2*A**2)
r=b.sqrt()
eta=a(".0034")
q=p*(1-(1-eta)*b)
assert q>a(".6366195")
assert b>a("3.07e-7") and b<a("3.08e-7") and a(".000554")<r<a(".000555")
print("Y",Y.str(12),"b",b.str(16),"rho",r.str(14),"q",q.str(16))
gain=(1-eta)*b/(2*a(2).log())
print("gain",gain.str(16))
assert gain>a("2.2116e-7")
# Left
z=a("1.65")
gamma=a("5.1")
lam=a("2.2")
assert 2+20000*b-gamma/2<a("-.51")
assert 2*b+z*r<a(".001")
assert 2*T**3/3+300*a(".001")<a("2.89")
assert 88+300/a("1.5")+3*2*3/a("1.5")**2+2*(2/a("1.5"))**3<304
assert 304*8/6<406
assert q*a("2.89")/2<a(".921")
assert a(".921")*(1+eta)<gamma/(2*z*z)
xi=(1+eta-60*b)*b
assert xi**2/(2*(1+xi))>a(".50338")*b**2
assert 406*b+24*(4*b*b+z*z*b)<a(".00015")
assert a(".50338")-a(".00015")>a(".5032")
kappa=(lam+gamma/z)*r
assert kappa<a(".00294")
assert kappa+kappa**2/2+200*b<a(".00301")
print("Left edge C=-.5032 b^2 and saddle lower bound -.50301 b^2 passed")
# Local derivative bounds
for y,L in [(".51","2.61"),("1.2","22")]:
    vmax=(a(y)*pi).cosh()
    rmin=(1-(vmax/A)**2).sqrt()
    assert 2*vmax/(rmin*(1+rmin))<a(L)
assert 2*a("2.61")/a(".5")**2<24
assert a("2.61")/a(".5")<6
assert 2*a("22")/a(".2")**2<1101
assert (1101+154)*b<a(".0004")
assert 2*gamma/z**2<4
assert 6*gamma*r/z**3<a(".004")
assert (a(".159")*a(".5").sqrt()/(pi/4).cosh())>a(".08")
assert p/4>a(".159") and T/T.cosh()**2>a(".159")
assert a(".004")*a(".07")-a(".00025")-13*b>a(".0003")*a(".07")
assert 1/a(18)-9*a(".07")**2>a(".01")
assert T.log()-1-a(".001")>a("-.55")
assert -a("2.35").log()+a("1.001")*pi*a("2.56")/(pi*a("2.35")).sinh()+a(".00025")<a("-.84")
print("Short and long descent, connector margin passed")
# High energies and reconstruction
cut=a(".6")
assert a(".55")*cut**2+a("1.01")/(T-38*cut*r)<a(".85")
assert 4*a(3).sqrt()*a(".85")**a("1.5")/3<2
m=a("1e24")
assert m*(cut*r)**3>a("3.6e13")
assert 6700/(m*(cut*r)**3).sqrt()<a(".002")
assert a(".00019")*m*b*b>5*m.log()
assert eta>14*b
print("Saddle and finite reconstruction passed")
