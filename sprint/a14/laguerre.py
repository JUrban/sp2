"""Directed checks replacing low.py at heights near 2.23."""
from flint import arb as a, ctx
if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")
ctx.prec=128
pi=a.pi()
T=pi/2
p=1/T
eta=a(".009")
for height,angle,slope,g in [("2.22379","2.1215",".31348","1.2034e-6"),("2.23694","2.135",".31362","1.1085e-6")]:
    Y=a(height)
    A=(pi*Y).cosh()
    c=a(slope)
    t=(-pi*Y).exp()
    x=(Y+t/2)/(1-2*Y*t)
    assert x-1/(4*x)>a(angle)
    assert 1/pi-t*(a(".25")+Y**2/(1-2*Y*t)+(Y+1/pi)*t)>c+a("3e-6")
    assert A>540 and c/A<a(".00059")
    b=pi*c/(2*A**2)
    r=b.sqrt()
    q=p*(1-(1-eta)*b)
    assert q>a(".6366")
    assert b>a("1.54e-6") and b<a("1.69e-6") and a(".00124")<r<a(".001300")
    print("Y",Y.str(12),"b",b.str(16),"rho",r.str(14),"q",q.str(16))
    gain=(1-eta)*b/(2*a(2).log())
    print("gain",gain.str(16))
    assert gain>a(g)
# Use worst-case bounds for both
b=a("1.69e-6")
r=a(".0013")
A=a("540")
z=a("1.55")
gamma=a("5.2")
lam=a("2.2")
assert 2+20000*b-gamma/2<a("-.55")
assert 2*b+z*r<a(".0021")
assert 2*T**3/3+300*a(".0021")<a("3.22")
assert 88+300/a("1.5")+3*2*a("3.22")/a("1.5")**2+2*(2/a("1.5"))**3<304
assert 304*8/6<406
assert p*a("3.22")/2<a("1.026")
assert a("1.026")*(1+eta)<gamma/(2*z*z)
xi=1+eta-60*b
assert xi**2/(2*(1+(1+eta)*b))>a(".5089")
assert 406*b+24*(4*b*b+z*z*b)<a(".0008")
kappa=(lam+gamma/z)*r
assert kappa<a(".00723")
assert kappa+kappa**2/2+200*b<a(".0076")
print("Left edge C=-.508 b^2 and saddle lower bound -.5076 b^2 passed")
for y,L in [(".51","2.61"),("1.2","22")]:
    vmax=(a(y)*pi).cosh()
    rmin=(1-(vmax/A)**2).sqrt()
    assert 2*vmax/(rmin*(1+rmin))<a(L)
assert 2*a("2.61")/a(".5")**2<24
assert a("2.61")/a(".5")<6
assert 2*a("22")/a(".2")**2<1101
assert (1101+154)*b<a(".0022")
assert 2*gamma/z**2<5
assert 6*gamma*r/z**3<a(".012")
assert p/(1+a("1.5")**2)**2>a(".05") and T/(a("1.5")*T).cosh()**2>a(".05")
assert a(".05")*a(".5")/(pi/6).cosh()>a(".02")
assert p/4>a(".159") and T/T.cosh()**2>a(".159")
assert a(".4")*a(".159")/(pi/4).cosh()*(2/pi-4/pi**2)>a(".011")
assert a(".011")*a(".07")-a(".00059")-13*b>a(".0003")*a(".07")
assert 1/a(18)-9*a(".07")**2>a(".01")
assert T.log()-1-a(".001")>a("-.55")
assert -a("2.1").log()+a("1.001")*pi*a("2.33")/(pi*a("2.1")).sinh()+a(".00059")<a("-.72")
print("Short and long descent, connector margin passed")
cut=a(".6")
assert a(".55")*cut**2+a("1.01")/(T-38*cut*r)<a(".86")
assert 4*a(3).sqrt()*a(".86")**a("1.5")/3<2
m=a("1e24")
b=a("1.54e-6")
r=a(".00124")
assert m*(cut*r)**3>a("4e14")
assert 6700/(m*(cut*r)**3).sqrt()<a(".001")
assert a(".0004")*m*b*b>5*m.log()
assert eta>14*a("1.69e-6")
print("Saddle and finite reconstruction passed")
