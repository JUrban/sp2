"""Directed checks on the numerical margins in finite.md and gamma.md."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
pi = A.pi()
e = A(1).exp()
log2 = A(2).log()
b = A(".318") * pi / (2 * (pi*A("4.0222")).cosh()**2)
rho = b.sqrt()
assert A("2.11357e-11") < b < A("2.11358e-11")
assert A("4.59e-6") < rho < A("4.6e-6")


def threshold(n, target):
    m = A(n)/2
    tau = m*b*b
    eta = 71*rho + (17 + tau.log()/2)/tau
    gain = (1-eta)*b/(2*log2)
    assert tau > 446 and 71*rho < eta < A(".046")
    assert gain > A(target)
    print(n, "gain above LP exponent", gain.str(18))
    return m, tau, eta


m, tau, eta = threshold(2*10**24, "1.45e-11")
threshold(10**27, "1.5239e-11")
ell = 1/(m*rho).sqrt()
assert 2000*(2*b+A(".3")*rho)**2 < 200*b
assert A("1.046")*13 < 14
assert 20462*b < rho
assert 18+32000/(e*tau)<100
assert m*b*rho > A("9e7")
assert 4*(2*10**24)**2 * (-m*b*rho+m*b*b).exp() < b/100
# All tail comparisons below decrease as m increases.
assert 2/(A("2.25")*tau)<A(".002")
assert 4/(m*rho)<A(".002")
assert A(".97")*(pi/220).sqrt()>A(".11")
assert (A(".11")-A(".012"))/(2*pi)>A(".01")
assert m*rho**3 > A("9.6e7")
assert (
    2*(pi/2)**2/3 + 300*(A(".823e-8")+A("2.02")*b)
    + 4000*A(".00023")+A(".036")+36000*rho
) < 4
for J, mv3 in [(4,A("9.6e7")),(400,A("1e12"))]:
    assert 21*ell+30*ell**2+100*J/(6*mv3.sqrt())<A(".008")
assert 7*(2*m).sqrt()*(-A("2e-11")*m*rho).exp()<A(".0001")
assert 4*2*pi*(2*m).sqrt()*4/b**2*(-A(".13")*m).exp()<A(".0001")
delta = A(".01")/m.sqrt()
assert delta < A(".001")*b
assert 200*delta < A(".01")*A(".24")
assert 16*delta < A("4e-10")*A(".24")
assert 100*A(".003").exp()/pi*(pi/A(".09")).sqrt()<200
assert 4*10**6*e**(-17)<A(".17")
print("PASS localized kernel and reconstruction")

k = A(512)
assert pi**2/18 < A(".55")
assert A("2.2")+2*(pi/2)**3/3 < 5
assert A(5)/(2*510) < A(".01")
assert k.sqrt()*e**(-k)*k**511/A.fac_ui(511) > A(".39")
assert 1/(2*(1-1/k.sqrt())) < A(".53")
assert A(".39")*(-A(".53")).exp() > A(".2")
assert 3*(k/4)**(A(1)/3)-1 > 14
assert 100/(3*14*A(14).sqrt())+16/(3*k.sqrt()) < 1
assert (A(388)/6/10**6+(k/10**12)**(A(3)/2)/(3*k.sqrt()))*100 < A(".007")
assert (pi/220).sqrt()-A(".007")-A(".002")>A(".1")
print("PASS gamma window")

# Uniformity for 3.7 <= Y <= 4.0222, and the alternative envelope.
large = A(".318") * pi / (2 * (pi*A("3.7")).cosh()**2)
assert large < A("2e-10")
assert large.sqrt() < A("1.415e-5")
assert 71*A("1.415e-5") + (17 + A(446).log()/2)/446 < A(".046")
assert 20462*large.sqrt() < 1
assert (
    2*(pi/2)**2/3 + 300*(A(".823e-8")+A("2.02")*large)
    + 4000*A(".00023")+A(".036")+36000*large.sqrt()
) < 4
assert 3088*large.sqrt() < 1
assert 512*A("1e-18") < 8*b*rho
t = A("1e27")*b*b
eta = 79*rho + (17+t.log()/2)/t
alt = (1-eta)*b/(2*log2)
assert alt > A("1.5239e-11")
print("PASS variable slit checks, gamma alternative at n=2e27", alt.str(18))

# The five-point corollary, using the constants checked by a14/duplicate.py.
assert 1+22*(-m*(A(".00005")-A("1e-7"))).exp() < 2
assert 592*(-m*(A(".00022")-A("1e-7"))).exp()<(-m*A(".0001")).exp()
assert 8*(-m*(2+A(".7").log())).exp()+8*(-m*A(".001")).exp()+4000*A(32).sqrt()*(-m*A(".00005")).exp()<1
b = A(".318") * pi / (2 * (pi*A("3.9541")).cosh()**2)
rho = b.sqrt()
assert A("3.24224e-11") < b < A("3.24225e-11")
threshold(2*10**24,"2.29e-11")
threshold(10**27,"2.3377e-11")
t = A("2e27")*b*b
assert (1-79*rho-(17+t.log()/2)/t)*b/(2*log2)>A("2.3377e-11")
