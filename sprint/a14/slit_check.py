"""Directed interval checks for the slit argument in slit.md."""
from flint import arb, ctx
ctx.prec = 200
a = arb
pi = a.pi()
Y = a("3.7")
t = (-pi*Y).exp()
c = a(".318")
A = (pi*Y).cosh()
b = a("2e-10")
d = 2*b
assert A > 54000 and pi*c/(2*A*A) < b
assert c/A < a("6e-6") and 2*Y*t < 1
margin = 2/pi-(2*Y+2/pi)*t*t - t/2 - 2*Y**2*t/(1-2*Y*t)
print("Slit margin times exp(pi Y) >=",margin.str(16))
assert margin > a(".6361")
assert pi.cosh() < 12
r = a(1,144/A**2)
rp = 144*pi/(a(".999")*A**2)
assert 2/(r*(1+r)) < a("1.00001")
assert 2*12*(pi+rp*(1/r+1/(1+r)))/(r*(1+r)) < 40
assert a("1.00001")+a(".002")+60*b.sqrt() < a("1.01")
assert 1-40*d-a(".002")-60*b.sqrt() > a(".997")
assert 12*b*a(".1")*b.sqrt()/a(".5")**3 < 1
assert pi.tanh()/2-8*d > a(".48")
assert a("1.25")+a("1.625")*3*2*(-pi*a("1.6")).exp() < 2
assert pi.tanh()-5*d > a(".98")
for k, fac, dz, lim in [(1,1,8,17),(2,2,38,80),(3,6,300,626)]:
    assert dz/a(".48") <= lim
    assert 2*fac/(a(".4")**k*a(".98")) <= lim
assert 88+626+3*17*80+2*17**3 < 15000
assert 2*(1+15000*d) < a("2.00002")
assert 2*(1-40*(d+a(".3")*b.sqrt())) > a("1.999")
assert 2-a(".99")-2*a(".99")*b-76*b*2/pi > a("1.009")
assert 19*2/pi < 13
assert a("1.009")**2 / (2*(1+a("1.009")*b)) > a(".508")
assert a("2.00002")-a("1.999")-a(".508") < -a(".506")
assert (1240+76*a("1.01"))*b < a(".5")/1000
assert (41+76*a("1.01"))*b.sqrt() < a(".003")
assert a("12e-6")+12*a("1.01")*b < a(1)/40000
k=a(".997")
assert 2*k-k*k/2-120*b-2*a("1.00001") > -a(".504")
assert pi*a(".99")/6 > a(".5") and pi/(6*a(".99")) < a(".55")
assert pi/2-38*3*b.sqrt()>1
assert a(".55")+a("1.01")/9 < 1
assert 4*27*b.sqrt() < a(".0016")
Y=a("3.5")
assert (1+d)/Y**2+pi*(1+Y**2).sqrt()/(pi*Y).sinh() < a(".084")
assert -Y.log()+(1+d)*a(".084") < -a("1.15")
assert a("1")-a(".99")-(a(".99")+19*2/pi)*b > a(".009")
print("Uniform estimates for Y0 >= 3.7 passed")
for Y, threshold, claim in [
   (a("4.295"), 2+a(5).sqrt(), a("2.71e-12")),
   (a("4.136"), a("4.075"), a("7.38e-12")),
   (a("4.023"), a("3.96"), a("1.50e-11")),
]:
    b=pi*c/(2*(pi*Y).cosh()**2)
    gain=a(".99")*b/(2*a(2).log())
    print("Y0",Y.str(8),"b",b.str(16),"gain",gain.str(16))
    assert Y-1/(4*Y) > threshold
    assert gain > claim
print("OK")
