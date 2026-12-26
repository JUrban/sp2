"""Directed checks for linear Poisson tilt and variable lower-edge interpolation."""
from flint import arb, ctx
ctx.prec = 200
a = arb
pi = a.pi()
B = a("1e-16")
d = 2 * B
assert pi.tanh() / 2 - 8*d > a(".48")
e = (-2*pi).exp()
assert (1+e)/(1-e) < a("1.004")
assert 2*pi/(1-e)**2 < 7 and 2*pi**2*a("1.004")/(1-e)**2 < 23
assert a("1.004") + a("1.5")*7*4*e < 2
assert 2*a("1.004") + 2*7*2*e + a("1.5")*23*8*e < 4
assert pi.tanh()-d > a(".98")
assert 18+38/a(".48")+(8/a(".48"))**2 < 400
assert 2*(1+700*(B.sqrt()+d)) < a("2.00003")
f = (-3*pi/(1+d)).exp()
assert (1+f)/(1-f) < a("1.001")
assert pi.exp()/(1-f)**2 < 24
assert a(".999")-100*d-10**4*B.sqrt() > a(".9987")
assert a("1.009")**2 / (2*(1+a("1.009")*B)) > a(".508")
assert (20100+400*38)*B**a(".57") < a(".0001")
assert a("1e-6")+(10**4*B+6*400)*B**a(".57") < a(".0001")
k=a(".9987")
assert 2*k-k*k/2-120*B > a("1.498")
assert 2*B**a(".14") < a(".012")
assert 4*B**a(".29") < a(".0001")
assert pi*a(".99")/6 > a(".5") and pi/(6*a(".99")) < a(".55")
print("Uniform estimates for 0 < b <= 1e-16 passed")

# Arc computation
Y=a("6.77")
x0=a("4.136")
b=a("1.265e-27")
assert x0-1/(4*x0) > a("4.075")
e=(-2*pi*(Y-a("1e-5")-x0)).exp()
coeff=pi/(a(".4999999")*x0*x0)*(1+e)/(1-e)**3*((1/pi-4/pi**3)/4+a("2e-7"))
print("Sine coefficient",coeff.str(14))
assert coeff < a(".0175")
err=16*b
t=(-pi*Y).exp()
v=(pi*(Y+1)).exp()*err
assert 2/(1+t)-v > a("1.9999") and 2+v < a("2.0001")
assert 2*t+8*err < a("1e-8")
ay=a(1,a("1e-8"))
assert abs(1/ay-1)*8 + (8*a("2.0001")*t)**2*8/ay**3 < a("1e-5")
assert Y**2*a("2.0001")*t/ay**2 < a("1e-7")
assert a("1.9999")**2/(2*ay**2) > a("1.99")
ratio=a(".0175")/a("1.9999")*(pi*(2*x0+a(".00002")-Y)).exp()
print("Relative harmonic loss",ratio.str(14))
assert ratio < a(".981")
l=a(".98")
assert a(".9999")-a("1.0001")*l*l-2*a(".981")*(1-l) > 0
assert -a("1.0001")*l*l+2*a(".981")*l-a(".999") < 0
assert a("1.99")*a(".999") > a("1.98")
assert a("1.98")*Y**2*t*t < a("1e-6")

def moment(j):
    k=j*pi
    def primitive(x):
        return (x*x+2*x/k+2/k**2)/k
    return primitive(Y)-(-k).exp()*primitive(Y+1)

poisson=a("3.96")*pi*t**3*(moment(3)-2*moment(4)+moment(5))
bits=a(".99")*b/(2*a(2).log())
print("Poisson derivative lower estimate",poisson.str(14))
print("Explicit bit gain",bits.str(14))
assert poisson > b
assert bits > a("9e-28")
print("OK")
