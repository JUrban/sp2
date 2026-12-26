"""Directed scalar checks for the packing audit. Run from the repository root."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()

def show(label, value):
    print(label, value.str(17))

# Short packet comparison. Counterexample at c=.55, corrected bound at c=.56.
c = A(".55")
s = (1-c*c).sqrt()
u = (1/s - 1)/2
assert A(".318")/(1-c) < A(".72")
assert c*(1-c)/(4*u*s**3) < A("1.5")
c = A(".56")
s = (1-c*c).sqrt()
assert ((1+s)/(1-s)).log() > 2
assert (1+s)/(c*(1+c)) > 2
c = 1-A(".318")/A(".72")
assert c < A(".56")
u = (1/(1-c*c).sqrt() - 1)/2
entropy = 2*((1+u)*(1+u).log()-u*u.log())
show("B(.72)", entropy)
assert entropy < A(".95")*A(".72")
assert 4*A(".15") < A(".636")
assert A(".95")*A("1.004") < A(".957")

# Long packet comparison. Monotonicity of the shift margin.
D = A("4.075")
Dmax = 2+A(5).sqrt()
C = (D-1/D)/4
shift = (1-A(".91"))**2
assert C > A(".957")
assert 1-Dmax*shift > 0
assert A(".72")/4 - shift/(1-Dmax*shift) > 0
margin = A(".72")*(C-A(".91")) + (1-D*shift).log()
show("long margin", margin)
assert margin > A(".0005")
x0 = A("4.136")
assert x0-1/(4*x0) > D

# Moving lower edge. This direct expression bounds sine integral and harmonics
# for all delta in [0,dmax] and x >= Y0 - eps.
def coeff(Y0, dmax, eps, two_obstacles):
    Hmin = A(".5")-dmax
    t = (-2*pi*(Y0-eps-x0)).exp()
    assert t < 1
    integral = ((pi-2)/(2*pi**3) if two_obstacles
                else (pi*pi-4)/(4*pi**3))
    # Since both arguments move by <= delta, and stay in [0,1/2],
    # the square changes by <= delta.
    return pi*(1+t)*(integral+dmax)/(Hmin*x0**2*(1-t)**3)

# Evaluate I_k = int_0^1 (Y+t)^2 exp(-k*pi*t) dt with a positive series.
# Expand exp(k*pi*(1-t)). Term j in the moment of order r after
# integration is (k*pi)^j * r! / (j+r+1)!. For j >= 100 the ratio < 1/2.
def I(Y, k):
    h = k*pi
    assert h/100 < A(".5")
    def moment(r):
        part = A(1)/(r+1)
        total = part
        for j in range(1,101):
            part *= h/(j+r+1)
            total += part
        return (-h).exp()*(total+A(0,part))
    return Y**2*moment(0) + 2*Y*moment(1) + moment(2)

def audit(Y0, b, dmax, coeffmax, amax, target_B, target_bits, two_obstacles):
    Y0,b,dmax,coeffmax,amax,target_B,target_bits = map(
        A,(Y0,b,dmax,coeffmax,amax,target_B,target_bits))
    print("Y0 =", Y0.str(5))
    assert 4 < Y0 and Y0+1 < 8
    assert 0 < b and b <= A("1e-16")
    assert 2/pi*(1-A(".99")*b) > A(".636")
    eps = A("1e-5")
    E = (-pi*Y0).exp()
    lo = 2/(1+E) - 16*b*(pi*(Y0+1)).exp()
    hi = 2 + 16*b*(pi*(Y0+1)).exp()
    assert lo > A("1.9999") and hi < A("2.0001")
    ayerr = 2*E + 8*16*b
    assert ayerr < A("1e-8")
    aymin = 1-ayerr
    assert (1+ayerr)/Y0 < amax
    # x=Y/(aY)/(1+(D0/a)^2), and y<=D0/a^2.
    assert 8/aymin*(ayerr+(8*hi*E/aymin)**2) < eps
    assert hi*E*Y0**2/aymin**2 < dmax
    assert lo**2/(2*(1+ayerr)**2) > A("1.99")
    assert dmax**2/(2*x0**2) < A(".0001")
    assert A("1.0001")*(1-3*dmax**2/x0**2) > 1
    c = coeff(Y0, dmax, eps, two_obstacles)
    show("sine coefficient bound", c)
    assert c < coeffmax
    loss = coeffmax*(pi*(2*x0+2*eps-Y0)).exp()/A("1.9999")
    show("loss parameter", loss)
    assert loss < A(".981")
    l = A(".98")
    assert A(".9999") > A(".999")
    assert A(".9999") - A("1.0001")*l**2 - 2*A(".981")*(1-l) > 0
    assert -A("1.0001")*l**2 + 2*A(".981")*l - A(".999") < 0
    assert A("1.99")*A(".999") > A("1.98")
    assert A("1.98")*Y0**2*E**2 < A("1e-6")
    assert amax*A("1e-6").exp() < 1
    lower = A("3.96")*pi*E**3*(I(Y0,3)-2*I(Y0,4)+I(Y0,5))
    bits = A(".99")*b/(2*A(2).log())
    show("Poisson derivative lower estimate", lower)
    show("bit gain lower estimate", bits)
    assert lower > target_B and target_B > b
    assert bits > target_bits

audit("6.77","1.265e-27","1e-7",".0175",".15","1.266e-27","9e-28",False)
audit("6.47","1.9609e-26","1.3e-7",".0068",".16","1.96097e-26","1.4e-26",True)
print("All checks passed.")
