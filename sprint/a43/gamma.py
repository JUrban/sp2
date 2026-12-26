"""Directed checks for gamma.md from the repository root.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 1 venv/bin/python sprint/a43/gamma.py
"""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
pi = A.pi()
T = pi/2
p = 1/T
m = A(10)**12
sigma = A("1e-4")
k = A(32)
h = 2*sigma
assert m*sigma**3 > A(".99999")
# Fourier inversion
assert pi**2/18 < A(".55")
assert A("2.2")+2*T**3/3 < 5
cut = 5*8/(2*30)*3/(8*A(5).sqrt())
assert cut < A(".112")
r = 1/k.sqrt()
assert (-k).exp()*k**31*k.sqrt()/A.fac_ui(31) > A(".39")
assert r-(1-1/k)/(2*(1-r)) > A("-.42")
gmin = A(".39")*A("-.42").exp()
assert gmin > A(".25")
assert k.sqrt()/(m*h) < A(".01")
assert 8*sigma/A("1.98") < -A(".99").log()
assert T/2 < 1 and T/2-1-(T/2).log() > A(".02")
assert m.log()+1-A(".02")*(m-1) < A(".001").log()
avg = A(".99")*gmin - cut - A(".001")
assert avg > A(".1")
print("Dilation lower bound", avg.str(10))
# Local derivative and integral errors
c = A(".31")
u = pi/100
assert u.cosh()-1 < A(".51")*u*u
assert pi > A("3.06")
assert p-150/A(100)**2 > 2*c
assert 2*c < A(2).log()
assert 8*sigma < 1
assert 300*(1+16*sigma) < 301
assert (T*T+76*8*sigma)/2 < A("1.27")
assert 6*7/A(".4")**3+24*p*3/A(".4")**4 < 2500
assert 2*T*T/3 < A("1.65")
J = (A("1.65")+2500*h)/8+(301+2500*A(2).sqrt())*sigma/2
assert J < A(".461")
err = (A(".461")/6+1/(3*k.sqrt()))/c**2
assert err < A("1.42")
print("Cubic error",err.str(10))
# Tails and final reduction
assert (-c*k).exp()/(c*k.sqrt()) < A(".001")
assert pi*k.sqrt()/2**15 < A(".001")
assert A(".01")-h > A(".009")
assert pi*(1+h)*(2*m).sqrt()*(-c*m*A(".009")*A(".0001")).exp() < A(".001")
lower = (pi/A("1.27")).sqrt()-A("1.422")
assert lower > A(".1")
assert lower/(2*pi*A(2).sqrt()) > A(".001")
assert 1000*m.sqrt()*(4+40*m)+40*m < m*m
print("Normalized saddle lower bound",lower.str(10))
