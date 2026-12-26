"""Rational endpoint checks for the slit theorem, independent of Arb.

All proof comparisons use fractions. The floats in the printed reports
are only for orientation. See README.md for the analytic reductions.
"""
from fractions import Fraction as Q
from math import factorial, floor

if not __debug__:
    raise RuntimeError("Run without -O")


def atan_recip(k):
    # Partial sum through a negative term, then through a positive one.
    a = sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(12))
    return a, a + Q(1, 25*k**25)


a, A = atan_recip(5)
b, B = atan_recip(239)
L, H = Q("3.14159265358"), Q("3.14159265360")
assert L < 16*a - 4*B < 16*A - 4*b < H  # Machin's identity
lo, hi = 2/H, 2/L                       # bounds on p


def exp_bound(x, upper=False):
    """Lower or upper rational bound for exp(x), x >= 0."""
    x = Q(x)
    assert 0 <= x < 20
    term = total = Q(1)
    for k in range(1, 97):
        term *= x/k
        total += term
    if upper:
        total += (term*x/97) / (1-x/98)
    scale = 10**20
    return Q(floor(total*scale) + int(upper), scale)


def cosh_bound(x, upper=False):
    e = exp_bound(x, upper)
    return (e+1/e)/2


def sinh_lower(x):
    e = exp_bound(x)
    return (e-1/e)/2


def tanh_lower(x):
    e = exp_bound(2*x)
    return (e-1)/(e+1)


# A12 elementary and descent constants
assert 2+3*H/2 < 7
for base, limits in [(3,[8,38,300]), (7,[18,88])]:
    for k, bound in enumerate(limits,1):
        assert base*factorial(k)/Q(".4")**k < bound
assert 1 < L**2/6 and H**2/6 < 2 and H**2/20 < 1
assert cosh_bound(H,True) < 12 and cosh_bound(H/8,True) < Q("1.2")
assert min(lo/25,L/(2*12**2)) > Q(".01")
assert Q(2,3)/120 > Q(1,200)
assert lo-38*Q(".0001") > Q(".5")
assert L**3/6 > 5 and 2*L/3 > 2 and H**2/2 < 5
assert min(Q(5,11),Q(2,5))/200 >= Q(1,500)
assert Q(".5")-164*Q(".0001") > Q("1.0001")/500
# log(2) >= 1/2
assert Q(".25")-26*Q(".0001") > Q("1.0001")/1000
assert hi < Q(2,3) and tanh_lower(L/2) > Q(".5")
assert Q(1,18)-9*Q(".05")**2 > Q(1,20000)
print("A12 descent checks passed")

# Midline and square root. Throughout 0 < b <= B, sqrt(b) <= g, d <= dmax.
Y, c = Q("3.7"), Q(".318")
t = 1/exp_bound(L*Y)
A = Q(54000)
B = Q("2e-10")
g, dmax = Q(".00001415"), 2*B
assert g*g > B and dmax < Q(".0001")
assert cosh_bound(L*Y) > A and H*c/(2*A*A) < B
assert c/A < Q("6e-6") and 2*Y*t < 1
margin = lo-(2*Y+hi)*t*t - t/2 - 2*Y**2*t/(1-2*Y*t)
assert margin > Q(".636370") > Q(".6361") > 2*c
print("Lower bound on slit coefficient exceeds", floor(margin*10**6), "millionths")
r = 1-144/A**2
rp = 144*H/(A**2*r)
assert r > Q(".999")
assert 2/(r*(1+r)) < Q("1.00001")
assert 24*(H+rp*(1/r+1/(1+r)))/(r*(1+r)) < 40
assert Q("1.00001")+Q(".002")+60*g < Q("1.01")
assert 1-40*dmax-Q(".002")-60*g > Q(".997")
assert 12*Q(".1")*B*g/Q(".5")**3 < 1

# Right-boundary Taylor bounds
assert tanh_lower(L)/2-8*dmax > Q(".48")
tau = 1/exp_bound(L*Q("1.6"))
assert 2/(1-tau) < 3 and Q("1.25")+3*(2+Q("1.25"))*tau < 2
assert tanh_lower(L)-5*dmax > Q(".98")
for k, (local, goal) in enumerate([(8,17),(38,80),(300,625)],1):
    assert local/Q(".48") <= goal
    assert 2*factorial(k)/(Q(".4")**k*Q(".98")) <= goal
assert 88+625+3*17*80+2*17**3 < 15000
assert 2+15000*8*B/6 < Q("2.00002")
assert 2*(1-40*(dmax+Q(".3")*g)) > Q("1.999")
assert 19*hi < 13
assert 2-Q(".99")-(2*Q(".99")+76*hi)*B > Q("1.009")
assert Q("1.009")**2/(2*(1+Q("1.009")*B)) > Q(".508")
assert 13*Q("1.009") < 14 < 6/(Q(".01")+Q(".3")**2)
assert Q("2.00002")-6*Q(".09")/Q(".10") < -Q(".506")
assert Q("2.00002")-Q("1.999")-Q(".508") < -Q(".506")
print("Tilt and displaced boundary checks passed")

# Low saddles and leading phase at zero
assert (1240+76*Q("1.01"))*B < Q(".5")/1000
assert (41+76*Q("1.01"))*g < Q(".003")
assert Q("12e-6")+12*Q("1.01")*B < Q(1,40000)
assert -2+176*B+Q("1.01") < 0
assert -Q(".997")**2/2 -120*B-2*(Q("1.00001")-Q(".997")) > -Q(".504")
assert 6*g < Q(".01") and 1-(H*Q(".005"))**2/6 > Q(".99")
assert L*Q(".99")/6 > Q(".5") and H/(6*Q(".99")) < Q(".55")
assert L/2-38*3*g > 1
assert Q(".55")+Q("1.01")/9 < 1 and Q(".5")-Q("1.01")/9 > 0
assert lo-9*B > Q(".5")
assert 108*g < Q(".0016")
assert Q(".002")-Q(".0016") > Q(".506")*B
assert Q(".001") > Q(".506")*B

# Truncated shift and the real reconstruction interval
y = Q("3.5")
assert Q("3.65")**2 > 1+y*y
assert (1+dmax)/y**2 + H*Q("3.65")/sinh_lower(L*y) < Q(".084")
assert exp_bound(Q("1.15")+(1+dmax)*Q(".084"),True) < y
assert Q("1.15")-Q("6e-6") > Q("1.14") > Q("1.01") > 1+Q(".504")*B**2
assert 1-Q(".99")-(Q(".99")+19*hi)*B > Q(".009")
print("Saddles, high tail and reconstruction checks passed")

# Packet hypotheses and gain. Log(2) < .69315 by exponentiation.
assert lo*(1-Q(".99")*B) > Q(".6366")
log2_upper = Q(".69315")
assert exp_bound(log2_upper) > 2
for y, threshold, claim in [(Q("4.023"), Q("3.96"), Q("1.5e-11")),
                            (Q("4.295"), None, Q("2.71e-12"))]:
    ratio = y-1/(4*y)
    if threshold is None:
        assert ratio>2 and (ratio-2)**2>5
    else:
        assert ratio > threshold
    b_lo = L*c/(2*cosh_bound(H*y,True)**2)
    gain_lo = Q(".99")*b_lo/(2*log2_upper)
    assert gain_lo > claim
    print("Y0 =",y,"b and gain lower estimates (rounded):",float(b_lo), float(gain_lo))
