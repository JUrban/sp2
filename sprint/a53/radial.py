"""Small rational checks used in the audit of the radial factor."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

# tan(4 atan(1/5)) = 120/119, and atan(120/119) - atan(1/239) = pi/4.
lower_pi = 16*sum(F((-1)**j, (2*j+1)*5**(2*j+1)) for j in range(4)) - F(4,239)
root = F(886226,10**6)
assert 4*root**2 < lower_pi
assert F(8,9) < F(95,100)**2

for n, divisor, error in ((1000, F('1.88'), F('1e-6')), (2000, F('1.885'), F('1e-12'))):
    # For 0<t<1, sqrt(1-t) >= 1-t, or use explicit sharper bounds.
    lastroot = 1-F(1,2*n)
    assert lastroot**2 < F(n+2,n+3)
    assert F(n+2,2)*F(95,100)**(n//2) < error
    lower = F(n+1,n+2) + root*F(n,n+1)*lastroot - error
    assert lower > divisor
    print(n, 'factor exceeds', (lower*10**9).__floor__()/10**9)

# A bound with a dimension-dependent divisor using
# n/(n+1)>=1-1/n and sqrt((n+2)/(n+3))>=1-1/(2n).
assert 1+F(3,2)*root < F('2.33')
assert F('1.886226')-F('2.33')/2000-F('1e-12')>F('1.885')
