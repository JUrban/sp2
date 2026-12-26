"""Exact scalar comparisons for the audit of c598d86, using only rationals."""
from fractions import Fraction as Q
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def atan_sum(d, n):
    return sum(Q((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(n+1))


# tan(4 atan(1/5)) = 120/119, so 4 atan(1/5)-pi/4 = atan(1/239).
# The series for atan alternates. For e the tail from 1/7! has ratio <= 1/8.
pi_lo, pi_hi = Q('3.14'), Q(22, 7)
assert pi_lo < 16*atan_sum(5, 3) - 4*atan_sum(239, 4)
assert pi_hi > 16*atan_sum(5, 4) - 4*atan_sum(239, 3)
T_lo, T_hi = pi_lo/2, pi_hi/2
p_lo, p_hi = 1/T_hi, 1/T_lo
e_lo, e_hi = Q('2.71'), Q('2.72')
e6 = sum(Q(1, fac(k)) for k in range(7))
assert e_lo < e6 < e6 + Q(8, 7*fac(7)) < e_hi
ep = Q('1e-70')

# Energy normalization and half-strip.
assert (p_lo - Q('1e-40'))*(1+Q('1e-37')) > p_lo + Q('1e-38')
x0 = Q('4.4')
assert x0-1/(4*x0) > 2 and (x0-1/(4*x0)-2)**2 > 5
# The omitted Taylor tail has positive sign.
assert sum(Q((-1)**k * 3**(2*k+1), fac(2*k+1)) for k in range(6)) > Q('.14')
assert 1/(4*x0**2) < 2*Q('.14')/8
# h = exp(-pi Y). The displacement in z has modulus <= r0.
hl, hu = Q('1e-18'), Q('2e-14')
assert 13*pi_hi < 41 and e_hi**41 * hl < 1
assert Q('10.5')*pi_lo > 32 and e_lo**32 * hu > 1
r0 = Q('1e-30')
assert 1 < 2/(1+hu) - r0/hl and 2 + r0/hl < 3
al, au, du = Q('.07'), Q('.1'), Q('1e-13')
assert 3*hu < du and (1-du)/13 - r0 > al and 1/Q('10.5') + r0 < au
assert du/al**2 < Q('.5') and 13**2*r0 + du**2/al**3 < Q('.01')
assert 6*Q('4.41') + (pi_hi-6)*Q('10.5') < -3 and 6 < e_lo**3
assert au**2 + du**2 < Q('.011') and 3*hl**2/(8*Q('.011')) > Q('1e-35')
assert Q('1e-35') - Q('1e-37') > Q('1e-36')

# Rational tilt. For X <= .1 the second H is evaluated at |X/.3| <= 1/3.
B = 10**8
assert Q('10.5') * T_hi <= Q('16.5') and e_hi**33 < (B//5)**2
assert 13*T_lo > 20 and (e_lo**20 - 1)/2 > 2*B
assert (3-Q(1,9))/(1+Q(1,9))**3 > 2
assert (1-Q(3,4))/(1+Q(1,4))**3 > 2*Q('.3')**4
assert T_lo**2/2 > 1 and p_lo/2 > Q('.15')
c = Q('.9')
assert Q('.05')*T_hi < Q('.08') and 1-2*Q('.08') > c**2
assert 5*p_hi*(Q('1.6')*B**2/c**3 + (1/c+1)/5) < 10**20
assert Q('2.04')*T_hi < Q(29,9) and e_hi**29 < Q('25.5')**9
assert Q('2.04')*T_lo > 1 and 1/e_lo < Q('.5')
assert 5*p_hi*(Q('1.6')*13**2/c**3 + (13/c+1)/5) < 2000
for k in range(1,4):
    cauchy = fac(k) / Q('.04')**k
    assert 10**20 * cauchy < 10**28 and 2000*cauchy < 10**10

# Analytic bounds.
assert 2+Q('1.5')*pi_hi < 7
for initial, bounds in [(3,(8,38,300)), (7,(18,88))]:
    for k, upper in enumerate(bounds, 1):
        assert initial*fac(k)/Q('.4')**k <= upper
assert p_lo - Q('.0001')*38 > Q('.5')
assert p_lo/101 - 8*ep > Q('.005')
# exp(.4 pi)<4. At y>=10, y^j exp(-pi y) decreases for 0<=j<=3.
assert Q('.4')*pi_hi < Q(4,3) and e_hi**4 < 4**3
e10 = Q('1e-13')
assert 10*pi_lo > 31 and e_lo**31 * e10 > 1
assert (1+1/Q('9.6'))*8/(1-4*e10) < 20
assert 1/(1+((1+ep)/10)**2)-20*10*e10 > Q('.9')
assert 50*10**2*e10 < 1 and 250*10**3*e10 < 1

# Quantitative descent.
assert pi_hi**2 < 10 and pi_lo**3/6 > 5 and 2*pi_lo/3 > 2
assert sum(Q(10**k, fac(2*k)) for k in range(4)) + Q(10**4, fac(8))*Q(9,8) < 12
assert min(p_lo/25,T_lo/12**2) > Q('.01')
assert 1/(1-Q(10,128)) < Q('1.2')   # cosh(pi/8)
assert Q(2,3)/120 > Q(1,200)
assert Q(5,11) > Q(2,5) and Q(2,5)/200 == Q(1,500)
assert Q('.5') - 164*Q('.0001') > Q('1.0001')/500
assert Q('.25') - 26*Q('.0001') > Q('1.0001')/1000  # log(2)/2 > 1/4
assert p_hi < Q(2,3) and Q(1,18)-9*Q(1,20)**2 > Q(1,20000)
assert Q('1e-27')**8 < ep**3
v_min = Q('1e-27')/2
assert 77*10**28*ep < v_min/1000
assert (2*10**20+12*10**28)*ep < min(v_min/2000, Q(1,40000))

# Shifted primal line.
assert 18 + 38*200 + 8**2*200**2 < 10**7
assert 18 + 3/(Q('.9')*100) + 4/(Q('.9')**2*100) < 10**7
tiny = Q('1e-14')
assert T_lo - 8*(ep+tiny) > 1
assert 88+300+3*38*8+2*8**3 < 3000
assert (1+3000*(ep+tiny))/2 < Q('.5001')
goal = -Q('.51')*ep**2
assert 8*ep < r0 and 10**7*ep**2 + 10**20*ep - Q('1e-36') < goal
assert -Q('.15')*tiny**2*ep + (10**28+10**7)*ep**2 < goal
assert 1-10**10*(ep+tiny) > Q('.999')
assert Q('.5001')-Q('.999')-Q('.15')/10 < -Q('.51')
assert T_hi**2/30 + 100*Q('1e-35') < Q('.09')
assert (1-T_hi*ep/10)*(1+Q('.91')*ep) > 1+Q('.7')*ep
assert Q('.7')**2/(2*(1+Q('.7')*ep)) > Q('.2')

# Dual envelope, saddle coverage, reconstruction, tails and density.
assert T_hi**2/3 < 1 and ep**3 < Q('1e-52')**4
assert p_lo - Q('1e-52') > Q('.5')
assert ep < Q('1e-8')**8 and p_lo - 10*Q('1e-8') > Q('.5')
assert 2*88+2*10**10 < 10**11 and 10**11*ep < Q('.001')
assert ep < Q('1e-17')**4 and 200*10**10*Q('1e-17') < Q('.75')
assert 7+8*p_hi+ep*10**28 < 13
assert 18+38*p_hi+ep*10**28 < 43 and 88+300*p_hi+ep*10**28 < 281
assert Q(88,6)*8+2*10**10 < 10**11
assert Q('.51') > Q('.509') > Q('.501') + Q('.007')
assert Q(38,8) < 5
assert (p_lo - ep/10) > (1+Q('.3')*ep)*(p_lo*(1-ep/2)+5*ep**2)
assert (1+Q('.3')*ep)*(1-ep/2) < 1   # previous margin increases with p
assert sum(Q('.7')**j/fac(j) for j in range(4)) > 2 and 2*p_hi*Q('.7') < 1
print("c598d86 scalar comparisons passed in exact rational arithmetic")
