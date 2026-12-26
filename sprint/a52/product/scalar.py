"""Fixed-point scalar enclosures for product and cap verification."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from enclose import I, Interval, S, pi

if not __debug__:
    raise RuntimeError("Enable assertions")


def lower(x):
    return Interval(x.lo, x.lo)


def upper(x):
    return Interval(x.hi, x.hi)


def hull(*xs):
    return Interval(min(x.lo for x in xs), max(x.hi for x in xs))


def sq(x):
    hi = max(x.lo**2, x.hi**2)
    lo = 0 if x.lo <= 0 <= x.hi else min(x.lo**2, x.hi**2)
    return Interval(lo//S, -(-hi//S))


def log12(n, d, direction):
    """Directed log(n/d) in units 1/S for 1 <= n/d <= 2."""
    assert d <= n <= 2*d
    direction = -direction  # +1 below means round the running series down
    # z = (x-1)/(x+1) <= 1/3. Tail after 44 terms <= (9/4) 3^-89 < 1/S.
    assert 9*S < 4*3**89
    z = ((n-d)*S*direction//(n+d))*direction
    z2 = ((z*z*direction)//S)*direction
    power = z
    out = 0
    for j in range(44):
        out += 2*power*direction//(2*j+1)
        power = ((power*z2*direction)//S)*direction
    return direction*out + int(direction < 0)


log2 = Interval(log12(2,1,-1), log12(2,1,1))
assert I(".693147180559945309417232121458") < log2 < I(".693147180559945309417232121459")


def log_one(n, direction):
    assert n > 0
    k = n.bit_length()-S.bit_length()
    if n << max(-k,0) < S << max(k,0):
        k -= 1
    val = log12(n << max(-k,0), S << max(k,0), direction)
    return val+k*(log2.hi if direction*k>0 else log2.lo)


def log(x):
    x = I(x)
    return Interval(log_one(x.lo,-1),log_one(x.hi,1))


def log_upper(x):
    y = log_one(x.hi, 1)
    return Interval(y,y)


def entropy(x):
    return (1+x)*log(1+x)-x*log(x)


def split(left,right,pred,depth=0):
    if pred(left,right):
        return 1
    assert depth < 50
    mid = (left+right)/2
    return split(left,mid,pred,depth+1)+split(mid,right,pred,depth+1)
