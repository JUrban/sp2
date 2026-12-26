"""Small fixed-point interval toolkit using only Python integers."""
from fractions import Fraction
from functools import cache
from math import isqrt, factorial

if not __debug__:
    raise RuntimeError("Enable assertions")

Q=10**62


def up(n,d):
    assert d>0
    return -((-n)//d)


def interval(a,b):
    return Box(asbox(a).lo,asbox(b).hi)


def asbox(x):
    if type(x) is Box:
        return x
    assert type(x) in (str,int,Fraction)
    v=Fraction(x)*Q
    return Box(v.numerator//v.denominator,up(v.numerator,v.denominator))


class Box:
    __slots__=("lo","hi")
    def __init__(self,l,h):
        assert type(l) is type(h) is int and l<=h
        self.lo=l
        self.hi=h

    def __add__(self,x):
        x=asbox(x)
        return Box(self.lo+x.lo,self.hi+x.hi)

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,x):
        return self + (-asbox(x))

    def __rsub__(self,x):
        return -self + x

    def __mul__(self,x):
        x=asbox(x)
        p=[u*v for u in (self.lo,self.hi) for v in (x.lo,x.hi)]
        return Box(min(p)//Q,up(max(p),Q))

    def __pow__(self,i):
        assert type(i) is int and i>=0
        if not i:
            return asbox(1)
        if i%2:
            return Box(self.lo**i//Q**(i-1),up(self.hi**i,Q**(i-1)))
        return abs(self)._pospow(i)

    def _pospow(self,i):
        return Box(self.lo**i//Q**(i-1),up(self.hi**i,Q**(i-1)))

    def __abs__(self):
        if self.lo>=0:
            return self
        if self.hi<=0:
            return -self
        return Box(0,max(-self.lo,self.hi))

    def inv(self):
        if self.hi<0:
            return -(-self).inv()
        assert self.lo>0
        return Box(Q*Q//self.hi,up(Q*Q,self.lo))

    def __truediv__(self,x):
        return self*asbox(x).inv()

    def __rtruediv__(self,x):
        return self.inv()*x

    def __lt__(self,x):
        return self.hi<asbox(x).lo

    def __gt__(self,x):
        return self.lo>asbox(x).hi

    def __repr__(self):
        def show(i):
            whole,frac=divmod(abs(i),10**15)
            return ("-" if i<0 else "")+str(whole)+f".{frac:015d}"
        return "["+show(self.lo//10**47)+", "+show(up(self.hi,10**47))+"]"

    __radd__=__add__
    __rmul__=__mul__


def sqrt(x):
    x=asbox(x)
    assert x.lo>=0
    return Box(isqrt(x.lo*Q),isqrt(x.hi*Q)+1)


def small_log(a,b):
    """Enclose log(a/b) for 1 <= a/b <= 2 by log-atanh series."""
    assert b<=a<=2*b
    z=asbox(Fraction(a-b,a+b))
    s=z*z
    # atanh(z) through degree 159. The tail after doubling is <1/Q.
    assert 18*Q<8*161*3**161
    lo=hi=0
    for k in range(159,0,-2):
        lo=lo*s.lo//Q+Q//k
        hi=up(hi*s.hi,Q)+up(Q,k)
    return 2*z*Box(lo,hi)+Box(0,1)


LOG2=small_log(2,1)


@cache
def integer_log(n):
    assert n>0
    k=n.bit_length()-Q.bit_length()
    if (n<<max(-k,0)) < (Q<<max(k,0)):
        k-=1
    return k*LOG2+small_log(n<<max(-k,0),Q<<max(k,0))


def log(x):
    x=asbox(x)
    return Box(integer_log(x.lo).lo,integer_log(x.hi).hi)


def atan_inv(n):
    x=Fraction(1,n)
    low=sum(((-1)**i)*x**(2*i+1)/(2*i+1) for i in range(60))
    return interval(low,low+x**121/121)


PI=16*atan_inv(5)-4*atan_inv(239)
assert PI>asbox("3.14") and PI<asbox("3.15")


def sin(x):
    x=asbox(x)
    assert x>0 and x<1
    # Alternating Taylor polynomial and first omitted term.
    return sum(((-1)**k)*x**(2*k+1)/factorial(2*k+1)
               for k in range(25)) - interval(0,x**51/factorial(51))

def cube_root(n):
    assert type(n) is int and n>0
    t=n*Q**3
    r=1<<((t.bit_length()+2)//3)
    while True:
        k=(2*r+t//(r*r))//3
        if k>=r:
            break
        r=k
    assert r**3<=t<(r+1)**3
    return Box(r,r+1)
