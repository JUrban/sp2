"""Small fixed-point interval evaluator. Only integer operations on endpoints."""
from fractions import Fraction
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

S = 10**40


def I(x):
    if isinstance(x, Interval):
        return x
    assert isinstance(x, (int, str))
    r = Fraction(x) * S
    return Interval(r.numerator // r.denominator, -(-r.numerator // r.denominator))


class Interval:
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        y = I(other)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-I(other))

    def __rsub__(self, other):
        return I(other) + (-self)

    def __mul__(self, other):
        y = I(other)
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Interval(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I(other)
        assert y.lo > 0
        return self * Interval(S*S//y.hi, -(-S*S//y.lo))

    def __rtruediv__(self, other):
        return I(other) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        out = I(1)
        for _ in range(n):
            out *= self
        return out

    def __lt__(self, other):
        return self.hi < I(other).lo

    def __gt__(self, other):
        return self.lo > I(other).hi

    def sqrt(self):
        return Interval(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def exp(self):
        if self.hi < 0:
            return 1/(-self).exp()
        assert 0 <= self.lo and self.hi <= 16*S
        total = term = I(1)
        for k in range(1, 161):
            term = term*self/k
            total += term
        # The omitted terms have ratios <= 16/161.
        return Interval(total.lo, total.hi + term.hi)

    def cosh(self):
        z = self.exp()
        return (z + 1/z)/2

    def sinh(self):
        z = self.exp()
        return (z - 1/z)/2

    def tanh(self):
        z = (2*self).exp()
        return (z-1)/(z+1)

    def log(self):
        t = (self-1)/(self+1)
        assert I("-.5") < t < I(".5")
        z = t*t
        total = I(0)
        for k in reversed(range(80)):
            total = I(2)/(2*k+1) + z*total
        # 2 sum_{k>=80} (1/2)^(2k+1) < 1/S.
        assert 8*S < 3*2**161
        return t*total + Interval(-1, 1)

    def display(self, digits=12):
        """Return outward-rounded integer bounds in the given decimal units."""
        div = S // 10**digits
        assert div >= 1 and div*10**digits == S
        return f"[{self.lo//div}, {-(-self.hi//div)}] * 10^-{digits}"


def atan_recip(n):
    assert n >= 5
    # Alternating series through an even number of terms.
    total = sum(I((-1)**k)/((2*k+1)*n**(2*k+1)) for k in range(40))
    assert 81*n**81 > S
    return total + Interval(0, 1)


pi = 16*atan_recip(5)-4*atan_recip(239)
assert I("3.14159265358979323846264338327950") < pi < I("3.14159265358979323846264338327951")
