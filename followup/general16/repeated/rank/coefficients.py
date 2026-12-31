"""Independent algebraic check using positive polynomial coefficients."""

from fractions import Fraction as Q
from itertools import zip_longest


class Poly(tuple):
    def __new__(cls, *args):
        return super().__new__(cls, map(Q, args))

    def __add__(self, b):
        if not isinstance(b, Poly):
            b = Poly(b)
        return Poly(*(i + j for i, j in zip_longest(self, b, fillvalue=0)))

    def __mul__(self, b):
        if not isinstance(b, Poly):
            b = Poly(b)
        c = [Q(0)] * (len(self) + len(b) - 1)
        for i, s in enumerate(self):
            for j, t in enumerate(b):
                c[i + j] += s * t
        return Poly(*c)

    __radd__ = __add__
    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1) * b


def verify(i, a, b):
    # F=f/u, s=sn/(u*sd)
    f = Poly(a, b)
    u = Poly(1, 1)
    q = f - 8 * u
    d = 16 * u - f
    if i < 2:
        sn = Q(447, 100) * u - Q(6, 5) * d
        sd = Poly(1)
    elif i < 4:
        sn = Q(99, 20) * u - Q(3, 2) * d
        sd = Poly(1)
    else:
        sn = f * (q - 6 * d) - d * q
        sd = 2 * (q - 6 * d)
    assert min(q) > 0 and min(d) > 0 and min(sn) > 0 and min(sd) > 0
    hn = (2 * q + u) * f * u * sd * sd
    hd = q * (f * u * sd * sd + 2 * sn * sn)
    if i < 2:
        p = 3 * f - 32 * u
        wn = u * (3 * f + 2 * p)
        wd = 2 * f * p
    else:
        wn = Poly(0)
        wd = Poly(1)
    # R=16-F-1/50-h-w
    n = (d - Q(1, 50) * u) * hd * wd - u * (hn * wd + wn * hd)
    r = u * hd * wd
    assert min(n) > 0 and min(r) > 0
    m = (1, 1, 2, 1, 1, 0)[i]
    t = f - Q(40, 3) * u if i else Poly(0, 0)
    assert min(t) >= 0
    g = 4 * n * n * u + 4 * m * t * n * r - m * m * r * r * u
    assert min(g) > 0

    def report(z):
        return (len(z) - 1, int(10**6 * min(z) / max(z)))

    print(a, b, report(n), report(r), report(g))


if __name__ == "__main__":
    steps = [Q(1299, 100), Q(40, 3), Q(128, 9), Q(512, 35), Q(15), Q(136, 9), Q(78, 5)]
    for i, (a, b) in enumerate(zip(steps, steps[1:])):
        verify(i, a, b)
