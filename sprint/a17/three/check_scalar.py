"""Check the cost conversion for the 3+2 split with rational arithmetic."""
from fractions import Fraction as F

VALUES = [25*k*k for k in range(11)] + [
    3035, 3650, 4325, 5050, 6050, 7400, 8300, 8950, 9500, 10000,
]
C = F(7, 3)


def p(t):
    def w(t):
        return 52*t*t/(16+36*t)
    return 2*(1-w(t)-w(1-t))


def u(t):
    return 30*t*(1-t)/(21+16*t*(1-t))


KNOTS = [(F(k, 20), F(v, 10000)) for k, v in enumerate(VALUES)]


def slab(a, b, same):
    """Build the interval of admissible alpha for m in [a,b]."""
    m = b
    if same:
        constraints = [(3+4*a, 4*(1-a), C),
                       (3+4*a-3*m*m, 4*(1-a)-3*m*(1-m)/2, C-3*u(m))]
    else:
        constraints = [(F(16, 9)+4*a, 4*(1-a), C)]
    lo, hi = 0, 100
    k = int(20*b)
    last = KNOTS[k][1]+(20*b-k)*(KNOTS[k+1][1]-KNOTS[k][1])
    for Q, G, D in constraints:
        assert Q > 0 and G >= 0 and D > 0
        lo = max(lo, G/Q)
        for t, f in KNOTS[:k+1]+[(b, last)]:
            # alpha * r <= s
            r = t*t - Q*p(t)/D
            s = f - t*t - G*p(t)/D
            if r > 0:
                hi = min(hi, s/r)
            elif r < 0:
                lo = max(lo, s/r)
            else:
                assert s >= 0
    return lo <= hi


def check():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    for t, y in KNOTS:
        assert t*t <= y <= t
        if t < 1:
            assert y-t*t >= (t*t-F(3,5)*p(t))/50
    m = F(82, 100)
    assert (F(16,9)+4*m)*p(m)/m**2 > C
    assert (3+4*m-3*m*m)*p(m)/m**2 + 3*u(m) > C
    for same in (False, True):
        for j in range(820, 980):
            a, b = F(j, 1000), F(j+1, 1000)
            if not slab(a, b, same):
                raise AssertionError((same, j))
    print("Scalar verified")


if __name__ == "__main__":
    check()
