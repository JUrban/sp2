"""Directed scalar checks for the packet audit and cap improvement.

All comparisons use integers or fractions.  Logarithms use a fixed-point
upper Taylor bound for 2 atanh(t), 0 <= t <= 1/3, after binary reduction.
Run from the root with venv/bin/python sprint/a26/check.py.
"""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("The verifier requires assertions")
S = 10**23
m = 10**24
q = Q(".6366")
tol = Q("1e-7")


def ceil_div(a, b):
    return -(-a // b)


def reduced_log(p, r):
    # For p/r in [1,2], return an upper bound scaled by S.
    assert r <= p <= 2*r
    if r == p:
        return 0
    x = ceil_div(S*(p-r), p+r)
    t = ceil_div(x*x, S)
    y = x
    z = 0
    for j in range(25):
        z += ceil_div(y, 2*j+1)
        y = ceil_div(y*t, S)
    # The series tail from power 51 is bounded by 3 / 3**51.
    return 2*z + ceil_div(3*S, 3**51)


def log_upper(x):
    x = Q(x)
    assert x >= 1
    p, r = x.numerator, x.denominator
    e = p.bit_length()-r.bit_length()
    if p < r << e:
        e -= 1
    return Q(e*LOG_TWO + reduced_log(p, r << e), S)


LOG_TWO = reduced_log(2, 1)


def log_lower(x):
    x = Q(x)
    assert x >= 1
    # Alternating bounds are unnecessary here, use exact positive partial sums.
    t = (x-1)/(x+1)
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(12))


def sqrt_lo(x):
    x = Q(x)
    return Q(isqrt(S*S*x.numerator//x.denominator), S)


def sqrt_hi(x):
    return sqrt_lo(x)+Q(1, S)


def entropy_hi(u):
    assert 0 <= u <= 1
    if not u:
        return 0
    return (1+u)*log_upper(1+u)+u*log_upper(1/u)


def rate(L, gap=q):
    c = max(0, 1-gap/(2*L))
    if not c:
        return Q(0)
    assert c <= Q(".93")
    return 2*entropy_hi((1/sqrt_lo(1-c*c)-1)/2)


def kl_checks():
    a = Q("1e-9")
    N = 2*m+1
    assert (1/sqrt_lo(1-Q(".93")**2)-1)/2 < Q(".87")
    assert 4*a*(1-Q(".93")**2)-Q(4, N) > a/2
    assert 27000/(N*N*a) < (a/50)**3
    assert entropy_hi(2*a) < Q("4.3e-8")
    assert (log_upper(2)+entropy_hi(Q(".87"))+N*entropy_hi(2*a))/m < tol
    assert Q(".15") < q/4
    for j in range(850, 40000):
        l = Q(j, 10000)
        B = rate(Q(j+1, 10000))
        assert B < Q("1.118")*l-Q(".0938")
        if 1500 <= j < 6700:
            assert B < Q(".91")*l
        if 1500 <= j < 6500:
            assert B < Q(".89")*l
        if 900 <= j < 6930:
            assert B < Q("1.098")*l-Q(".098")
    assert log_upper(Q(8, 3)) < 4*(Q("1.118")-Q(".75"))-Q(".09403")
    assert log_upper(40002) < m*(Q(".0002")-tol)
    print("KL error and four fixed radial meshes verified")


def old_shifts():
    # Earlier one-direction argument.
    s = sqrt_lo(1-Q(".56")**2)
    assert (1+s)/(Q(".56")*Q("1.56")) > 2
    assert log_lower((1+s)/(1-s)) > 2
    assert rate(Q(".72"), Q(".636")) < Q(".684")
    assert Q(".95")*Q("1.004") < Q(".957")
    d = Q("4.075")
    assert (d-1/d)/4 > Q(".957")
    assert Q(".72")*((d-1/d)/4-Q(".91"))-log_upper(1/(1-Q(".0081")*d)) > Q(".0005")
    assert Q(".0081")/(1-Q(".0081")*Q("4.237")) < Q(".72")/4
    # Two directions, first without and then with the angular term.
    for d, e, k, a, b, h, x, limit in [
        ("3.96", "4.237", "1.118", ".117", ".058", "0", "4.0222", ".0933"),
        ("3.9465", "3.96", "1.118048", ".1168", ".0575", ".0073", "4.009", ".094020"),
    ]:
        d,e,k,a,b,h,x,limit = map(Q,(d,e,k,a,b,h,x,limit))
        assert x-1/(4*x) > d
        c0 = k*(1-a-b+a*b/2)-h/2
        assert (d-1/d)/4 > c0 > Q(".92")
        if not h:
            assert c0 < Q(".92615") and e > 2+sqrt_hi(5)
        L = e+sqrt_hi(1+e*e)
        t,l = 1/e-k*a*a, 1/L-k*b*b
        assert t > 0 and l > 0 and 1/d+h < 1
        assert h*h < Q(".05")**2*t*l
        assert a*a/t+b*b/l < Q(".092")*(Q(".95") if h else 1)
        assert (sqrt_lo(Q(".67"))-sqrt_hi(Q(".085")))**2 > 3*Q(".092")
        assert Q(".9")-2*log_upper(Q(10,7)) > Q(".18")
        def g(y):
            z = y+sqrt_hi(1+y*y)
            return (1-k*a*a*y)*(1-k*b*b*z)-h*h*y*z
        assert log_upper(1/g(d)) < limit
        assert (k*a*a+2*k*b*b+h*h*(L+2*e))/g(e) < Q(".03") < Q(".67")/4
        if h:
            def shells(left, right, depth=0):
                if rate(right)+Q(".09403") < k*left:
                    return 1
                assert depth < 35
                mid = (left+right)/2
                return shells(left,mid,depth+1)+shells(mid,right,depth+1)
            assert shells(Q(".085"), Q(4)) == 2410
            assert log_upper(2412) < m*(Q(".000005")-tol)
    print("Original shifts and angular variant verified")


def cap_checks():
    # Finite tangent-harmonic estimate in dimension N=2m+1.
    a, b, s = Q(".10565"), Q(".005"), Q(".5400396")
    eps = Q("1e-15")
    lower = 2*((a-eps)*(a+1-eps)-b*(1+b))/((1+2*a)*sqrt_hi(a*(1+a)))
    assert lower*(1-Q(5, 10000**2)) > s+Q("5e-8")
    # Entropy cost for h_floor(bN)(N-1) bounded from below via binomial mode.
    Hblow = (1+b)*log_lower(1+b)+b*(7*log_lower(2)+log_lower(Q(200, 128)))
    diff = entropy_hi(a)-Hblow
    assert diff < 1
    N = 2*m+1
    assert 20*log_upper(10)+2*log_upper(N) < Q("1e-9")*m
    # Each row gives the chosen threshold and a valid slit height.
    for gap,d,Y,delta in [
        (".6366", "3.904", "3.96702", ".00745"),
        (".6366", "3.88188", "3.94525", ".00215"),
        (".6366197", "3.88175", "3.94512", ".002119"),
    ]:
        gap,d,Y,delta = map(Q,(gap,d,Y,delta))
        if d > Q("3.9"):
            L0 = Q(".583")
            code = rate(L0)+tol
        else:
            L0 = gap/(2*(1-s))
            code = 2*diff+Q("1e-9")
        assert L0 < Q(".693")
        assert log_upper(1/L0)+code-1 < delta
        assert log_lower(sqrt_lo(1+d*d)/4) > delta+Q("5e-7")
        assert Y-1/(4*Y) > d
    assert log_upper(4*m*(2*m+2)) < m*Q("5e-7")
    d = Q("3.88175")
    c = sqrt_lo(1+d*d)/4
    t = 1/d
    l = 1/(d+sqrt_lo(1+d*d))
    k = c+(t+l)/4
    assert (d-t)/4 > Q(".905")
    assert k > Q("1.098")
    assert log_upper(1+(t+l)/(4*c)) < Q(".092")
    assert (t+l)/(4*c*k) < Q(".089")
    assert (sqrt_lo(Q(".65"))-Q(".3"))**2 > Q("2.87")*Q(".089")
    assert Q(".3")*Q("2.87")-2*log_upper(Q(10, 7)) > Q(".14")
    assert log_upper(6030) < m*(Q(".098")-tol-Q(".092"))
    print("Cap, translated operators, and three improved D thresholds verified")


def exp_hi(x):
    assert 0 < x <= 100
    term = total = Q(1)
    for k in range(1, 257):
        term *= x/k
        total += term
    return total+term


def exp_lo(x):
    assert 0 < x <= 100
    term = total = Q(1)
    for k in range(1, 257):
        term *= x/k
        total += term
    return total


def analytic_constants():
    # Bound pi via the alternating series for Machin's formula.
    def arc(x, n):
        return sum((-1)**k*Q(1, (2*k+1)*x**(2*k+1)) for k in range(n))
    pL, pH = Q("3.14159265358979"), Q("3.14159265358980")
    assert pL < 16*arc(5,14)-4*arc(239,15)
    assert pH > 16*arc(5,15)-4*arc(239,14)
    # Original half-strip comparisons.
    x = Q("4.4")
    assert x-1/(4*x) > 2+sqrt_hi(5)
    assert (pL-3)-(pH-3)**3/6 > Q(".14") > 1/x**2
    assert 3/exp_lo(pL*Q("10.5")) < Q("1e-13")
    assert 1/exp_hi(pH*13) > Q("1e-18")
    assert 6 < exp_lo((6-pH)*Q("10.5")-6*Q("4.41"))
    assert 3/(8*Q(".011")*exp_hi(26*pH)) > Q("1e-35")
    # Localized contour substitution of Y_0 = 3.94512.
    Y = Q("3.94512")
    # Rational outward rounding before square roots and logarithms.
    ch_lo = exp_lo(pL*Y)/2
    ch_hi = (exp_hi(pH*Y)+1/exp_lo(pL*Y))/2
    b_lo, b_hi = Q("3.43044e-11"), Q("3.43045e-11")
    assert b_lo < Q(".318")*pL/(2*ch_hi**2)
    assert b_hi > Q(".318")*pH/(2*ch_lo**2)
    assert (1-b_hi)*2/pH > Q(".6366197")
    assert sqrt_lo(b_lo) > Q("5.85e-6") and sqrt_hi(b_hi) < Q("5.86e-6")
    assert m*b_lo**2 > 1176 and m*b_lo*sqrt_lo(b_lo) > 2*10**8
    assert Q(".036")+36000*sqrt_hi(b_hi) < 1
    assert 20462*b_hi < sqrt_lo(b_lo)
    for n, goal in [(2*m, "2.4303e-11"), (10**27, "2.4734e-11")]:
        tau = Q(n,2)*b_lo**2
        eta = 71*sqrt_hi(b_hi)+(17+log_upper(tau)/2)/tau
        assert eta < Q(".018")
        assert (1-eta)*b_lo/(2*log_upper(2)) > Q(goal)
    assert (1-100*sqrt_hi(b_hi))*b_lo/(2*log_upper(2)) > Q("2.4730e-11")
    assert Q(10**28)*b_lo**2*sqrt_lo(b_lo) > log_upper(Q(10**28))
    print("Half-strip constants and improved localized contour substitution verified")


if __name__ == "__main__":
    kl_checks()
    old_shifts()
    cap_checks()
    analytic_constants()
