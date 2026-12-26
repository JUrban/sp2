"""Exact algebra and scalar checks for the two multiplier audits."""
from fractions import Fraction as F
from math import comb
from sympy import symbols, expand, cancel

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_interval(x):
    """Enclose exp(x) for rational nonnegative x with a geometric tail."""
    x = F(x)
    assert 0 <= x <= 50
    term = total = F(1)
    for k in range(1, 150):
        term = term*x/k
        total += term
    return total, total + (term*x/150)/(1-x/151)


def identities():
    a,b,c,l = symbols("a b c l")
    i,j = b+c+1,a+c+1
    Q = a+b+c+1
    A = ((i+1)*(a+1)*(l+b)*(l+c)*(l+j)
         -(j+1)*(b+1)*(l+a)*(l+c)*(l+i))
    B = ((2*l+i-1)*(l+a)*(b+1)*(c+1)*(l+j)
         -(2*l+j-1)*(l+b)*(a+1)*(c+1)*(l+i))
    common = (a-b)*(c+1)*(l+c)*(l-1)
    assert expand(A - common*(Q+l+1)) == 0
    assert expand(B + common*(Q+2*l)) == 0

    z,g = symbols("z g")
    R = (1+g+z/2)*(g-z/2)/(((1+z)/2+g)*((1-z)/2+g))
    x = (((1+z)/2+g)*(g-z/2))/((1+g+z/2)*((1-z)/2+g))*(1+g)/g
    a = z/(1+2*z)
    assert cancel(a*a/R+2*a*(1-a)+(1-a)**2*R
                  - g*(1+g)/(1+2*g)**2*(1+x)**2/x) == 0
    # The expression controlling the shifted one-row path.
    i,n,m = symbols("i n m")
    assert expand((2*i+n-2)*(2*i+n) - 4*(i+1)*(i+n-2) - (n-2)*(n-4)) == 0
    assert expand((i-m+1)*(i+m+n-2) - (i+1)*(i+n-2) + m*(m+n-3)) == 0
    print("PASS product recurrence factorization, row sum identity, shifted path")


def direct_products():
    """Compare (4) with monomials integrated against spherical moments."""
    from math import prod, factorial
    from functools import lru_cache

    for n in (5, 6, 11, 40):
        l = F(n-2,2)

        @lru_cache(None)
        def rising(x,j):
            return prod((x+i for i in range(j)), start=F(1))

        @lru_cache(None)
        def H(i):
            return [(i-2*a, (l+i)/l*(-1)**a*2**(i-2*a)*rising(l,i-a)
                     /factorial(a)/factorial(i-2*a)) for a in range(i//2+1)]

        @lru_cache(None)
        def moment(h):
            return (F(0) if h%2 else rising(F(1,2),h//2)/rising(F(n,2),h//2))

        def triple(i,j,k):
            q = (i+j+k)//2
            if (i+j+k)%2 or q < max(i,j,k):
                return F(0)
            return (rising(2*l,q)/rising(l+1,q)
                    *prod((l+v)/l*rising(l,q-v)/factorial(q-v) for v in (i,j,k)))

        for i in range(10):
            for j in range(i+1):
                for k in range(j+1):
                    direct = sum(u*v*w*moment(p+q+r)
                                 for p,u in H(i) for q,v in H(j) for r,w in H(k))
                    assert direct == triple(i,j,k)
    print("PASS 880 exact triple products including forbidden triangles")


def explicit_scalars():
    lo,hi = F(".060"),F(".078")
    tau = F(".30")
    assert 4*hi*(1+hi)/(1+2*hi)**2 < F(".253")
    assert F(".253")*F(9,8) < tau
    assert F(27,4)*tau**2*(1+tau) < 1
    assert F(27,2) < exp_interval(3)[0]
    assert F("1.156")*F(".00075")/F(".25") < F(".004")
    assert F(".1185")/(1+2*F(".1185")) > F(".09")
    assert exp_interval("3.6")[1]*F(".004")**57 < F(".09")**120

    M,R = F("2e-9"),F("1e-6")
    assert 2*60*M < F(".0005")
    assert 4*2*M < R
    assert 1/(F(".0005")-F("1e-5")) < 2100
    assert 1/(F(".05")-F("1e-5")) < 30
    assert 2100+15*30 < 2600
    assert 1/(1-2600*R)-1 < F(".003")
    assert 2600/(1-2600*R)**2 < 3000
    assert 200*M < R
    assert (F(".043")+F("1.003")/100)/F(".96") < F(".06")
    assert F(".037")-F("1.003")*F(".01") > F(1,40)
    assert 2*F("1.01")*40*F("1.003") < 100
    assert 2*F("1.01")*40*3030 < 260000
    assert 260000*2*M < F(".01")
    assert F("1.003")/F(".96") < F("1.05")
    assert F(".06")*F(27,4)*F("1.05")**2*exp_interval(".8")[1] < 1

    assert F(1,4)/(F(1,2)+lo)/(1+lo) - F(1,4)/hi/(F(1,2)+hi) < -5
    assert exp_interval(".25")[0]*F(".8") > 1
    assert 2*lo/(lo-F("1e-5")) < F("2.0004")
    assert F(99,97) < F("1.03")
    assert F("2.0004")-F(".9999")/F("1.03") < F("1.03")
    assert 2*10**20 < exp_interval(50)[0]
    assert exp_interval(608*M/F("1e-5"))[1]*F("1.03")**2*F(".8") < 1
    assert F(".6")*M > F("1e-9")
    print("PASS explicit exponential comparison inequalities with rational enclosures")


def low_degree():
    c = lambda j: F(comb(2*j,j),4**j)
    for j in range(1,100):
        assert (4*j+1)*c(j) == 2+2*sum(c(i) for i in range(1,j))+c(j)
    # Criterion with a=sigma^2 and the first few d,m at two sample thresholds.
    for a in (F(".206"),F(1,4)):
        def passes(d,m):
            return sum((-1)**j*comb(2*m,j)*(4*j*d+1)*c(j*d)*a**(j*d)
                       for j in range(2*m+1)) > 0
        print("At squared threshold", a, "the first d values for m=1..8 are",
              [next(d for d in range(1,10) if passes(d,m)) for m in range(1,9)])


if __name__ == "__main__":
    identities()
    direct_products()
    explicit_scalars()
    low_degree()
