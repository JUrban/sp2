"""Directed rational checks for the sheared opposite-corner estimate."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
m = 10**24
N = 2*m+1
q = Q(".6366197")
gap = Q(".6366195")
scale = gap/q


def root(x):
    return Q(isqrt((x*10**60)//1), 10**30)


def log_unit(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    return sum(2*z**k/k for k in range(1, 45, 2))


LOG2 = log_unit(Q(2))


def log(x):
    x = Q(x)
    assert x > 0
    e = 0
    while x >= 2:
        x /= 2
        e += 1
    while x < 1:
        x *= 2
        e -= 1
    # The omitted terms are bounded by 3*(1/3)^45 < 2e-21.
    assert abs(e) < 1000
    return e*LOG2 + log_unit(x)


def lo(x):
    return log(x)-Q("1e-17")


def hi(x):
    return log(x)+Q("1e-17")


def upper_entropy(x):
    return (1+x)*hi(1+x)-x*lo(x)


def lower_entropy(x):
    return (1+x)*lo(1+x)-x*hi(x)


# (radius, delta, top-row parameters, lower-row parameters)
caps = [
    (".337", ".11214", (".007399923",), (".005",)),
    (".40", ".04755", (".019667528",), (".005",)),
    (".52", ".00973", (".052779067",), (".005",)),
    (".65", ".002376", (".092681388",), (".005",)),
    (".72", ".000479", (".12612979311",".0013936366392",".000013501450799"),
     (".012688517625",".00014881655303",".00000067146557564")),
    (".75", ".000328", (".13959316476",".0018161130835",".000020146879996"),
     (".015205301039",".00020930604031",".000001031069")),
    (".76", ".000289", (".14414220678",".0019664166001",".000021678127013"),
     (".016085894289",".0002293288509",".0000010176347007")),
    (".764", ".000275", (".14598128443",".0020378750686",".000023855258759"),
     (".016457617117",".00024245812209",".0000012331722199")),
    (".766", ".0002675", (".14689915031",".0020708563068",".000024420284022"),
     (".016640510912",".00024746334329",".0000012640740635")),
]


def cap(data):
    rad, delta, a, b = data
    a, b = tuple(map(Q, a)), tuple(map(Q, b))
    rad, delta = Q(rad), Q(delta)
    n = len(a)
    err = Q("1e-14")
    w = 10**5
    assert n in (1, 3) and len(b) == n
    assert Q(2*w+10,N) < err
    assert a[0] < Q(".25") and b[-1] > Q("5e-7")+err
    assert all(x-y > err for x,y in zip(a,b))
    assert all(x-y > err for x,y in zip(b,a[1:]))
    assert all(x-2*y > err for x,y in zip(b,b[1:]))
    # Residues of the compressed Casimir, with outward perturbations.
    d = a+tuple(-1-x for x in a)+(Q(0),)
    r = b+tuple(-1-x for x in b)
    def p(i):
        value = Q(1)
        for t in r:
            assert abs(d[i]-t) > err
            value *= abs(d[i]-t)-err
        for j,t in enumerate(d):
            if i != j:
                assert abs(d[i]-t) > err
                value /= abs(d[i]-t)+err
        return value
    spectral = 2*(1-Q(5,w*w))*sum(root(p(i)*p(i+n)) for i in range(n))
    entropy = 2*sum(upper_entropy(x)-lower_entropy(y) for x,y in zip(a,b))
    assert spectral > 1-q/(2*rad)+Q("1e-9"), rad
    assert entropy+Q("1e-9") < 1+lo(rad)+delta, rad
    return rad, delta


def main():
    assert hi(2000001) < 15
    assert 80*hi(10)+3*hi(N) < Q("1e-9")*m
    R = list(map(cap,caps))
    print("Nine finite cap checks passed.")
    D = Q("2.40056")
    k = Q("1.30025846")
    ratio = Q("1.2999085")
    h = (D+2*k-1)/4
    assert 4*k*k < 1+D*D
    # kappa/h is increasing with kappa at fixed D>1.
    khigh = Q("1.30025847")
    assert 4*khigh*khigh > 1+D*D
    assert 4*khigh/(D+2*khigh-1) < ratio
    assert k > 1 and h > 1 and lo(scale*k/ratio) > Q(".0002687")
    assert Q(".45") > Q(".25")*ratio**2
    x, delta = R[0]
    cost = 1+hi(x)+delta
    assert 4*Q(".15") < gap and scale*x > Q(".25")
    assert cost < Q(".7")*Q(".15")-Q(".01")
    assert cost < k*Q(".25")-hi(ratio)-Q(".01")
    assert scale*Q(".451") > Q(".45")
    for (x,delta),end in zip(R[:2],map(Q,(".4",".451"))):
        assert x < end and Q(".7")*end < 1
        assert Q(".7")*scale*end-1-hi(end)-delta > Q(".01")
    for (x,delta),(end,_) in zip(R,R[1:]):
        z = k*end
        assert x < end and z < 1
        assert delta-(z-1-hi(z)) < Q(".0002676"), (x,end)
    assert R[-1][1] < Q(".0002676")
    assert hi(200*m*m) < m*Q("1e-7")
    assert hi(2) < m*Q("1e-6")
    print("Sheared estimates passed for D >= 2.40056, gap >= .6366195.")




def ray():
    # Machin and alternating arctan series.
    def atan(k, n):
        return sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))
    low, high = map(Q,("3.14159265358","3.14159265360"))
    assert low < 16*atan(5,12)-4*atan(239,13)
    assert high > 16*atan(5,13)-4*atan(239,12)
    y = Q("2.49543")
    # Positive exp series. For x <= 8 the ratios past term 40 are < 1/5.
    def series(x):
        term = total = Q(1)
        for k in range(1,41):
            term *= x/k
            total += term
        return total, total+term/4
    assert high*y < 8
    tlo, thi = 1/series(high*y)[1], 1/series(low*y)[0]
    assert 2*y*thi < 1 and (high/2+2*high*y*y)*thi < 1
    xlo = (y+tlo/2)/(1-2*y*tlo)
    assert xlo-1/(4*xlo) > Q("2.40056")
    assert 2/high*(1-2*thi*thi) > gap
    print("Midline checks passed at Y = 2.49543.")


if __name__ == "__main__":
    main()
    ray()
