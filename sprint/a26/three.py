"""Directed rational checks for the three-row cap calculation."""
from check import (m, Q, rate, sqrt_lo, sqrt_hi, log_lower, log_upper,
                   entropy_hi, exp_lo, exp_hi)

caps = [
    (".75",  ".00036",
     (".13959319", ".0018161131", ".00002014688"),
     (".01520530034", ".00020930604", ".000001031069")),
    (".88",  ".000066",
     (".20113549", ".00448306356", ".00007197382"),
     (".028590356", ".00064798786", ".000003910437")),
    (".901", ".000051",
     (".21147674", ".00503416772", ".00008391351"),
     (".0310819049", ".00074552621", ".000004580761")),
    (".907", ".0000473",
     (".21444776", ".00519697728", ".00008748485"),
     (".03180780246", ".00077459872", ".000004781382")),
]
q0 = Q(".6366197")
N = 2*m+1
width = 100000


def log_lo_binary(x):
    x = Q(x)
    assert x >= 1
    e = 0
    while x >= 2:
        e += 1
        x /= 2
    return e*log_lower(2)+log_lower(x)


def entropy_lower(x):
    return (1+x)*log_lo_binary(1+x)+x*log_lo_binary(1/x)


def certify_code(data):
    R, delta, a, b = data
    R, delta = Q(R), Q(delta)
    a = tuple(map(Q, a))
    b = tuple(map(Q, b))
    width_err = Q("1e-14")
    assert Q(2*width+10, N) < width_err
    assert a[0] < Q(".25") and b[2] > Q("1e-6")+width_err
    assert all(a[i]-b[i] > width_err for i in range(3))
    assert all(b[i]-a[i+1] > width_err for i in range(2))
    assert all(b[i]-2*b[i+1] > width_err for i in range(2))
    assert log_upper(1000001) < 15
    d = a+tuple(-1-u for u in a)+(Q(0),)
    r = b+tuple(-1-u for u in b)
    def p(i):
        result = Q(1)
        for u in r:
            assert abs(d[i]-u) > width_err
            result *= abs(d[i]-u)-width_err
        for j in range(7):
            if j != i:
                result /= abs(d[i]-d[j])+width_err
        return result
    gap = 2*(1-Q(5, width**2))*sum(sqrt_lo(p(i)*p(i+3)) for i in range(3))
    assert gap > 1-q0/(2*R)+Q("1e-9")
    cost = sum(entropy_hi(t) for t in a) - sum(entropy_lower(t) for t in b)
    assert cost < 3
    assert 80*log_upper(10)+3*log_upper(N) < m*Q("1e-9")
    assert 2*cost+Q("1e-9")+log_upper(1/R)-1 < delta


def radial_checks():
    for data in caps:
        certify_code(data)
    for i in range(900, 7500):
        assert rate(Q(i+1, 10000)) < Q("1.0963")*i/10000-Q(".094")
    assert log_upper(6600) < m*Q(".001")
    assert log_upper(100*m*m) < m*Q("1e-7")
    for d, q, loss in [("3.87318", ".6366197", "0"), ("3.87331", ".6366", ".000031")]:
        d, q, loss = map(Q,(d,q,loss))
        assert log_upper(q0/q) <= loss
        c = sqrt_lo(1+d*d)/4
        t = 1/d
        l = 1/(d+sqrt_lo(1+d*d))
        k = c+(t+l)/4
        assert (d-t)/4 > Q(".90") and k > Q("1.0963")
        assert sqrt_hi(1+d*d)/4+(t+l)/4 < Q("1.0964")
        assert log_upper(1+(t+l)/(4*c)) < Q(".092")
        assert (t+l)/(4*c*k) < Q(".089")
        assert log_lower(c) > Q(".0000474")+loss
    for data, nxt in zip(caps, caps[1:]):
        z = Q("1.0964")*Q(nxt[0])
        assert z < 1
        assert Q(data[1])-(z-1+log_lower(1/z)) < Q(".0000473")
    print("Three-row code, radial intervals and D thresholds verified")


def localization():
    # The pi bounds are verified in check.py using Machin's identity.
    pL, pH = Q("3.14159265358979"), Q("3.14159265358980")
    Y = Q("3.93656")
    tmin = 1/exp_hi(pH*Y)
    assert exp_lo(pL*Y) > 200000
    x = Y+(Q(1,2)+2*Y*Y)*tmin
    # Round this lower bound downward before taking its reciprocal.
    x = Q((x*10**15)//1,10**15)
    assert x-1/(4*x) > Q("3.87318")
    ch_lo = exp_lo(pL*Y)/2
    ch_hi = (exp_hi(pH*Y)+1/exp_lo(pL*Y))/2
    b_lo, b_hi = Q("3.61999e-11"), Q("3.62000e-11")
    assert b_lo < Q(".318")*pL/(2*ch_hi**2)
    assert b_hi > Q(".318")*pH/(2*ch_lo**2)
    assert (1-b_hi)*2/pH > q0
    assert m*b_lo**2 > 1310 and m*b_lo*sqrt_lo(b_lo) > 2*10**8
    for n, goal in [(2*m, "2.5691e-11"), (10**27, "2.6100e-11")]:
        tau = Q(n,2)*b_lo**2
        eta = 71*sqrt_hi(b_hi)+(17+log_upper(tau)/2)/tau
        assert eta < Q(".017")
        assert (1-eta)*b_lo/(2*log_upper(2)) > Q(goal)
    assert Q(10**28)*b_lo**2*sqrt_lo(b_lo) > log_upper(Q(10**28))
    assert (1-100*sqrt_hi(b_hi))*b_lo/(2*log_upper(2)) > Q("2.6096e-11")
    # Astra 32's gamma conversion with the sharper bank coefficient.
    c = Q(".318242")
    assert c < 1/pH-Q("1.025")*Y*Y/exp_lo(pL*Y)
    b_lo, b_hi = Q("3.6227519e-11"), Q("3.6227521e-11")
    assert b_lo < c*pL/(2*ch_hi**2) and b_hi > c*pH/(2*ch_lo**2)
    assert (1-b_hi)*2/pH > q0
    assert b_lo**2*m > 1312
    for n,goal in [(2*m,"2.5980e-11"), (10**27,"2.6131e-11")]:
        tau = Q(n,2)*b_lo**2
        eta = Q("7.25")*sqrt_hi(b_hi)+(4+log_upper(tau)/2)/tau
        assert eta < Q(".006")
        assert (1-eta)*b_lo/(2*log_upper(2)) > Q(goal)
    print("Improved localized contour and gamma substitutions verified")


if __name__ == "__main__":
    radial_checks()
    localization()
