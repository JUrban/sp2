"""Finite cap and Laguerre packet bounds at n >= 2*10^14. Requires python-flint."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
ctx.prec = 160
m = A(10**14)
N = 2*m+1
gap = A(".6366")
codegap = A(".6366197")
w = 30000
margin = A("1e-9")


def H(x):
    return (1+x)*(1+x).log()-x*x.log()


def classical(radius, error):
    r, e = A(radius), A(error)
    u = 1-gap/(2*r)
    x = ((1-u*u).rsqrt()-1)/2
    a = x+A("1e-8")
    t = a-A("2e-10")
    assert (w+2)/N < A("2e-10")
    assert 0 < t < a < A(".25") and H(a) < 1 and 0 < u < 1
    assert 2*(1-A(5)/w**2)*(t*(1+t)).sqrt()/(1+2*a) > u+margin
    assert 2*H(a)+margin < 1+r.log()+e
    return r, e


def coset(radius, error, a, b):
    # Residues for a26/three.md with w=30000. Both orientations of each edge.
    r, e = A(radius), A(error)
    a, b = tuple(map(A, a)), tuple(map(A, b))
    rows = len(a)
    err = A("3.01e-10")
    assert (2*w+10)/N < err
    assert rows in (1, 3) and len(b) == rows
    assert a[0] < A(".25") and b[-1] > A("5e-7")+err
    assert all(x-y > err for x, y in zip(a, b))
    assert all(x-y > err for x, y in zip(b, a[1:]))
    assert all(x-2*y > err for x, y in zip(b, b[1:]))
    d = a+tuple(-1-x for x in a)+(A(0),)
    roots = b+tuple(-1-x for x in b)
    def p(i):
        value = A(1)
        for t in roots:
            assert abs(d[i]-t) > err
            value *= abs(d[i]-t)-err
        for j,t in enumerate(d):
            if i != j:
                assert abs(d[i]-t) > err
                value /= abs(d[i]-t)+err
        return value
    rho = 2*(1-A(5)/w**2)*sum((p(i)*p(i+rows)).sqrt() for i in range(rows))
    slack = rho-1+codegap/(2*r)
    assert slack > margin
    cost = 2*sum(H(x)-H(y) for x,y in zip(a,b))
    # Includes the rescaling from codegap to gap.
    assert cost+margin+(codegap/gap).log() < 1+r.log()+e
    print("extra cap", radius, "spectral slack", slack.str(8))
    return r, e


def packet(threshold, caps, extra=()):
    caps = caps + list(extra)
    D = A(threshold)
    L = (1+D*D).sqrt()-D
    c = (D-1)/2
    h = (1+L+c)/4
    k = h+(1+L)/4
    assert A(".56") < c < A(".57") and 0 < L < A(".225")
    assert 0 < h < k < 1 and k-h < h
    assert 3*c*A(".45") < 1
    assert (A(".001")/c).sqrt()/(c/4) < A(".31")
    assert (4/c).log()/2 - A(".45")*3 < A("-.35")
    # Short part.
    assert 4*A(".15") < gap
    assert 1+caps[0][0].log()+caps[0][1] < A(".013")
    assert A(".013")-A(".56")*A(".15") < A("-.01")
    for (_,err), end in zip(caps,(caps[1][0],A(".45"))):
        assert A(".56")*end < 1
        assert 1+end.log()+err-A(".56")*end < A("-.01")

    # Middle t interval. Use a tangent upper bound for each concave function.
    def tangent(end, err):
        def derivative(t):
            rate = end if end is not None else A(".45")*(1-((k-h)/(k+t))**2)
            return 1/(2*t)+1/(k+t)-1/(h+t)-rate
        lo, hi = A(0), A(4)
        for _ in range(40):
            t = (lo+hi)/2
            if derivative(t)>0:
                lo=t
            else:
                hi=t
        value = (t/c).log()/2 + ((k+t)/(h+t)).log() + err
        if end is None:
            value -= A(".45")*(h+t)**2/(k+t)
        else:
            assert end*(k+h) < 1
            value += 1+end.log()-end*(k+t)
        return value+4*abs(derivative(t))

    assert tangent(None,A(".013")) < A("-.03")
    for (x, err), (end, _) in zip(caps,caps[1:]):
        assert 0 < x < end < 1
        assert tangent(end,err) < A("-2e-6" if extra else "-.0002")
    saving = (4*c*h).log()/2 - caps[-1][1]
    assert saving > A("2e-6")
    print("D =", threshold, "infinite interval saving", saving.str(10))


def main():
    assert A(2000001).log() < 15 and H(A(".25")) < 1
    assert (A(10)**80*N**3).log() < margin*m
    assert (10**9*m**5).log() < A("1e-7")*m
    alpha = A(".999998")
    upper = A(".999999")
    assert upper-1/m > alpha
    assert (1+1/alpha).log() < A(".7")
    assert (1-upper**2).rsqrt()*(1/(6*m*(1-upper))).exp() < 1000
    assert (4*A.pi()*m).rsqrt()*(-1/(6*m*alpha)).exp() > 1/m

    base = [classical(".337",".1003"), classical(".40",".03553"),
            classical(".52",".00898")]
    packet("2.135", base+[classical(".583",".00745")])

    cap65 = coset(".65", ".00241", (".092681388",), (".005",))
    cap75 = coset(".75", ".00036",
                  (".13959316476",".0018161130835",".000020146879996"),
                  (".015205301039",".00020930604031",".000001031069"))
    packet("2.1215", base+[cap65,cap75])


    # Refinements available with the same packet.
    packet("2.13424", base+[classical(".583",".00745")])
    cap69 = coset(".6920375", ".00215", (".10565",),(".005",))
    packet("2.12471", base+[cap69])
    extra = [
        coset(".8", ".000206",
              (".16269549577",".0026816295253",".000035425743138"),
              (".019898701083",".00034314340739",".0000018701478137")),
        coset(".82", ".000167",
              (".17214817032",".0030849846009",".000043166041167"),
              (".021942425587",".00040893454002",".000002299748172")),
        coset(".828", ".000154",
              (".17596043805",".0032553397509",".000046526770534"),
              (".022785162007",".00043722852218",".0000024868623439")),
        coset(".831", ".0001495",
              (".1773944727",".0033205365038",".000047826123339"),
              (".023104814682",".00044812984035",".0000025592808134")),
        coset(".832", ".000148",
              (".17787112687",".0033407993013",".000048038902714"),
              (".023209486538",".00045102501482",".0000025550194718")),
    ]
    packet("2.12112", base+[cap65,cap75], extra)


if __name__ == "__main__":
    main()
