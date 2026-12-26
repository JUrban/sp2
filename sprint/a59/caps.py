"""Finite classical and SO(N) grid bounds, both dimension thresholds."""
from bounds import I, log, pi

gap, q = I(".6366"), I(".6366197")
eps = I("1e-9")
sigma = gap/q
rows = [
    (".337", ".1003"), (".4", ".03553"), (".52", ".00898"), (".583", ".00745")
]


def entropy(x):
    return (1+x)*log(1+x)-x*log(x)


def classical(m, n):
    w = 30000
    delta = I("3e-8" if m == 10**12 else "1e-8")
    loss = I("1.6e-8" if m == 10**12 else "2e-10")
    assert w+2 < n*loss
    assert pi*pi/2 < 5
    for radius, e in rows:
        R = I(radius)
        u = 1-gap/(2*R)
        a = (1/(1-u*u).sqrt()-1)/2+delta
        z = a-loss
        assert z > 0 and n*a > w+1
        assert entropy(a)+log(w/eps) < eps*m
        assert (2-I(10)/w**2)*(z*(1+z)).sqrt()/(1+2*a) > u+eps
        assert 2*entropy(a)+eps < 1+log(R)+I(e)
    assert 1+log(I(".337"))+I(".1003") < I(".013")
    assert 4*I(".15") < gap
    print(m, "classical grid passes")


def grid(m, n, radius, err, aa, bb):
    if m == 10**12:
        eta, w = I("1.001e-8"), 10000
    else:
        eta, w = I("3.01e-10"), 30000
    assert 2*w+10 < eta*n
    a, b = list(map(I, aa)), list(map(I, bb))
    r, R = len(a), I(radius)
    assert all(x-y > eta and y-z > eta and y > 2*v+eta
               for x, y, z, v in zip(a, b, a[1:]+[I(0)], b[1:]+[I(0)]))
    assert b[-1] > I("5e-7")+eta
    assert entropy(a[0]) < 1 and log(I(2000001)) < 15
    nodes = a+[-1-x for x in a]+[I(0)]
    roots = b+[-1-y for y in b]

    def distance(x, y):
        return x-y if x > y else y-x

    def edge(i):
        value = I(1)
        for k, z in enumerate(nodes):
            if k != i:
                d = distance(z, nodes[i])
                assert d > eta
                value /= d+eta
        for z in roots:
            d = distance(z, nodes[i])
            assert d > eta
            value *= d-eta
        return value

    gain = (2-I(10)/w**2)*sum((edge(i)*edge(i+r)).sqrt() for i in range(r))
    slack = gain-1+q/(2*R)
    assert slack > eps
    # Extra margin for replacing N by 2m. H(a_i) < 1, r <= 3.
    assert 3+72+log(8*(2*n)**3*w**r/eps) < m*eps
    loss = 2*sum(entropy(x)-entropy(y) for x, y in zip(a, b))
    surplus = 1+log(sigma*R)+I(err)-loss-eps
    assert surplus > 0
    print(m, radius, "spectral excess", slack.display(13), "entropy gap", surplus.display(13))


if __name__ == "__main__":
    for m in (10**12, 10**14):
        n = 2*m+1
        classical(m, n)
        grid(m, n, ".65", ".00241", [".092681388"], [".005"])
        first = ".13959348" if m == 10**12 else ".13959316476"
        grid(m, n, ".75", ".00036",
             [first, ".0018161130835", ".000020146879996"],
             [".015205301039", ".00020930604031", ".000001031069"])
