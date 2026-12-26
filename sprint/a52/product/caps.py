"""Recompute the finite cap parameters at m=10^14 with integer intervals."""
from scalar import I, entropy, log, pi
from fourier import m, classical4, extra

N = 2*m+1
w = I(30000)
eps = I("1e-9")
eta = I("3.01e-10")
gap = I(".6366")
ref = I(".6366197")


def compare(row, excess, cost):
    R, e = row
    entropy_slack = 1+log(R)+e-cost
    assert excess > eps and entropy_slack > eps
    print(R.display(3), "spectral excess", excess.display(), "entropy slack", entropy_slack.display())


def gegenbauer(row):
    R, e = row
    u = 1-gap/(2*R)
    a = (1/(1-u*u).sqrt()-1)/2+I("1e-8")
    t = a-I("2e-10")
    assert 0 < t < a < I(".25")
    assert (w+2)/N < I("2e-10")
    excess = 2*(1-5/w**2)*(t*(1+t)).sqrt()/(1+2*a)-u
    compare(row,excess,2*entropy(a))


def grid(row,a,b):
    R,e = row
    r = len(a)
    A = list(map(I,a))
    B = list(map(I,b))
    assert len(B)==r and r in (1,3)
    assert (2*w+10)/N < eta and A[0] < I(".25")
    # Use the actual floor uncertainty instead of eta to count row gaps.
    assert N*B[-1] > 4 and B[-1]-1/N > I("5e-7")
    for x,y in zip(A,B):
        assert (x-y)*N > w+4
    for x,y in zip(B,A[1:]):
        assert (x-y)*N > 5
    for x,y in zip(B,B[1:]):
        assert (x-2*y)*N > 2
    D = A+[-1-x for x in A]+[I(0)]
    roots = B+[-1-x for x in B]
    absdiff = lambda x,y: x-y if x>y else y-x
    edge = []
    for i,d in enumerate(D[:-1]):
        p = I(1)
        for t in roots:
            p *= absdiff(d,t)-eta
            assert p > 0
        for j,f in enumerate(D):
            if i != j:
                assert absdiff(d,f) > eta
                p /= absdiff(d,f)+eta
        edge.append(p)
    rho = 2*(1-5/w**2)*sum((x*y).sqrt() for x,y in zip(edge[:r],edge[r:]))
    excess = rho-1+ref/(2*R)
    cost = 2*sum(entropy(x)-entropy(y) for x,y in zip(A,B))+log(ref/gap)
    compare(row,excess,cost)


if __name__ == "__main__":
    assert pi*pi/2 < 5
    assert entropy(I(".25")) < 1 and log(2000001) < 15
    assert 3+3*log(w)+72+log(64/eps) < log(10**80)
    assert log(10**80*N**3) < eps*m
    for row in classical4:
        gegenbauer(row)
    grid(extra[3],[".092681388"],[".005"])
    grid(extra[4],[".13959316476",".0018161130835",".000020146879996"],
         [".015205301039",".00020930604031",".000001031069"])
    assert 1+log(classical4[0][0])+classical4[0][1] < I(".013")
