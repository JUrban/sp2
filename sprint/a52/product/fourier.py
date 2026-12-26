"""Check both Fourier contours independently, maximizing each quadratic on the endpoints."""
from scalar import I, pi, hull, lower, upper, sq, log, log_upper, entropy, split
from positive import P, quotient, m

alpha = hull(I(".999998"), I(".999999"))
p = alpha/(1+alpha)
J = 2*alpha*(1+alpha)
H = entropy(alpha)
stop = I(".45")
u2 = I(2)


def tab(*rows):
    return [(I(x),I(e)) for x,e in rows]


classical = tab((".337",".1003"),(".4",".03553"),(".52",".00898"))
classical4 = classical+tab((".583",".00745"))
extra = classical+tab((".65",".00241"),(".75",".00036"))


def small(left,right,c):
    total = -log(1+J*right)/(2*right)+stop*c*alpha*(1+2*alpha)/(1+J*left)
    for a,b,B,w,q,coeff,nu in P:
        total += nu*quotient(a,B,w,I(".5")/q,left,right)/2
    return total < I("-.1")


def large_test(D,c,table,center=I("-.21"),radius=I(".95")):
    p2 = 2*p
    top = center+radius
    delta = 1-top
    assert 0 < top < 1 and radius/top < 2 and center < 0
    g = (1+(1+sq(D)).sqrt()-D)/4
    s = c/(1+alpha)

    def Wbase(u):
        z2 = sq(top)-2*center*radius*u
        d2 = sq(delta)+2*(1-center)*radius*u
        return -H-(alpha*log(z2)+log(d2))/2

    def C(u):
        return s*(delta+radius*u)/(sq(delta)+2*(1-center)*radius*u)

    assert C(2)>0 and C(0)+2*g < 2
    # |Q|^2 is a convex quadratic in u.
    parts = []
    for a,b,B,w,q,coeff,nu in P:
        x = center-a*p2
        y = radius
        base = sq(x+y)+B*sq(p2)
        b0 = sq(base)
        b1 = -4*y*x*base-8*B*sq(p2)*sq(y)
        b2 = 4*sq(y)*(sq(x)+B*sq(p2))
        d = sq(q)*sq(sq(p2))
        parts.append((b0/d,b1/d,b2/d,nu/2))

    def test(left,right):
        W = Wbase(left)
        for v,w,t,n in parts:
            val = lambda u: v+u*(w+t*u)
            W += n*log_upper(hull(val(left),val(right)))
        h = C(right)+g
        kmax = C(left)+2*g
        goal = I("-.0002")
        if not W+log(1+g/h)+I(".013")-stop*sq(h)/(h+g) < goal:
            return False
        value = W-log(h)
        if not value+table[-1][1] < goal:
            return False
        for (_,fee),(Y,_) in zip(table,table[1:]):
            x = kmax*Y
            cost = x-1-log(x) if x < 1 else I(0)
            if not value+fee-cost < goal:
                return False
        return True

    return test


def packet(ratio,table):
    D = I(ratio)
    c = (D-1)/2
    ell = (1+D*D).sqrt()-D
    assert 0 < ell < I(".25")
    assert I(".15")*c > I(".016")
    for (_,err),Y in zip(table,(I(".4"),stop)):
        assert c*Y < 1 and 1+err+log(Y)-c*Y < I("-.003")
    ns = split(I(0),u2,lambda left,right: small(left,right,c))
    nl = split(I(0),u2,large_test(D,c,table))
    print("D", ratio, "short intervals", ns, "long intervals", nl, flush=True)


def constants():
    assert I(".999999")-1/m > I(".999998")
    assert (1/(6*m*(1-alpha))).exp()/(1-alpha*alpha).sqrt() < 1000
    assert (-1/(6*m*alpha)).exp()/(4*pi).sqrt() > I(".2")
    assert 5*(5*pi).sqrt()/2 < 10
    assert 4*I(".15") < I(".6366")
    assert log(10**9*m**5) < I("1e-7")*m
    assert 31*2*10**13 < 10**16


if __name__ == "__main__":
    constants()
    packet("2.070",extra)
    packet("2.084",classical4)
