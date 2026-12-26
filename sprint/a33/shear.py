"""Finite shell estimates for the sheared four-point operator."""
from flint import arb as A, ctx, fmpq as Q
from math import prod
from check import entropy, shells

ctx.prec = 144
if not __debug__:
    raise RuntimeError("Enable assertions.")
m0 = 10**24
qstar = A(".6366197")

# Tuples R, delta, a and b.  Same dimensions and grid width as a26/three.md.
caps = [
    (".71", ".00055",
     (".121739187155", ".00128261052046", ".0000150063022571"),
     (".0119247981098", ".000140209660413", ".00000110163966342")),
    (".75", ".00033",
     (".13959315862", ".00181611300957", ".0000201468798803"),
     (".015205300681", ".000209306025849", ".00000103106903921")),
    (".76", ".00029",
     (".144135418308", ".00195959862947", ".0000209695353737"),
     (".0160770709512", ".00022603032268", ".00000102215126145")),
    (".765", ".000272",
     (".146425336327", ".00204173922682", ".00002233215004"),
     (".0165310697204", ".000238868952762", ".0000010129081196")),
]


def three_rows(R, delta, a, b):
    """Check directly with the scaled eigenvalue products."""
    a, b = list(map(A,a)), list(map(A,b))
    tol = A("1e-14")
    assert a[0] < A(".25") and b[2] > A("1e-6")+tol
    assert min(a[i]-b[i] for i in range(3)) > tol
    assert min(b[i]-a[i+1] for i in range(2)) > tol
    assert min(b[i]-2*b[i+1] for i in range(2)) > tol
    D = a+[-1-x for x in a]+[A(0)]
    Rho = b+[-1-x for x in b]
    def p(i):
        numer = [abs(D[i]-x)-tol for x in Rho]
        denom = [abs(D[i]-x)+tol for j,x in enumerate(D) if i!=j]
        assert all(x>0 for x in numer+denom)
        return prod(numer)/prod(denom)
    s = 1-qstar/(2*A(R))
    margin = 2*(1-A("5e-10"))*sum((p(i)*p(i+3)).sqrt() for i in range(3))-s
    cost = 2*sum(entropy(a[i])-entropy(b[i]) for i in range(3))+A("1e-9")
    assert margin > A("1e-9")
    assert cost < 1+A(R).log()+A(delta)
    print("R",R,"spectral margin",margin.str(7),"delta upper",delta)


def mid_shell(l,r,depth=0):
    # r, l are exact rationals.  Use the finite one-row estimate.
    assert depth < 28 and Q(54,100) <= r <= Q(71,100)
    s = 1-A(Q(3183,10000)/r)
    y = s+A("2e-7")
    b = A(".005")
    G = b*(1+b)
    # Solve y=2(T-G)/sqrt(T*(1+4*T)) for the larger root.
    T = (8*G+y*y+y*(16*G+y*y+64*G*G).sqrt())/(8*(1-y*y))
    a = ((1+4*T).sqrt()-1)/2
    assert A(".04") < a < A(".25")
    e = A("1e-15")
    edge = ((a-e)*(1+a-e)-G)/(T.sqrt()*(1+2*a))
    assert 2*edge*(1-A("5e-8")) > s+A("5e-8")
    if A("1.3")*A(l) - 2*(entropy(a)-entropy(b)) > A(".2625"):
        return 1
    mid = (l+r)/2
    return mid_shell(l,mid,depth+1)+mid_shell(mid,r,depth+1)


def apply(d,q,Y):
    D = A(d)
    R = (D*D+1).sqrt()
    k = R/2
    h = (D+R-1)/4
    gamma = (qstar/A(q)).log()
    assert k < A("1.30031")
    budget = A(".000277")
    for (_,delta,*_), (next_R,*_) in zip(caps,caps[1:]):
        z = A("1.30031")*A(next_R)
        assert z < 1 and A(delta)-(z-1-z.log()) < budget
    assert A(caps[-1][1]) < budget
    assert h.log() > gamma+budget+A("1e-7")
    assert (100*A(m0)**2).log() < A("1e-7")*m0
    Y = A(Y)
    t = (-A.pi()*Y).exp()
    assert 2*Y*t<1 and (A.pi()/2 + 2*A.pi()*Y**2)*t<1
    x = (Y+t/2)/(1-2*Y*t)
    assert x-1/(4*x)>D
    print("q",q,"D",d,"Y",Y.str(8),"cap slack",(h.log()-gamma-budget).str(7))


if __name__ == "__main__":
    for data in caps:
        three_rows(*data)
    assert (A("1.3")).log() < A(".26237")
    assert A(1)/A("1.3")**2/2 > A(".29")
    assert (2*A("2.4")*A("1.53")-A("1.53")**2-1)/4 > 1
    assert A(".51")*((5-A("1.53"))/A("5.2"))**2 > A(".225")
    assert A("1.3")*A(".225") > 1/(5-A("1.53"))
    short = shells(Q(15,100),Q(51,100),Q(6366,10000),A(".7"),A(".001"))
    low = shells(Q(225,1000),Q(54,100),Q(6366,10000),A("1.3"),A(".2625"))
    mid = mid_shell(Q(54,100),Q(71,100))
    assert A(low+mid+short).log() < m0*A(".0001")
    print("short, low, middle shell counts",short,low,mid)
    apply("2.40058",".6366195","2.49545")
    apply("2.40065",".6366","2.49552")
    Y = A("3.7")
    assert Y-1/(4*Y)>3
    b = A.pi()*A(".318")/(2*(A.pi()*Y).cosh()**2)
    tau = m0*b*b
    eta = 71*b.sqrt()+(17+tau.log()/2)/tau
    gain = (1-eta)*b/(2*A(2).log())
    assert gain > A("1.1523e-10")
    print("Y = 3.7, n >= 2e24, localized gain",gain.str(16))
