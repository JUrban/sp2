"""Independent outward-rounded cap and Gaussian inequalities, by Arb.

Run taskset -c 2 venv/bin/python -B sprint/a40/packet.py from the root.
"""
from flint import arb as A, ctx
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 192
pi = A.pi()
m0 = 10**24
N0 = 2*m0 + 1
qstar = A(".6366197")
w = 10**5

# R, delta, interlacing a1,b1,a2,b2,a3,b3.
rows = [
    ".75  .00036   .13959319 .01520530034 .0018161131  .00020930604 .00002014688 .000001031069",
    ".88  .000066  .20113549 .028590356   .00448306356 .00064798786 .00007197382 .000003910437",
    ".901 .000051  .21147674 .0310819049  .00503416772 .00074552621 .00008391351 .000004580761",
    ".907 .0000473 .21444776 .03180780246 .00519697728 .00077459872 .00008748485 .000004781382",
]
caps = [tuple(map(A, row.split())) for row in rows]


def H(x):
    return (x+1)*(x+1).log() - x*x.log()


def box(x, err):
    # The radius of arb(mid, rad) is rounded outwards.
    return A(x, err)


def residues(a,b):
    # Work in units of N. The interval calculation also encloses the
    # prescribed +/-1e-14 per-difference adjustments in three.py.
    jitter = A("5.1e-15")
    assert jitter > A(w+5)/N0
    d = [box(x,jitter) for x in (*a, *(-1-t for t in a), 0)]
    r = [box(x,jitter) for x in (*b, *(-1-t for t in b))]
    # Check order in the diagonal cofactor formula, including d_0.
    seq = [d[0],r[0],d[1],r[1],d[2],r[2],d[6],r[5],d[5],r[4],d[4],r[3],d[3]]
    assert all(x>y for x,y in zip(seq,seq[1:]))
    weights = [
        prod(x-z for z in r) / prod(x-z for j,z in enumerate(d) if i!=j)
        for i,x in enumerate(d)
    ]
    assert all(x>0 for x in weights)
    assert sum(weights).contains(1)
    return 2*sum((weights[i]*weights[i+3]).sqrt() for i in range(3))


def three_rows():
    assert A(10**6+1).log()<15
    loss = A("1e-9")
    for R,delta,*ab in caps:
        a,b = ab[::2],ab[1::2]
        assert ab[-1]>A("1e-6")+A(1)/N0 and ab[0]<A(".25")
        assert all((u-v)*N0>w+5 for u,v in zip(ab,ab[1:]))
        assert all((u-2*v)*N0>2 for u,v in zip(b,b[1:]))
        edge = residues(a,b)
        s = 1-qstar/(2*R)
        slack = edge*(1-A(5)/w**2)-s
        assert slack > loss
        assert (pi/(w+1)).cos() > 1-A(5)/w**2
        # The cost after truncating harmonic dimensions in dimension N-1.
        assert H(b[0])<1 and 7*H(b[0])+15<24
        gap = sum(H(u)-H(v) for u,v in zip(a,b))
        prefactor = (A(w**3*8*(2*N0)**3)/loss).log()+72+gap
        # (constant + 3 log(2m+1))/m decreases.
        assert 3<prefactor<80*A(10).log()+3*A(N0).log()<m0*loss
        margin = 1+R.log()+delta-2*gap-loss
        assert margin>0
        if R>A(".906"):
            assert margin>A("7e-8")  # permits .00004723 in the last row
        print("R", R.str(5), "spectral gap", slack.str(8), "entropy slack", margin.str(8))


def simple_path():
    # The K-trivial path, see README.md. For 0<=u<=u(.93)
    # all path edges give the required trial vector bound.
    inc = A("1e-9")
    u = ((1-A(".93")**2).rsqrt()-1)/2
    assert u+inc < A(".87")
    assert 4*inc*(1-A(".93")**2)-A(4)/N0>inc/2
    assert 27000/(inc*N0*N0)<(inc/50)**3
    assert (A(2).log()+H(A(".87"))+N0*H(2*inc))/m0<A("1e-7")
    z = A(".87")
    derivative = 1/((z*(1+z)).sqrt()*(1+2*z)**2)
    assert derivative > A(".1")
    width = 10**6
    assert (width+2)/A(N0)<inc/2
    gap = A("1e-11")
    assert derivative*inc/2 - A(5)/width**2 - A(4)/N0 > gap
    assert 2*H(inc)+(H(z)+(A(width)/gap).log())/m0 < A("1e-7")

    # Optional one-row bound in a26/README.md. Use the same compression.
    a,b = A(".10565"), A(".005")
    j = A("1e-15")
    assert (10**4+4)/A(N0)<j
    d = [box(r,j) for r in (a,-1-a,0)]
    r = [box(t,j) for t in (b,-1-b)]
    p = [prod(t-y for y in r) / prod(t-z for k,z in enumerate(d) if k!=i)
         for i,t in enumerate(d)]
    bound = 2*(p[0]*p[1]).sqrt()*(pi/10001).cos()
    assert bound>A(".5400396")+A("5e-8")
    assert (A(10**4*2*N0)/A("5e-8")).log()+10+H(a)<m0*A("1e-9")
    print("Both one-row bounds verified")


def rate(R):
    s = 1-A(".3183")/R
    assert 0<s<A(".93")
    return 2*H(((1-s*s).rsqrt()-1)/2)


def cells():
    t = A("1e-7")
    assert 4*A(".15")<A(".6366")
    # Use integer endpoints to decide the zero-cosine case.
    for j in range(900,7500):
        l = A(j)/10000
        B = rate(A(j+1)/10000) if j>=3183 else A(0)
        if 1500<=j<6500:
            assert B<A(".89")*l
        if j<6930:
            assert B < A("1.098")*l-A(".098")
        assert B<A("1.0963")*l-A(".094")
    assert (A(5000).log()/m0+t)<A(".01")*A(".15")
    assert (A(6600).log()/m0+t)<A(".094")-A(".092")
    print("All 6600 mesh cells verified")


def params(D):
    # At rho=1. kappa is increasing since its derivative has this sign.
    S = (1+D*D).sqrt()
    t,L = 1/D, S-D
    C,c,k = (D-t)/4,S/4,(2*S-D+t)/4
    assert 2*D/S>1+1/D**2
    assert 0<L<t<1
    assert (k-c-(t+L)/4).contains(0)
    assert (c-C-(t+L)/4).contains(0)
    assert (k/c).log()<A(".092")
    assert (t+L)/(4*c*k)<A(".089")
    return C,c,k


def gaussians():
    for d,g in [("3.87318",".6366197"),("3.87331",".6366"),("3.8731785",".6366197")]:
        sharpen = d=="3.8731785"
        last = A(".00004723" if sharpen else ".0000473")
        C,c,k = params(A(d))
        assert C>A(".90") and A("1.0963")<k<A("1.0964")
        cost = (qstar/A(g)).log()
        assert cost<A(".000031")
        for (R,delta,*_), (end,*_) in zip(caps,caps[1:]):
            t = A("1.0964")*end
            assert t<1
            assert delta+1+t.log()-t<last
        spare = c.log()-cost-last
        assert spare>A("1e-9" if sharpen else "1e-7")>A(100*m0**2).log()/m0
        print("D", d, "kappa", k.str(14), "radial margin", spare.str(10))
    assert (A(".65").sqrt()-A(".3"))**2>A("2.87")*A(".089")
    assert A(".3")*A("2.87")+2*A(".7").log()>A(".14")
    for d,g,Y,delta in [("3.904",".6366","3.96702",".00745"),
                        ("3.88188",".6366","3.94525",".00215"),
                        ("3.88175",".6366197","3.94512",".002119")]:
        C,c,k = params(A(d))
        assert C>A(".905") and k>A("1.098")
        assert A(Y)-1/(4*A(Y))>A(d)
        if d=="3.904":
            R = A(".583")
            code = rate(R)+A("1e-7")
        else:
            R = A(g)/(2*(1-A(".5400396")))
            code = 2*(H(A(".10565"))-H(A(".005")))+A("1e-9")
        assert R<A(".693") and code<1+R.log()+A(delta)
        assert c.log()-A(delta)>A("5e-7")>A(4*m0*(2*m0+2)).log()/m0
    print("Auxiliary Gaussian parameter ranges verified")


if __name__=="__main__":
    three_rows()
    simple_path()
    cells()
    gaussians()
