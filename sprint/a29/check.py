"""Independent rational audit of the seven-dimensional dihedral estimate."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import product
from math import comb, factorial, floor, isqrt, lcm, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

R = Q(81, 50)
a = [Q(2*i,i+1) for i in range(8)]
S, B, C, A = a[4:]
grid, scale = 2000, 10**14
degree = 13

# Coefficients of E exp(sum t_i d Z_i) on independent mean-one exponentials.
indices = [(i,j,n-i-j) for n in range(degree+2)
           for i in range(n+1) for j in range(n+1-i)]
weights = {z:prod(comb(2*r,r)*factorial(r) for r in z)
           for z in indices if sum(z)<=degree}

def sample(w):
    ps = [(w-R)/(w-v) for v in a[:4]]
    assert all(0<p<1 for p in ps)
    d = lcm(*(p.denominator for p in ps))
    b = [floor(d*p) for p in ps]
    g = Counter({(0,0,0):1})
    for r in (2,1,0):
        for i,j,t in indices:
            v = g[i,j,t-1] if t else 0
            if r<=1 and j:
                v += g[i,j-1,t]
            if r==0 and i:
                v += g[i-1,j,t]
            g[i,j,t] += b[r]*v
    totals = [0]*(degree+1)
    for (i,j,t), multiplier in weights.items():
        n = i+j+t
        totals[n] += multiplier*(((n+5)*d-b[3])*g[i,j,t] - (t+1)*g[i,j,t+1])
    return 315*prod(ps)*sum(Q(z, factorial(n+5)*d*(4*d)**n)
                            for n,z in enumerate(totals))

@cache
def table():
    top = Q("2.01")
    assert sum((R-v)/(top-v) for v in a[:4])>1
    assert (top*grid).denominator==(R*grid).denominator==1
    vals = [0]*(floor(grid*R)+2)
    for i in range(len(vals),floor(top*grid)+1):
        gap = i-1-floor(grid*R)
        fac = 1+Q(13*(gap+1)**4,8*gap**6)
        vals.append(floor(scale*sample(Q(i,grid))/fac))
    assert all(0<=v-u<=w-v for u,v,w in zip(vals,vals[1:],vals[2:]))
    return vals

@cache
def cells(d):
    counts = Counter()
    h = 60*d*d
    for cube in product(range(d), repeat=3):
        m = [0]
        for j,i in enumerate(sorted(cube)):
            n = cube.count(i)
            r = j+1-sum(x<i for x in cube)
            assert 1<=r<=n<=3
            sr = 60*i*i + Q(120*i*r,n+1)+Q(60*r*(r+1),(n+1)*(n+2))
            assert sr.denominator==1 and m[-1]<sr<h
            m.append(floor(sr))
        m.append(h)
        counts[tuple(m[j]-m[j-1] for j in (4,3,2,1))] += 1
    assert sum(counts.values())==d**3
    return counts

@lru_cache(32768)
def exterior(s,b,c,q,d):
    vals = table()
    radii = [s,b,c,q]
    assert all(v<=w<=2 for v,w in zip(a[4:],radii))
    den = lcm(*(u.denominator for u in radii))
    h = den*60*d*d
    r1,r2,r3,r4 = [floor(u*den)*grid for u in radii]
    total = 0
    for (i,j,k,l), mult in cells(d).items():
        left, part = divmod(i*r1+j*r2+k*r3+l*r4,h)
        total += mult*(vals[left]*h+(vals[left+1]-vals[left])*part)
    return Q(total*10**6, h*scale*6*d**3)

resolution = 10**18
eps = Q(1,resolution)
def sqrt_lower(s):
    return Q(isqrt(floor(s*resolution**2)),resolution)

def atan_bounds(u,n=10):
    assert 0<=u<=Q(1,4) and n>0 and n%2==0
    lo = u*sum((-u*u)**j/(2*j+1) for j in range(n))
    return lo,lo+u**(2*n+1)/(2*n+1)

PI_LO = Q("3.141592653589793238")
PI_HI = PI_LO+eps
assert PI_LO < 16*atan_bounds(Q(1,5),16)[0]-4*atan_bounds(Q(1,239),6)[1]
assert PI_HI > 16*atan_bounds(Q(1,5),16)[1]-4*atan_bounds(Q(1,239),6)[0]

@lru_cache(32768)
def angle(s):
    # Three half-angle substitutions for arctan(sqrt(s)).
    l = sqrt_lower(s)
    r = l+eps
    for _ in range(3):
        l = floor(l*resolution/(1+sqrt_lower(1+l*l)+eps))*eps
        r = (1+floor(r*resolution/(1+sqrt_lower(1+r*r))))*eps
    return (8*floor(atan_bounds(l)[0]*resolution)*eps,
            8*(1+floor(atan_bounds(r)[1]*resolution))*eps)

def upper(q):
    return 4-4/q

@lru_cache(32768)
def slope(n,q):
    assert a[n]<=q<2
    ell = (n+1)*(2/q-1)*(1-sqrt_lower(1-a[n-1]/q)-eps)
    assert 0<ell<1
    return ell

def assembly(P,endpoint):
    v_lo = 16*PI_LO**3/105
    v_hi = 16*PI_HI**3/105
    theta = Q("10.6613798993")
    epsilon = R-1-4/(12-Q("2.355")**2)
    assert epsilon==Q(2929,12907950)
    tail_hi = comb(2000,3)*epsilon**5/2
    assert 0<tail_hi<Q("4.005e-10")
    g0 = Q(2435455380809,125000000000000)
    kernel0 = Q(16803837047543,200000000000000)
    c1 = v_lo*sqrt_lower(R)**7-theta-tail_hi-g0
    c2 = kernel0*sqrt_lower((4*PI_LO/7)**7)
    assert c1>0 and c2>0
    rho = endpoint/v_hi
    margin = c1*rho+c2*rho*rho - (1-Q(P,10**6))
    assert margin>0
    print("rational endpoint",endpoint,"quadratic margin >=",floor(margin*10**12),"/ 10^12")
    # Also test the quadratic directly on a decimal grid.
    denominator = 10**15
    lower, upper = 0,denominator
    while lower+1<upper:
        midpoint = (lower+upper)//2
        test = Q(midpoint,denominator)/v_hi
        if c1*test+c2*test**2>1-Q(P,10**6):
            upper = midpoint
        else:
            lower = midpoint
    test = Q(upper,denominator)/v_hi
    gap = c1*test+c2*test**2-(1-Q(P,10**6))
    assert gap>0 and 0<upper<denominator
    print(f"direct strict bound 0.{upper:015d} margin >= {floor(gap*10**18)}/10^18")
    return Q(upper,denominator)

def audit(weighted):
    if weighted:
        H, J = Q("1.873"), Q("1.96")
        mu, alpha, eta, P, mesh = 265, 15100, 28900, 700, 10
        factor = Q("5.82")
        published = Q("0.316242565048599")
    else:
        H, J = Q("1.88"), Q("1.94")
        mu, alpha, eta, P, mesh = 204, 7100, 8900, 600, 9
        factor = Q(0)
        published = Q("0.316273889202560")
    print("exterior, millionths",P)
    K, e, k = Q("1.85"), Q("0.0011"), Q("0.309")
    gamma = (K-1)*PI_HI/(10*K)
    assert 0<gamma<1 and gamma**3 < 3*e*(1-gamma**2)
    assert 0<k and (4*k+1)**2<5 and 0<7*e<1 and A<H<J<2
    assert K>1 and min(mu, alpha, eta, P)>0
    z0 = ((K-1)*k+e)/K
    d = (K-1)/(4*K+1)

    if weighted:
        assert 3<factor<7 and (factor-3)**2<8 and factor*(1-A/2)<1
        q1 = Q("1.83")
        c1 = K*(1-z0*(4-q1-B)/(q1-B))
        assert A<q1<H and 0<z0<Q(1,7)
        assert c1>max(1,Q(112,9)*(q1-A))
        assert K*(1-z0)>max(1,7*(q1-B))

    def short(x,y,depth=0):
        assert A<=x<y<=H and depth<30
        c = (x-A)*slope(7,y)
        b = c*slope(6,upper(y))
        s = b*slope(5,upper(upper(y)))
        f = exterior(S+s,B+b,C+c,x,16)
        z = (y-B)/(4-y-B)
        excess = K*max(0,1-z0/z)
        rmin = factor*(1-y/2)
        rmax = factor*(1-x/2)
        if excess*rmax>=1-7*e:
            m = (x+y)/2
            return short(x,m,depth+1)+short(m,y,depth+1)
        cost = (7*excess*(1/(2-y)+factor*(7/y-4))-49*(1-7*e)/y)/16
        assert 0<=rmin<=rmax<1
        if f>=P+mu*cost:
            return 1
        m = (x+y)/2
        return short(x,m,depth+1)+short(m,y,depth+1)

    def long(x,y,l,r,i,j,transition,tail,depth=0):
        assert depth<60
        r = min(r,upper(y))
        l = max(l,4/(4-i))
        j = min(j,upper(r))
        if i>j or l>r:
            return 0
        assert B<=i<=j<2 and C<=l<=r<2 and H<=x<=y<=J
        if tail:
            assert x==y==J
            v = exterior(S,i,l,x,mesh)-P
        else:
            v = exterior(S+slope(5,j)*(i-B),i,l,x,mesh)-P
            v += alpha*(slope(7,y)*(x-A)-(r-C))
            v += eta*(slope(6,r)*(l-C)-(j-B))
        if v>0:
            if not transition:
                return 1
            assert r<=upper(H)<x and r>i
            w = sqrt_lower(max(l-j,r-upper(r))*(x-r))
            beta = angle((x-r)/(r-i))[0]
            payment = d*(PI_HI-beta)
            if weighted:
                # The two angles at the short corner have these upper bounds.
                adj = angle((H-4/(4-i))/(4/(4-j)-j))[1]
                cur = angle((H-l)/max(l-j,r-upper(r)))[1]
                discount = max(Q(0),(K-1)*2*PI_LO/5-(K-1-d)*(adj+cur))/2
                payment = max(0,payment-discount)*max(0,1-7*(i-B))
            assert isinstance(payment,(int,Q)) and isinstance(v,Q)
            if w*v>=mu*payment:
                return 1
        ranges = [(x,y),(l,r),(i,j)]
        dim = max(range(3),key=lambda j:ranges[j][1]-ranges[j][0])
        left,right = ranges[dim]
        assert left<right
        m = (left+right)/2
        n = 0
        for half in ((left,m),(m,right)):
            ranges[dim] = half
            n += long(*ranges[0],*ranges[1],*ranges[2],transition,tail,depth+1)
        return n

    print("short",short(A,H))
    assert exterior(S,B,C,J,mesh)>P
    for transition,tail in [(True,True),(False,False),(True,False)]:
        lo,hi = (C,upper(H)) if transition else (upper(H),upper(J))
        n = long(J if tail else H,J,lo,hi,B,upper(hi),transition,tail)
        print("transition" if transition else "other","tail" if tail else "middle",n)
    bound = Q("0.316373955")*(1-(Q(P,10**6)-Q("0.0002805474856"))/Q("1.01"))
    assert bound<published
    direct = assembly(P,bound)
    assert direct<=Q("0.316241600099887" if weighted else "0.316273154271623")

if __name__=="__main__":
    audit(False)
    audit(True)
