"""Rational audit kernels. Only external package is python-flint."""
from flint import fmpq as Q
from functools import cache, lru_cache
from itertools import combinations_with_replacement
from math import factorial as fac, prod, lcm, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

def decimal(x):
    from fractions import Fraction
    y = Fraction(x)
    return Q(y.numerator, y.denominator)

R = {5: Q(169,100), 6: Q(167,100), 7: Q(81,50)}
a = tuple(Q(2*j,j+1) for j in range(8))
unit = 10**16
eps = Q(1,unit)

def root(z):
    assert z>=0
    return Q(isqrt(int(z*unit*unit)),unit)

def U(x):
    return 4-4/x

def slope(n,x):
    assert a[n]<=x<2
    return (n+1)*(2/x-1)*(1-root(1-a[n-1]/x)-eps)

def sample(n, w, strip, order):
    """Expand from the largest to the smallest variable.

    strip=True returns the kernel before its last (variable) p_m factor.
    Otherwise include 1-Z_m, exact for n=7 and a minorant for n=5,6.
    """
    m = n-1 if strip else min(n-2,4)
    p = [(w-R[n])/(w-z) for z in a[:m-int(strip)]]
    assert 0<min(p)<=max(p)<1
    d = lcm(*(int(v.q) for v in p))
    nums = [int(d*v) for v in p]
    # At total degree k, store sums of coefficients times factorials
    # with scaling (2d)^k. Store d*sum_i (alpha_i+1)*p_i as a mark.
    arr = [(1,0 if strip else nums[-1])] + [(0,0)]*order
    for j in range(m-1,0,-1):
        v = nums[j-1]
        new = [[0,0] for _ in arr]
        for k,(A,B) in enumerate(arr):
            if not A:
                continue
            mul = 1
            for r in range(order+1-k):
                new[k+r][0] += mul*A
                new[k+r][1] += mul*(B + (r+1)*v*A)
                mul *= (m-j+2*(k+r))*v
        arr = new
    val = sum(Q(A if strip else A*(k+m+1)*d-B,
                (2*d)**k * (fac(k+m) if strip else d*fac(k+m+1)))
              for k,(A,B) in enumerate(arr))
    return Q(fac(n), 2**m)*prod(p)*val

top = {5: Q(19,10), 6: Q(199,100), 7: Q(2)}
scale = 10**20

@cache
def table(n,strip):
    grid = 3000 if n==7 else 5000
    m = n-1 if strip else min(n-2,4)
    power = m-int(strip)
    # This additional check also implies convexity for the true strip.
    low = sum((R[n]-v)/(top[n]-v) for v in a[:power])
    assert low>1
    if n<7:
        assert low>2
        assert (low-Q(1,2))*(low-Q(3,2))>Q(3*(n-2),8)
    assert power<=4
    first = int(grid*R[n])
    assert first==grid*R[n]
    vals = [0]*(first+2)
    for i in range(first+2,int(top[n]*grid)+1):
        g = i-first-1
        factor = 1+Q(13*(g+1)**4,8*g**6)
        vals.append(int(scale*sample(n,Q(i,grid),strip,16)/factor))
    assert all(0<=v<=w for v,w in zip(vals,vals[1:]))
    if n==7:
        assert all(w-v>=v-u for u,v,w in zip(vals,vals[1:],vals[2:]))
    return grid, vals

@cache
def mesh(count,d):
    assert 2<=count<=3
    h = 60*d*d
    out = []
    for bins in combinations_with_replacement(range(d), count):
        vals = [0]
        weight = fac(count)
        for i in sorted(set(bins)):
            k = bins.count(i)
            weight //= fac(k)
            for r in range(1,k+1):
                vals.append(60*i*i + 120*i*r//(k+1)
                            + 60*r*(r+1)//((k+1)*(k+2)))
        vals.append(h)
        coeffs = tuple(v-u for u,v in reversed(list(zip(vals,vals[1:]))))
        assert min(coeffs)>0
        out.append((*coeffs,weight))
    assert sum(row[-1] for row in out)==d**count
    return out

@lru_cache(32768)
def triangle(n, radii, d):
    count = len(radii)-1
    assert (count==2 and n in (5,6)) or (count==3 and n==7)
    assert min(radii)>0 and max(radii)<=top[n]
    grid, vals = table(n,False)
    den = 10**10
    xx = [int(z*den)*grid for z in radii]
    h = 60*den*d*d
    total = 0
    if count==2:
        b,c,q = xx
        for i,j,k,mult in mesh(count,d):
            left,t = divmod(i*b+j*c+k*q,h)
            total += mult*((h-t)*vals[left]+t*vals[left+1])
    else:
        s,b,c,q = xx
        for i,j,k,l,mult in mesh(count,d):
            left,t = divmod(i*s+j*b+k*c+l*q,h)
            total += mult*((h-t)*vals[left]+t*vals[left+1])
    return Q(total*10**6, h*fac(count)*scale*d**count)

@lru_cache(32768)
def strip(n,b,c,q,d=48):
    # Jensen on one coordinate on just the support, with rational endpoints.
    assert n in (5,6) and 0<b<=R[n] and b<=c<=q<=top[n]
    if q<=R[n]:
        return Q(0)
    grid, vals = table(n,True)
    N = 10**11
    B,C,Qq,r = (int(z*N) for z in (b,c,q,R[n]))
    start = isqrt((r-C)*N*N//(Qq-C)) if C<r else 0
    u,delta = start*d,N-start
    h = 3*(N*d)**2
    den = h*N
    total = 0
    for _ in range(d):
        w = C*h + (Qq-C)*(3*u*(u+delta)+delta**2)
        u += delta
        if w<=r*h:
            continue
        left,t = divmod(w*grid,den)
        sample = ((den-t)*vals[left]+t*vals[left+1])//den
        total += sample*(w-r*h)//(w-B*h)
    return Q(delta*total*10**6,N*scale*d)

# pi/4 = atan(1/2)+atan(1/3).
def taylor(t, terms):
    assert 0<=t<1
    return sum(t*(-t*t)**j/(2*j+1) for j in range(terms))

pi0 = Q(314159265358979323846,10**20)
pi1 = pi0+Q(1,10**20)
assert pi0<4*sum(taylor(Q(1,j),40) for j in (2,3))
assert pi1>4*sum(taylor(Q(1,j),41) for j in (2,3))

@lru_cache(32768)
def angle(z):
    """Enclose atan(sqrt(z)) by reduction to [0,1/5] and alternating sums."""
    assert z>=0
    if z>1:
        lo,hi = angle(1/z)
        return pi0/2-hi, pi1/2-lo
    lo = root(z)
    hi = lo+eps
    for _ in range(2):
        lo = int(unit*lo/(1+root(1+lo*lo)+eps))*eps
        hi = (1+int(unit*hi/(1+root(1+hi*hi))))*eps
    assert 0<=lo<=hi<Q(1,5)
    return 4*int(unit*taylor(lo,8))*eps, 4*(1+int(unit*taylor(hi,9)))*eps

def validate(n,K,e,k):
    g = (K-1)*pi1/(10*K)
    assert 0<g<1 and g**3<3*e*(1-g*g)
    assert 0<k and (1+4*k)**2<5 and 0<n*e<1
