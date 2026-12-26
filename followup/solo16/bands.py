"""Exact pooled charges retaining the diagonal correction at nonzero excess."""
from math import comb
from flint import fmpq as Q, fmpq_poly
from certificate import positive

def lower(d,e):
    return d*(1+e/2-e*e/8)

def upper(d,e):
    return d+e+max((d-2)*e/2,(d-2)*(e/2-e*e/8))

def bern(items,lo,hi,excess):
    """Coefficients of a polynomial in t on [lo,hi]. Entries are in Q[x]."""
    total=sum(a for _,a,_,_ in items)
    k0=min(k for k,_,_,_ in items)
    n=max(k for k,_,_,_ in items)-k0
    def ph(i,j):
        return sum(comb(j,r)*comb(n-j,i-r)*lo**(j-r)*hi**r
                   for r in range(min(i,j)+1))/Q(comb(n,i))
    weighted=[(k-k0,a/total*(p-(1-(1+excess)**(-k))*f/2)) for k,a,p,f in items]
    return [sum(ph(i,j)*v for j,v in weighted) for i in range(n+1)]

def profiles(items,h,guard,edges,levels):
    assert 0<h<=guard<1
    assert len(levels)>=2 and levels[0]==0 and levels[-1]==h
    assert all(x<y for x,y in zip(levels,levels[1:]))
    if h<guard:
        for p in bern(items,1/(1+guard),1/(1+h),h):
            positive(-p,1-edges[-1]/2,1-edges[0]/2)
    kmin=min(k for k,_,_,_ in items)
    for a,b in zip(levels,levels[1:]):
        A=1/(1+a)
        yield a,b,[p*A**kmin for p in bern(items,1/(1+b),A,a)]

def verify(items,h,guard,edges,levels,fees):
    pieces=0
    for (a,b,polys),prices in zip(profiles(items,h,guard,edges,levels),fees,strict=True):
        assert len(prices)==len(edges)-1 and min(prices)>=0
        for L,R,val in zip(edges,edges[1:],prices):
            x,y=1-R/2,1-L/2
            for p in polys:
                q=p(fmpq_poly([(x+y)/2,(y-x)/2]))
                if q[0]+sum(map(abs,q.coeffs()[1:]))<val:pieces+=1
                else:pieces+=positive(val-p,x,y)
    print('Shared excess bands PASS',len(levels)-1,pieces,flush=True)

def windows(h,edges,levels,fees):
    from check_mid import size
    for a,b,costs in zip(levels,levels[1:],fees):
        for L,R,fee in zip(edges,edges[1:],costs):
            if fee>0:
                x,y=lower(L,a),upper(R,b)
                yield x,y,fee*size(x,h,True)
