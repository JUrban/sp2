"""Small exact consistency tests for the finite graph formulas."""
from fractions import Fraction as F
from math import comb,prod
from itertools import combinations

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(l,i):
    return tuple(x+int(j==i) for j,x in enumerate(l))


def dimension(n,l):
    # Evaluate Weyl's product directly over the entire rank.
    h=[n-2*i for i in range(1,n//2+1)]
    H=[a+2*x for a,x in zip(h,l)]+h[len(l):]
    pairs=prod(F(H[i]**2-H[j]**2,h[i]**2-h[j]**2)
               for i,j in combinations(range(len(h)),2) if i<len(l))
    exact=pairs*(prod(F(a,b) for a,b in zip(H,h)) if n%2 else 1)
    factored=1
    for i,x in enumerate(l,1):
        d=n+2-2*i
        factored*=comb(d+x-1,x)-comb(d+x-3,x-2)
        for j,y in enumerate(l[i:],i+1):
            factored*=F((x-y+j-i)*(x+y+n-i-j),(x+j-i)*(x+n-i-j))
    assert exact==factored and exact.denominator==1 and exact>0
    return exact


def shifted(n,l,b):
    H=[2*x+n-2*i for i,x in enumerate(l,1)]
    G=[2*x+n-1-2*i for i,x in enumerate(b,1)]
    return H,G,n-2*len(l)


def transition(n,l,b,i,sign):
    H,G,r=shifted(n,l,b)
    x=H[i]
    # Residue of the rational resolvent, using doubled lengths.
    z=x*sign
    return F((z+r)*prod((z+1)**2-y*y for y in G),
             2*z*prod(z*z-v*v for j,v in enumerate(H) if i!=j))


def test(n,l,b):
    H,G,r=shifted(n,l,b)
    p=len(l)
    assert l[0]+p-1<=r and all(l[i]>=x+2 and x>=l[i+1]+2 for i,x in enumerate(b))
    up=[transition(n,l,b,i,1) for i in range(p)]
    down=[transition(n,l,b,i,-1) for i in range(p)]
    R=[F(prod(x*x-(y+1)**2 for y in G),prod(x*x-v*v for v in H if x!=v)) for x in H]
    assert sum(R)==1 and min(R)>0 and sum(up+down)==1 and min(up+down)>0
    assert all(2*x*a<=d*(x-r) for x,a,d in zip(H,down,R)) and 3*sum(down)<=1
    m=r-1
    A=lambda x:x*(1+x)
    beta=list(map(lambda x:F(x-m,2*m),G))
    D=dimension(n,l)
    for i,prob in enumerate(up):
        target=add(l,i)
        reverse=transition(n,target,b,i,-1)
        assert D*prob==dimension(n,target)*reverse
        alpha=[F(x-m+int(i==j),2*m) for j,x in enumerate(H)]
        x=alpha[i]
        val=prod(A(x)-A(y) for y in beta)/prod(A(x)-A(y) for y in alpha if y!=x)
        assert val>0 and prob*reverse>=A(x)*(val/(1+2*x))**2
    return [up[i]*transition(n,add(l,i),b,j,1)/
            (up[j]*transition(n,add(l,j),b,i,1)) for i,j in combinations(range(p),2)]


if __name__=="__main__":
    cases=squares=0
    for p in range(2,10):
        for n in (10*p,10*p+1):
            l=tuple(7*(p-j-1)+2 for j in range(p))
            ref=None
            for shift in (-1,0,1):
                b=tuple(7*(p-j-1)-1+shift for j in range(p-1))
                ratios=test(n,l,b)
                assert ref is None or ref==ratios
                ref=ratios
                cases+=1
                squares+=len(ratios)
    print(cases,"sample vertices,",squares,"ordered square comparisons passed")
