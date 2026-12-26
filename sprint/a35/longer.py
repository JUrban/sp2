"""Small exact checks for arbitrary ambient row counts. See longer.md."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement,product
from math import comb,prod
if not __debug__:
    raise RuntimeError("Enable assertions")

def dimension(n,u):
    assert n>=2*len(u)+2
    result=Fraction(1)
    for i,a in enumerate(u,1):
        m=n-2*i+2
        result*=Fraction(comb(m+a-3,a)*(2*a+m-2),m-2)
        for j,c in enumerate(u[i:],i+1):
            result*=Fraction((a-c+j-i)*(a+c+n-i-j),(a+j-i)*(a+n-i-j))
    assert result.denominator==1
    return result.numerator

def shifts(u):
    p=len(u)
    out=Counter()
    for i,a in enumerate(u,1):
        z=a-i
        out[2*z]+=1
        out[-2*i]-=1
        for h in range(a):out[h-2*i]+=1
        for j,c in enumerate(u[i:],i+1):
            out[z+c-j]+=1
            out[z-j]-=1
    assert min(out.values(),default=0)>=0
    return +out

def probability(n,u,b,a,sign):
    X=[2*z+n-2*i for i,z in enumerate(u,1)]
    Y=[2*z+n-1-2*j for j,z in enumerate(b,1)]
    x=X.pop(a)
    return Fraction((x+sign*(n-2*len(u)))*prod((x+sign)**2-y*y for y in Y),
                    2*x*prod(x*x-v*v for v in X))

def squared_edge(n,u,b,a):
    X=[2*z+n-2*i for i,z in enumerate(u,1)]
    Y=[2*z+n-1-2*j for j,z in enumerate(b,1)]
    x=X.pop(a)
    r=n-2*len(u)
    return Fraction((x+r)*(x+2-r)*prod(((x+1)**2-y*y)**2 for y in Y),
                    4*x*(x+2)*prod((x*x-v*v)*((x+2)**2-v*v) for v in X))

def pairs(u):
    # For q >= -2p it suffices to truncate (1) at i,j <= 2p+u_1.
    p=len(u)
    z=u+(0,)*(p+u[0])
    x=[a-i for i,a in enumerate(z,1)]
    out=Counter()
    for i,j in combinations_with_replacement(range(len(z)),2):
        out[x[i]+x[j]]+=1
        out[-i-j-2]-=1
    return Counter({q:m for q,m in out.items() if q>=-2*p and m})

def test():
    count=edges=0
    for p in range(1,7):
        for vals in combinations_with_replacement(range(5),p):
            u=tuple(reversed(vals))
            f=shifts(u)
            assert f==pairs(u)
            n=2*p+2+sum(vals)%2
            d=dimension(n,u)
            assert d*prod((n+1+q)**m for q,m in f.items())==dimension(n+1,u)*prod((n+q)**m for q,m in f.items())
            top=sorted(f.elements(),reverse=True)
            for b in product(*(range(y,x+1) for x,y in zip(u,u[1:]))):
                bot=sorted(shifts(b).elements(),reverse=True)
                assert len(top)>=len(bot) and all(x>=y for x,y in zip(top,bot))
                total=0
                for a,sign in product(range(p),(-1,1)):
                    v=u[:a]+(u[a]+sign,)+u[a+1:]
                    t=probability(n,u,b,a,sign)
                    if v[a] < (b+(0,))[a] or (a>0 and v[a]>b[a-1]):
                        assert t==0
                        continue
                    assert t>0
                    total+=t
                    if sign<0:continue
                    r=probability(n,v,b,a,-1)
                    assert d*t==dimension(n,v)*r
                    assert t*r==squared_edge(n,u,b,a)
                    edges+=1
                assert total==1
                count+=1
    print("verified dimension shifts, pair counts and interlacing tests",count)
    print("verified increasing edges and detailed balance",edges)

if __name__=="__main__":test()
