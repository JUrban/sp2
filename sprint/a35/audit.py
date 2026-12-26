"""Small independent consistency checks for the formulas and the saved intervals."""
from fractions import Fraction
from itertools import product
from math import prod,isqrt,factorial
from random import Random
from radial import action,dimensions,scale,moments,A,ctx
if not __debug__:
    raise RuntimeError("Enable assertions")

def weyl(n,u):
    base=[n-2*r for r in range(1,n//2+1)]
    vals=[z+(2*u[i] if i<len(u) else 0) for i,z in enumerate(base)]
    def f(t):
        return (prod(t) if n%2 else 1)*prod(x*x-y*y for i,x in enumerate(t) for y in t[i+1:])
    a,b=f(vals),f(base)
    assert a%b==0
    return a//b

def probability(n,k,m,u,a,sign):
    x=[n-2-2*r+2*t for r,t in enumerate(u)]
    y=[n-3+2*k,n-5+2*m]
    t=x.pop(a)
    return Fraction((t+sign*(n-6))*prod((t+sign)**2-v*v for v in y),
                    2*t*prod(t*t-v*v for v in x))

def C(n,u):
    return sum(t*(t+n-2*r-2) for r,t in enumerate(u))

def formulas():
    ctx.prec=200
    rng=Random(3535)
    count=0
    for n in range(8,19):
        for k,m in product(range(5),repeat=2):
            if k<m:continue
            v={u:rng.randrange(-7,8) for u in product(range(k,k+5),range(m,k+1),range(m+1))
               if rng.randrange(3)}
            J,D=action(n,k,m,v)
            jj,dd={},{}
            for u,b in v.items():
                root,rank=dimensions(n,k,m,{u:1})
                assert (root**2).contains(weyl(n,u)) and rank.contains(weyl(n-1,(k,m)))
                total=0
                for a,sign in product(range(3),(-1,1)):
                    t=list(u);t[a]+=sign;t=tuple(t)
                    p=probability(n,k,m,u,a,sign)
                    if not(t[0]>=k>=t[1]>=m>=t[2]>=0):
                        assert p==0
                        continue
                    assert p>0
                    total+=p
                    q=probability(n,k,m,t,a,-sign)
                    assert p*weyl(n,u)==q*weyl(n,t)
                    z=isqrt(int(p*q*scale**2))
                    jj[t]=jj.get(t,0)+b*z
                    dd[t]=dd.get(t,0)+b*z*(C(n,u)-C(n,t))
                    count+=1
                assert total==1
            assert jj==J and dd==D
    print("verified Weyl products, transition and commutator entries",count)

def gamma():
    ctx.prec=180
    for t in (A('2.34'),A('3.9'),A(11),A(16)):
        for j,y in enumerate(moments(t)):
            # Compare the closed form to Arb's lower incomplete gamma function.
            assert y.overlaps(t.gamma_lower(j+4)/6)
    print("verified moments")

if __name__=="__main__":
    formulas()
    gamma()
