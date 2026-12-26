"""Finite exact formula checks for many-rows.md."""
from fractions import Fraction as F
from math import comb, prod
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def weyl(n,u):
    # Harmonic factors and pair corrections, as in the three-row checker.
    z = F(1)
    for i,h in enumerate(u):
        m = n-2*i
        z *= comb(m+h-3,h)*F(2*h+m-2,m-2)
        for j,k in enumerate(u[i+1:],i+1):
            t = n-i-j-2
            z *= F((h-k+j-i)*(h+k+t),(h+j-i)*(h+t))
    assert z.denominator == 1
    return z


def transition(x,a,b,i,sign):
    h = x+2*a[i]
    p = prod((h+sign)**2-(x+2*c-1)**2 for c in b)
    q = prod(h*h-(x+2*c)**2 for j,c in enumerate(a) if i!=j)
    return F((h+sign*x)*p,2*h*q)


def quotient_factor(x,a,b):
    # x-dependent part of D/d, and scaled log second derivative test.
    z = weyl(x+2, a[-1:])
    def y(c): return F(x*c,(x+c)**2)
    for i,k in enumerate(b):
        q = len(b)-i
        z *= prod(x+c for c in range(k,a[i]))
        z *= F(prod(x+a[i]+c for c in a[i:]),
               (x+2*q)*prod(x+k+c-1 for c in b[i:]))
        assert sum(y(a[i]+c) for c in a[i:]) >= y(2*q)+sum(y(k+c-1) for c in b[i:])
    return z


def edge_factor(x,a,b,i):
    # x-dependent part of squared J and its scaled concavity test.
    t = a[i]
    numer = [t]+[t+c for c in b for _ in range(2)]
    denom = [t+c+d for j,c in enumerate(a) for d in (0,1+(i==j))]
    def X(c): return F(x,x+c)
    def Y(c): return X(c)*(1-X(c))
    def diff(f): return sum(map(f,numer))-sum(map(f,denom))
    assert 2*diff(Y)+(diff(X)+1)**2 <= 0
    return F(prod(x+c for c in numer),prod(x+c for c in denom))


def test(u,v):
    p=len(u)
    a=[h+p-i-1 for i,h in enumerate(u)]
    b=[h+p-i-1 for i,h in enumerate(v)]
    x0=max(24*(p-1),4*(a[0]+1))
    checks = []
    for x in (x0, x0+11):
        n = x+2*p
        out = [weyl(n,u)/weyl(n-1,v)/quotient_factor(x,a,b)]
        assert sum(transition(x,a,b,i,sign) for i in range(p) for sign in (-1,1))==1
        for i in range(p):
            assert 0<=transition(x,a,b,i,-1)<=F(a[i],x+2*a[i])
            if i and u[i]==v[i-1]: continue
            c = list(a)
            c[i] += 1
            s = transition(x,a,b,i,1)*transition(x,c,b,i,-1)
            assert s>0
            out.append(s/edge_factor(x,a,b,i))
        checks.append(out)
    assert checks[0]==checks[1]
    return len(checks[0])-1


if __name__=='__main__':
    rng = Random(53)
    edges = vertices = 0
    for p in range(1,8):
        for cap in (0,1,2,5,20,50):
            for _ in range(12):
                seq = sorted([rng.randint(0,cap) for _ in range(2*p-1)],reverse=True)
                edges += test(seq[::2],seq[1::2])
                vertices += 1
    print('PASS',vertices,'vertices and',edges,'undirected edges at two dimensions each')
