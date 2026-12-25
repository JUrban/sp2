"""Certified radius transfer from the short vertices back to planar faces."""
from functools import lru_cache
from math import comb,factorial
from flint import fmpq as Q
from fractions import Fraction
from check import turns, transfer, minimum_slope
import sys

def rat(x):
    y=Fraction(x)
    return Q(y.numerator,y.denominator)

def lower(n,y,R,b,c,m=14):
    """Catalan expansion with shifted deficits, then convex extension in c."""
    if y<=R:
        return Q(0)
    d=[y-Q(2*j,j+1) for j in range(n-2)]+[y-b,y-min(c,R)]
    assert all(t>=y-R for t in d) and all(t>u for t,u in zip(d,d[1:]))
    denom=Q(1)
    for t in d:
        denom*=t
    inv=[1/t for t in d]
    step=[inv[0]]+[v-u for u,v in zip(inv,inv[1:])]
    E=[Q(1)]+[Q(0)]*m
    for j in range(n-1,-1,-1):
        p=[step[j]**i for i in range(m+1)]
        E=[sum(comb(k,l)*p[k-l]*E[l] for l in range(k+1))/(2*k+n-j if j else 1)
           for k in range(m+1)]
    L=y-R
    assert E[0]*factorial(n-1)==1
    series=sum(Q(n,2*k+n)*comb(2*k+n,k)*(L/4)**k*factorial(n-1)*E[k] for k in range(m+1))
    return (1+max(0,c-R)/L)*(L/2)**n*series/denom

parameters={
    5: ('1.69','1.72','1.728','1.455','1.615','0.28','2.61e-9','1.06e-6','0.504437299023206166'),
    6: ('1.67','1.766','1.777','1.745','2','0.295','1.95e-6','1.56e-4','0.400340550250618')
}
def check(n,params=None):
    R,H,H1,e,e1,g,p,mu,li=map(rat,params or parameters[n])
    b,c,a=[Q(2*j,j+1) for j in range(n-2,n+1)]
    q0=b+2*(2-b)**2/(4-b)
    assert a<q0<H<H1 and 0<g<=8/(4-b)**2-1 and mu>0
    turns(n,Fraction(str(H)))
    minimum_slope(n,Fraction(str(R)),Fraction(str(H1)))
    def ks(h,t):
        return list(map(rat,transfer(n,Fraction(str(h)),Fraction(str(t)))))
    kb,kc=ks(H,e)
    jb,jc=ks(H1,e1)
    A=min(lower(n,H1,R,b,c),lower(n,H,R,b+jb*(H-a),c+jc*(H-a)))
    assert A>p and 0<g*kb<1
    @lru_cache(None)
    def B(x):
        return lower(n,x,R,b+kb*(x-a),c+kc*(x-a))
    def short(x,y,depth):
        if B(x)>=p+mu*((y-q0)-g*kb*(y-a)):
            return 1
        assert depth>0,('short',float(x),float(y),float(B(x)))
        z=(x+y)/2
        return short(x,z,depth-1)+short(z,y,depth-1)
    nshort=short(a,H,18)
    hi=4-4/H
    def mixed(x,y,l,r,depth):
        r=min(r,4-4/(4-4/y))
        if l>r:
            return 1
        loss=(y-l)*max(0,p-B(x)+mu*g*(r-b-kb*(x-a)))
        W2=min((z-r)*(H-z) for z in (4/(4-r),hi))
        assert W2>0
        if (4*loss)**2 <= 4*W2*(A-p)**2:
            return 1
        assert depth>0,('mixed',float(x),float(y),float(l),float(r),float(4*loss),float(4*W2*(A-p)**2)**.5)
        if 2*(y-x)>r-l:
            z=(x+y)/2
            return mixed(x,z,l,r,depth-1)+mixed(z,y,l,r,depth-1)
        z=(l+r)/2
        return mixed(x,y,l,z,depth-1)+mixed(x,y,z,r,depth-1)
    nmixed=mixed(a,H,b,4-4/hi,32)
    print(n,'PASS',nshort,'short intervals',nmixed,'mixed boxes','endpoint',li*(1-p),float(li*(1-p)),flush=True)
    return li*(1-p)

if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    for n in (5,6): check(n)
