"""Nonnegative Catalan moments, scaled to integer recurrences."""
from math import comb, factorial, lcm, prod
from functools import lru_cache
from flint import fmpq as Q

@lru_cache(None)
def tables(n,m):
    L=lcm(*range(1,2*m+n+1))
    steps=[]
    for j in range(n-1,-1,-1):
        steps.append([[comb(k,i)*(L//(2*k+n-j if j else 1)) for i in range(k+1)] for k in range(m+1)])
    D=10**14
    coeffs=[comb(2*k+n,k)*n//(2*k+n)*D**(m-k) for k in range(m+1)]
    return L,D,steps,coeffs

def catalan(n,y,R,b,c,m=14):
    if y<=R: return Q(0)
    d=[y-Q(2*j,j+1) for j in range(n-2)]+[y-b,y-min(c,R)]
    assert all(t>=y-R for t in d) and all(t>u for t,u in zip(d,d[1:]))
    L,D,steps,coeffs=tables(n,m)
    length=y-R
    E=[1]+[0]*m
    for j in range(n-1,-1,-1):
        scaled=D*length/4*(1/d[j]-(1/d[j-1] if j else 0))
        v=int(scaled)
        assert 0<=v<=scaled
        powers=[v**k for k in range(m+1)]
        E=[sum(a*powers[k-i]*E[i] for i,a in enumerate(row))
           for k,row in enumerate(steps[n-1-j])]
    assert E[0]*factorial(n-1)==L**n
    series=Q(sum(a*b for a,b in zip(E,coeffs))*factorial(n-1),D**m*L**n)
    return (1+max(0,c-R)/length)*(length/2)**n*series/prod(d)
