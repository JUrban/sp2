"""Directed bounds in scaled integers. Radii are always passed as squares."""
from functools import lru_cache
import numpy as np
from flint import arb, fmpq as Q, ctx

ctx.prec=96
cache=lru_cache(None)
A=10**9
U=2**20
Z=25*U//64
R=U//2
M=4*Z
H=[0]+[k*U//4 for k in range(1,6)]+[5*U//4,6*U//4]
L=[U]+H[1:6]+[6*U//4,6*U//4]
P=[6*U//4]+[M]*4+[6*U//4,M,M]
N=512
START=Q(5,18)
def ceildiv(a,b):
    return -((-a)//b)
def down(v):
    return int((arb(v)*A).lower().floor().fmpz())
def up(v):
    return int((arb(v)*A).upper().ceil().fmpz())
def r(x):
    return arb(Q(int(x),U))
def b(x):
    return arb(Q(int(x),A))
def gapval(x,y,c):
    a,d=r(x),r(y)
    return ((a+d-r(c))/(2*(a*d).sqrt())).min(1).max(-1).acos()
@cache
def gap(x,y,c):
    if (x+y-c)>=0 and (x+y-c)**2>=4*x*y:
        return 0
    if (x+y-c)<=0 and (x+y-c)**2>=4*x*y:
        return down(arb.pi())
    return down(gapval(x,y,c))
def gmin(x,X,y,Y,c):
    return min(gap(a,d,c) for a in (x,X) for d in (y,Y))
def sep(i,j):
    if not i or not j:
        return H[i]+H[j] or 2*U
    w=H[i]+H[j]
    return min(max(5*U//2-w,w-2*U),U if i==j else 2*U)
@cache
def cap(x,t=Z):
    if x>=4*t:return 0
    a,d=r(x),r(t)
    return up(d*(a/(4*d)).sqrt().acos()-(a*(4*d-a)).sqrt()/4)
@cache
def beta(t=Z):
    return down(r(t)-1/arb.pi())
def budget(angle,t=Z):
    return angle*beta(t)//A
@cache
def times(t,n):
    step=(Q(t,U)-START)/n
    return [START+step*k for k in range(n+1)]
def shadow(x,t):
    if Q(int(x),U)>=4*t:return 0
    return up((r(x)/(4*arb(t))).sqrt().acos())
@lru_cache(1200)
def f(x,t=Z,n=N):
    return np.array([shadow(x,z) for z in times(t,n)],dtype=np.int64)
def fu(x,t=Z,n=N):
    return f(x,t,n)[1:]
def fl(x,t=Z,n=N):
    return f(x,t,n)[:-1]-1
def charge(v,t=Z):
    m=len(v)
    # |v[k]| below 10^10 and m<=4096 for all calls
    assert 0<m<=4096
    return ceildiv(int(np.maximum(0,v).sum())*(18*t-5*U),18*U*m)
def split(*boxes):
    i=max(range(len(boxes)),key=lambda j:boxes[j][1]-boxes[j][0])
    x,X=boxes[i]
    y=(x+X)//2
    assert x<y<X,boxes
    return [boxes[:i]+(pair,)+boxes[i+1:] for pair in ((x,y),(y,X))]
def check(test,*boxes):
    if test(*boxes):
        return 1
    return sum(check(test,*args) for args in split(*boxes))
assert __debug__
