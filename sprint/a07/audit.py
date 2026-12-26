"""Recheck the D7 bound with integer interval arithmetic and a second path sweep."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, factorial
from pathlib import Path
import tempfile
import subprocess
import numpy as np
import frontier as f

Z=10**20
K=f.K
N=f.N
M=96
scale=10**6

def ceil(a,b):
    return -(-a//b)

def atan(v,w):
    # v/Z <= t <= w/Z, alternating arctan series through k=31 and 32
    assert 0<=v<=w<=Z
    lo=hi=0
    a,b=v,w
    for k in range(32):
        m=2*k+1
        if k%2:
            lo-=ceil(b,m)
            hi-=a//m
        else:
            lo+=a//m
            hi+=ceil(b,m)
        a=a*v*v//(Z*Z)
        b=ceil(b*w*w,Z*Z)
    return lo,hi+ceil(b,65)

def machin():
    a,b=atan(Z//5,ceil(Z,5))
    c,d=atan(Z//239,ceil(Z,239))
    return 16*a-4*d,16*b-4*c

pi,pi_up=machin()
assert 314159*Z<100000*pi<=100000*pi_up<314160*Z

@lru_cache(None)
def cosines(n):
    assert n==N
    values=[10**8]
    for k in range(1,n//2):
        t=F(2*k*pi_up,n*Z)
        assert t<F(pi,Z)
        value=sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(14))
        values.append((value*10**8)//1)
    values.append(-10**8)
    assert all(v>w for v,w in zip(values,values[1:]))
    return np.array(values,dtype=np.int32)

def angle(i,j):
    # cos^2 = (i/K)^2/(1+j/(16M))
    if i==K and not j:return (0,0)
    y=isqrt((Z*i)**2*16*M//(K*K*(16*M+j)))
    l=isqrt(Z*Z*(Z-y-1)//(Z+y+1))
    u=1+isqrt(Z*Z*(Z-y)//(Z+y))
    a,b=atan(l,u)
    return 2*a,2*b

@lru_cache(None)
def constants(j):
    L,U=angle(K,M)
    a,b=angle(K,j)
    return Z-ceil(Z*b,L),Z-Z*a//U,b,angle(K,j-1)[0]

@lru_cache(None)
def base(t):
    return (scale*pi*(16*M*Z+sum(constants(j)[0] for j in range(1,t+1))))//(64*M*Z*Z)

@lru_cache(None)
def cost(i,t):
    _,upper=angle(i,0)
    root=isqrt((Z*i)**2*(K*K-i*i)//K**4)
    val=(upper-root)*16*M*Z
    for j in range(1,t+1):
        _,hi,a,prev=constants(j)
        amount=hi*(angle(i,j)[1]+a)
        if i>=15*K//16:
            amount=min(amount,Z*(angle(i,j-1)[1]-prev))
        val+=amount
    return ceil(scale*val,64*M*Z*Z)

@lru_cache(None)
def endpoint(u,x,a,n):
    S=min(F(2),F(2*(u*u+x*x),K*K)-1)
    assert S>0
    w=F(a,K)
    if w*w>S/2:
        sq=2-S*(1-w*w)/(2-S)
    else:
        sq=1+(2-S)*max(F(377,1000)*w,w*w/S)
    if (u+x)**2<sq*K*K:return n
    z=F(u*u+x*x-sq*K*K,2*u*x)
    lo,hi=0,n//2+1
    table=cosines(n)
    while hi-lo>1:
        m=(lo+hi)//2
        if int(table[m])*z.denominator>=z.numerator*10**8:lo=m
        else:hi=m
    return lo

def audit():
    assert __debug__ and 7*377**2<=10**6
    f.base=base
    f.cost=cost
    f.endpoint=endpoint
    f.cosines=cosines
    with tempfile.TemporaryDirectory() as folder:
        path=folder+"/test.so"
        subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",
                        Path(__file__).with_name("audit.cpp"),"-o",path],check=True)
        f.initialize(path)
        for h in range(K//2,2897,16):
            u=min(h+16,2897)
            m=K//16
            boxes=[(i,min(K,i+m),j,j+4*m) for i in range(h,K,m) for j in range(0,K,4*m)]
            t=54 if h<2144 else 0
            assert f.solve(h,u,h,2896,t,boxes,0)
            print(h,u,t,"audited",f.threshold,flush=True)

if __name__=="__main__":
    audit()
