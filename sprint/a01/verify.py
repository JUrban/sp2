"""Directed angular and cap rounding with a finite integer path bound."""
import ctypes
from functools import lru_cache
import multiprocessing as mp
from pathlib import Path
import subprocess
import tempfile

from flint import fmpq as Q, arb, ctx
import numpy as np

ctx.prec = 100
pi = arb.pi()
scale = 10**6
B, N = 320, 1000
levels = [0, 6, 14, 24, 38, 50, 62, 74, 100]

def lower(x):
    return int(x.lower().floor().unique_fmpz())

def upper(x):
    return int(x.upper().ceil().unique_fmpz())

@lru_cache(None)
def cost(i):
    x=arb(Q(i,B))
    return upper(scale*(x.acos()-x*(1-x*x).sqrt())/4)

def angle(x,y,d):
    if (x+y)**2<d:
        return N
    if (x+y)**2==d:
        return N//2
    z=(x*x+y*y-d)/(2*x*y)
    assert -1<z<1
    return lower(N*arb(z).acos()/(2*pi))

@lru_cache(None)
def gap(i,j,t):
    x,y=Q(i,B),Q(j,B)
    d=max(min(1,Q(5,2)-x*x-y*y),2-Q(t*t,10000))
    return angle(x,y,d)

def classes(h):
    u=Q(h+1,B)
    for i in range(h+1,B+1):
        x=Q(i,B)
        S=min(Q(2),2*u*u+2*x*x-1)
        assert 0<S<=2
        e=angle(u,x,2-S/2)
        if e<=N//2:
            yield i,200,e
        for a,b in zip(levels,levels[1:]):
            t=Q(a,100)
            m=max(Q(377,1000)*t,t*t/S)
            if m>Q(1,2) or t>S:
                break
            e=angle(u,x,1+(2-S)*m)
            if e<=N//2:
                yield i,b,e

def solve(h):
    sites=list(classes(h))
    n=len(sites)
    assert (N+1)*n<2**31
    val=np.array([cost(i-1) for i,a,e in sites],dtype=np.int32)
    ends=np.array([e for i,a,e in sites],dtype=np.int32)
    marked=np.array([2*(Q(i*i,B*B)+Q(a*a,10000))<1 for i,a,e in sites],dtype=np.int32)
    steps=np.empty((n,n),dtype=np.int32)
    for k,(i,a,_) in enumerate(sites):
        for l,(j,b,_) in enumerate(sites[:k+1]):
            t=a+b if 2*j*j<=B*B else 200
            steps[k,l]=steps[l,k]=gap(i,j,t)
    assert max(val)*N<2**31-1 and min(val)>0 and min(ends)>0 and steps.min()>0
    return (lower(scale*pi/4)-cost(h)-run(n,N,val,ends,steps,marked),h)

def initialize(path):
    global run
    run=ctypes.CDLL(path).bound
    run.restype=ctypes.c_int64
    run.argtypes=[ctypes.c_int]*2+[np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")]*4

if __name__=="__main__":
    assert __debug__ and Q(377,1000)**2*7<=1
    with tempfile.TemporaryDirectory() as folder:
        path=folder+"/path.so"
        subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",
                        Path(__file__).with_name("path.cpp"),"-o",path],check=True)
        with mp.get_context("fork").Pool(5,initializer=initialize,initargs=(path,)) as pool:
            cases=list(pool.imap(solve,range(B//2,1+max(i for i in range(B) if 2*i*i<B*B))))
        print(cases)
        print(min(cases))
        assert min(cases)==(464682,160)
