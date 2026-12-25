"""Directed angular and cap bounds, followed by an integer max-sum recurrence."""
from flint import fmpq as Q, arb, ctx
import numpy as np
from pathlib import Path
import subprocess, tempfile, ctypes
from functools import lru_cache

S=10**9
ctx.prec=130
pi=arb.pi()
def lower(x):
    return int(x.lower().floor().unique_fmpz())
def upper(x):
    return int(x.upper().ceil().unique_fmpz())

@lru_cache(None)
def cap(x,s):
    assert 0<=x<=s
    if x==s:return 0
    z=arb(x/s)
    return upper(S*arb(s*s/4)*(z.acos()-z*(1-z*z).sqrt()))

def gap(x,y,N):
    assert 0<x<1 and 0<y<1
    t=x*x+y*y
    if x+y<=1:return N//2
    z=(t-min(1,2-t))/(2*x*y)
    assert -1<z<1
    return lower(N*arb(z).acos()/(2*pi))

def certificate(k,coslo,h,u,R,eta):
    # Check the sufficient marking test over this entire bearing/radius box.
    scale=10**10
    eps=Q(max(0,*(upper(scale*(arb(R*R+a*a-1)-2*a*R*coslo))
                  for a in (h,u))),scale)
    if 8*eps>=1:return 0
    A=(arb(2-R*R).sqrt()-eta)**2
    return int(A>2-(1+arb(1-8*eps).sqrt())/2-eps)

def marks(h,u,radii,N):
    assert 0<h<u<=Q(1,5) and min(radii)>u
    eta=(arb(Q(3,4))-arb(Q(9,16)-4*u*u).sqrt())/2
    flags=np.zeros((N,len(radii)),dtype=np.int64)
    for k in range(N//2+1):
        coslo=(2*pi*min(k+1,N//2)/N).cos()
        flags[k]=[certificate(k,coslo,h,u,R,eta) for R in radii]
        if k>0:flags[N-k]=flags[k]
    return flags

def estimate(h,u,s,n,N,marked=None):
    assert 0<=h<u<s<1
    start=max(h,1-u)
    base=lower(pi*arb(s*s/4)*S)-cap(h,s)
    if start>=s:return base
    edges=[start+(s-start)*i/n for i in range(n+1)]
    costs=np.array([cap(x,s) for x in edges[:-1]],dtype=np.int64)
    ends=np.array([gap(u,x,N) for x in edges[1:]],dtype=np.int64)
    deltas=np.zeros((n,n),dtype=np.int64)
    for i,x in enumerate(edges[1:]):
        for j,y in enumerate(edges[1:i+2]):
            deltas[i,j]=deltas[j,i]=gap(x,y,N)
    assert ends.min()>=1 and deltas.min()>=1 and int(costs.max())<=S and N*S<2**62
    if marked is not None:
        K=lower(N*arb(Q(1,4)).acos()/(2*pi))
        assert N%2==0 and 0<K<N and N*n*(K+1)<2**30
        flags=marks(h,u,edges[1:],N)
        return base-marked(N,n,K,costs,ends,deltas,flags)
    # dp[k,i] is a prefix maximum for endings in radius class i at bin <= k.
    # An empty prefix has cost zero. For negative bins the last row is a zero sentinel.
    dp=np.zeros((N+2,n),dtype=np.int64)
    j=np.arange(n)
    for k in range(1,N):
        old=dp[np.maximum(-1,k-deltas),j].max(axis=1)
        dp[k]=np.maximum(dp[k-1],np.where(ends<=min(k,N-k),costs+old,0))
    return base-int(dp[N-1].max())

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    # Truncate a pair of distance <= H around its midpoint.
    H,s,v=Q(1,20),Q(1033,1000),Q(99812,100000)
    assert v*v*(1-H*H/2)<=(1-H*H)**2
    a,b=1-H/2,s+Q(1,1000)
    assert b-H*H/(4*b)>s and a*a<=1-3*H*H/4
    chord=arb(4*b*b)*(2*pi/13).sin()**2
    assert arb((b-a)**2)+chord<1 and arb(3*(b-a)**2)+2*chord<2
    pair=lower(pi*arb(s*s/4)*S)-12*cap(v,s)
    print('paired area',pair,flush=True)
    assert pair>800600000 and pi*9/64>arb(Q(4003,10000))
    with tempfile.TemporaryDirectory() as folder:
        lib=Path(folder)/"program.so"
        subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",
                        Path(__file__).with_name("marked.cpp"),"-o",lib],check=True)
        marked=ctypes.CDLL(str(lib)).marked_bound
        marked.restype=ctypes.c_int64
        marked.argtypes=[ctypes.c_int]*3+[np.ctypeslib.ndpointer(np.int64,flags="C_CONTIGUOUS")]*4
        for a,b,steps,s,n,N,use_mark in [
                (100,130,2000,992,44,480,True),
                (65,100,1000,988,36,400,True),
                (50,100,500,978,34,360,True),
                (40,150,200,970,44,720,False)]:
            cases=[]
            for i in range(a,b):
                h,u=Q(i,steps),Q(i+1,steps)
                cases.append((estimate(h,u,Q(s,1000),n,N,marked if use_mark else None),i))
            print('nearest',a,b,steps,s,n,N,'worst',min(cases),flush=True)
            assert min(cases)[0] >= 400300000

if __name__=='__main__':main()
