"""Directed angular and cap bounds, followed by an integer max-sum recurrence."""
from flint import fmpq as Q, arb, ctx
import numpy as np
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

def estimate(h,u,s,n=44,N=720):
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
    # A double site has 12 or fewer external neighbors in this annulus.
    s=Q(26,25)
    assert arb(2*s)*(2*pi/13).sin()<1
    assert arb(3*(s-1)**2)+arb(8*s*s)*(2*pi/13).sin()**2<2
    double=lower(pi*arb(s*s/4)*S)-12*cap(Q(1),s)
    print('double site',double,flush=True)
    assert double>2*S*2//5 and pi*9/64>arb(Q(2,5))
    for a,b,steps in [(0,40,1000),(10,50,250),(40,150,200)]:
        cases=[]
        for i in range(a,b):
            h,u=Q(i,steps),Q(i+1,steps)
            s=Q(97,100) if steps==200 else 1-u/5
            cases.append((estimate(h,u,s,44 if steps==200 else 50),i))
        assert min(cases)[0] >= (400000000 if steps==200 else 392000000)
        print('nearest',a,b,steps,'worst',min(cases),flush=True)

if __name__=='__main__':main()
