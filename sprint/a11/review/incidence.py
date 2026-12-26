"""Recompute the two incidence inequalities in a47/stars/strong.md."""
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
import sympy as sy
from faces import Graph


def prepare(n):
    s=Graph(n)
    d=s.d
    row=sorted(s.A[0])
    out=sorted(s.I-s.C[0])
    assert all(len(s.A[i]&s.A[0])==d//2-1 for i in row)
    cols=[s.A[j]&s.A[0] for j in out]
    assert sum(not C for C in cols)==1
    assert {next(iter(C)) for C in cols if len(C)==1}==set(row)
    assert sum(len(C)==1 for C in cols)==d
    main=[C for C in cols if len(C)>1]
    assert len(main)==(30 if n==6 else 60)
    assert {len(C) for C in main}==({6} if n==6 else {8})
    S=s.C[0]
    rounds=0
    while S!=s.I:
        H={j for j in s.I-S if len(s.A[j]&S)>=4}
        assert H
        S=S|H
        rounds+=1
    assert rounds==3
    return s,row,out,main


def cases(B,d,u):
    for k in range(d+1):
        l=d-k
        for g in range(min(k,u)+1):
            for h in range(4):
                if B==39 and h+g<4:max_out=1
                else:max_out=3
                for t in range(max(0,h-max_out),min(l,h)+1):
                    # The target counts after singleton removal at q.
                    a=(l-t)*(d//2-u)+t*(d//2)+g*max(l-d//2,0)
                    b=(k-g)*(d//2-3)+g*(d//2-1)+t*max(k-d//2,0)
                    yield (g,h,t,k),B+h+g-d-1,a,B+u+t-g-d-1,b


def six():
    s,row,out,C=prepare(6)
    assert min(len(s.C[i]|s.C[j]|s.C[0]) for i,j in combinations(out,2))==43
    # Enumerate row sets by Gray code, updating only incident columns.
    inc=[[b for b,T in enumerate(C) if i in T] for i in row]
    assert all(len(v)==9 for v in inc)
    profiles=defaultdict(set)
    deg=[0]*30
    for m in range(1<<20):
        g=m^(m>>1)
        if m:
            i=(m&-m).bit_length()-1
            step=1 if (g>>i)&1 else -1
            for b in inc[i]:deg[b]+=step
        profiles[g.bit_count()].add(tuple(sorted(deg)))
    assert sum(map(len,profiles.values()))==945
    assert all(sum(P)==9*k for k in profiles for P in profiles[k])
    print('E6 distinct profiles by marked row count',[len(profiles[k]) for k in range(21)])
    @lru_cache(None)
    def frontier(k,e,c):
        table=set()
        for P in profiles[k]:
            # P counts on the k marked rows. The remaining rows see 6-P.
            low=sorted([6-a for a in P]+[1]*(20-k))
            high=sorted(list(P)+[1]*k)
            table.add((sum(low[-e:]),sum(high[-c:])))
        return table
    for u in (3,2,1):
        count=0
        minima={}
        for (g,h,t,k),E,a,C1,b in cases(39,20,u):
            assert E>0 and C1>0
            if any(x>=a and y>=b for x,y in frontier(k,E,C1)):
                count+=1
                minima.setdefault((g,t),k)
        assert count=={3:190,2:21,1:0}[u]
        print('E6 weak cap',u,'survivors',count,'minimal k',sorted(minima.items()))


def seven():
    s,row,out,C=prepare(7)
    M=sy.Matrix([[int(i in T) for T in C] for i in row])
    P=M*M.T
    assert P*sy.ones(32,1)==120*sy.ones(32,1)
    Q=P-sy.Rational(120,32)*sy.ones(32,32)
    I=sy.eye(32)
    assert Q*(Q-8*I)*(Q-40*I)==sy.zeros(32,32)
    def succeeds(r,n,a):
        # Add z main columns and take as many useful singletons as possible.
        for z in range(n+1):
            w=min(n-z,r)
            gap=4*(a-w)-z*r
            if gap<=0 or 60*32*gap**2<=16*z*(60-z)*40*r*(32-r):
                return True
        return False
    count=0
    for (_,_,_,k),E,a,C1,b in cases(64,32,3):
        assert not (succeeds(32-k,E,a) and succeeds(k,C1,b))
        count+=1
    assert count==1220
    print('E7 centered eigenvalues within {0,8,40}. Cases excluded',count)


if __name__=='__main__':
    six()
    seven()
