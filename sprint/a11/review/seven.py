"""Recompute the degree-69 E7 graph and overlap tests in simple coordinates."""
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from faces import Graph, orbit

B=69


def classes(s,fix,labels):
    gens=[p for p in s.ref if all(p[i]==i for i in fix)]
    queue=set(labels)
    while queue:
        j=min(queue)
        cl={next(iter(T)) for T in orbit(frozenset({j}),gens)}
        assert cl<=queue
        queue-=cl
        yield j


def cuts(s,m=6,degree=None):
    cap=B if degree is None else degree
    # For a proposed smaller side, bound possible future increases to
    # the closed neighborhood using the largest-cost remaining vertex.
    tested=Counter()
    def visit(T,W,I):
        n=len(T)
        assert n<m or len(W)>cap+n
        increase={i:len(s.C[i]-W) for i in I}
        # If even the largest possible new side size cannot accommodate
        # a cost, eliminate that option and recompute.
        while True:
            room=cap+min((len(s.I)-cap)//2,n+len(I))-len(W)
            keep={i for i in I if increase[i]<=room}
            if len(keep)==len(I):break
            I=keep
        if n+len(I)<m or room<0:return
        tested[n]+=1
        for j in classes(s,T,I):
            J={i for i in I if increase[i]<=increase[j]}-{j}
            visit(T|{j},W|s.C[j],J)
    visit({0},s.C[0],s.I-{0})
    print('Cut states after repeated pruning',sorted(tested.items()),flush=True)


def shapes(s,k):
    pool=[frozenset({0})]
    for _ in range(k-1):
        nextsets=set()
        for T in pool:
            W=set.union(*(s.C[i] for i in T))
            for j in classes(s,T,s.I-T):
                if len(W|s.C[j])<=B+k:nextsets.add(T|{j})
        pool=list(s.representatives(nextsets))
    return pool


def components(s,Z):
    T={0,next(iter(s.A[0]))}
    assert s.face(T,14)==(47,16)
    for k in sorted(Z):
        faces={s.face(T,None) for T in Z[k]}
        assert all(b+33-k-o>B for b,o in faces)
        print('Size',k,'shapes',len(Z[k]),'overlap table',sorted(faces),flush=True)
    # Restrict to exactly ten sites if at least ten are available.
    for p in range(6):
        u=10-2*p
        h=47*p+32*u
        ordered=27*p*(p-1)+32*p*u+8*u*(u-1)+16*(u*u//4)
        assert h*h>B*(h+ordered)
    print('Ten sites in singleton/pair components always excluded',flush=True)


def profile(s,v,Z,j,G):
    rows=s.A[j]
    X=rows&Z
    possible=rows-G-X
    W=set.union(*(s.C[i] for i in Z))
    F=s.I-W-s.C[j]
    available=B+v-len(W|{j}|(rows-G))
    V=(s.C[j]-X)|set.union(set(),*(s.C[i] for i in G))
    H=s.I-V-X
    spare=B+v-len(V)
    assert not (V&X) and available>=0
    if spare<0:return
    # On a row in the first class one must exclude at least left[i]
    # labels of F. On the second one needs to include right[i] of H.
    left={i:len(s.A[i]&(G|F))-v for i in possible}
    right={i:len(s.A[i]&(X|H))-v for i in possible}
    def excess(L,need,cols,limit):
        return sum(need[i] for i in L)>sum(
              sorted((len(s.A[j]&L) for j in cols),reverse=True)[:limit])
    A={i for i in possible if right[i]>spare}
    D={i for i in possible if left[i]>available}
    if A&D:return
    other={i for i in possible-A-D if min(left[i],right[i])>0}
    def search(A,D,Q):
        if excess(A,left,F,available) or excess(D,right,H,spare):return
        assert Q
        a=max(Q,key=lambda i:left[i]+right[i])
        search(A|{a},D,Q-{a})
        search(A,D|{a},Q-{a})
    # Remove rows whose constraint is vacuous.
    search({i for i in A if left[i]>0},{i for i in D if right[i]>0},other)


def direct(s,v,family):
    count=0
    for Z in family:
        W=set.union(*(s.C[i] for i in Z))
        for j in classes(s,Z,s.I-Z):
            pool=s.A[j]-W
            for k in range(min(v,len(pool))+1):
                if len(W|s.C[j])-k>B+v:continue
                for G in combinations(pool,k):
                    profile(s,v,Z,j,set(G))
                    count+=1
    print('Direct',v,'tests',count,flush=True)
    assert count=={3:7165,4:2899,5:640}[v]


def spectral():
    # Incidence.py verifies the centered spectral estimate.
    def ok(r,t,g):
        cap=B+2-33+g-t
        need=14*r+t+g*max(0,r-16)
        for z in range(cap+1):
            w=min(r,cap-z)
            h=4*(need-w)-z*r
            if h<=0 or h*h*60*32<=16*z*(60-z)*40*r*(32-r):return True
        return False
    count=0
    for r in range(33):
        for t in range(min(r,2)+1):
            for g in range(min(32-r,2)+1):
                assert not (ok(r,t,g) and ok(32-r,g,t))
                count+=1
    assert count==279
    assert 16*32>4*126
    assert B+9+F((126-B-9)*9,126-31+9)<92
    print('Final spectral cases',count,flush=True)


if __name__=='__main__':
    s=Graph(7)
    cuts(s)
    spectral()
    Z={k:shapes(s,k) for k in (3,4,5)}
    components(s,Z)
    for k in (5,4,3):direct(s,k,Z[k])
