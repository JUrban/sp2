"""Independent tight-face, cut, incidence and propagation tests for E7 at 71."""
from itertools import combinations
from collections import Counter
from fractions import Fraction as F
import seven
from faces import Graph, orbit

B=71
seven.B=B


def hood(s,I):return set.union(set(),*(s.C[i] for i in I))


def component(s,Z):
    assert s.face({0,next(iter(s.A[0]))},14)==(47,16)
    for k in sorted(Z):
        faces={s.face(T,None) for T in Z[k]}
        for b,o in faces:
            assert b+33-k-o>B or (k==3 and (b,o) in {(56,16),(62,21)})
        print('Size',k,'shapes',len(Z[k]),'overlap table',sorted(faces),flush=True)
    for p in range(5):
        u=max(0,7-2*p)
        h=47*p+32*u
        links={7:9,5:5,3:2,1:0,0:0}[u]
        ordered=27*p*(p-1)+32*p*u+8*u*(u-1)+16*links
        q,r=divmod(h,B)
        lower=B*q*q+(2*q+1)*r
        assert lower>h+ordered
        print('Pairs',p,'singletons',u,'required',lower,'upper',h+ordered)
    gap=F(1,10**7)
    assert 4*16*gap<1
    print('Seven or more sites in singleton/pair components always excluded',flush=True)


def spectral(s):
    S=s.C[0]
    rounds=0
    while S!=s.I:
        H={j for j in s.I-S if len(s.A[j]&S)>=6}
        assert H
        S=S|H
        rounds+=1
    assert 16*40>5*126
    assert B+6+F((126-B-6)*6,126-39+6)<92
    print('Closed neighborhood spreading rounds, threshold 6',rounds)
    # The centered spectral estimate is certified by incidence.py.
    def ok(r,t,g):
        cap=B+2-33+g-t
        need=14*r+t+g*max(0,r-16)
        for z in range(cap+1):
            w=min(r,cap-z)
            h=4*(need-w)-z*r
            if h<=0 or h*h*60*32<=16*z*(60-z)*40*r*(32-r):return True
        return False
    residual=[]
    for r in range(33):
        for t in range(min(r,2)+1):
            for g in range(min(32-r,2)+1):
                if ok(r,t,g) and ok(32-r,g,t):residual.append((r,t,g))
    assert residual==[(16,0,0),(16,1,1)]
    assert all(320*(40+w)<(128+3*w)**2 for w in range(33))
    print('Resolved by joint Cauchy',residual,flush=True)


def slack(s,D,needs,F,cap):
    assert cap>=0
    return sum(sorted((len(s.A[j]&D) for j in F),reverse=True)[:cap])-sum(needs[i] for i in D)


def sieve(s,v,Z,j,G,marked):
    X=s.A[j]&Z
    initial=(s.C[j]-X)|hood(s,G)
    possible=sorted(s.I-s.C[j]-hood(s,X))
    def visit(V,tail,k):
        H=s.I-V-X
        needs={i:max(0,len(s.A[i]&Z)+len(s.A[i]&H)-v) for i in marked}
        if B+v<len(V) or slack(s,marked,needs,H,B+v-len(V))<0:return False
        cap=B+k-len(V)
        if cap>=0:
            K=marked.copy()
            while K and slack(s,K,needs,H,cap)>=0:
                i=min(K,key=lambda h:(slack(s,K-{h},needs,H,cap),h))
                K.remove(i)
            if not K:return True
        if k<v:
            for a,h in enumerate(tail):
                if visit(V|s.C[h],tail[a+1:],k+1):return True
        return False
    return visit(initial,possible,len(G))


def profile(s,v,Z,j,G,counts):
    rows=s.A[j]
    X=rows&Z
    possible=rows-G-X
    W=hood(s,Z)
    F=s.I-W-s.C[j]
    available=B+v-len(W|{j}|(rows-G))
    V=(s.C[j]-X)|hood(s,G)
    H=s.I-V-X
    spare=B+v-len(V)
    assert not (V&X) and available>=0
    if spare<0:return
    left={i:len(s.A[i]&(G|F))-v for i in possible}
    right={i:max(0,len(s.A[i]&Z)+len(s.A[i]&H)-v) for i in possible}
    A={i for i in possible if right[i]>spare}
    D={i for i in possible if left[i]>available}
    if v==6:
        assert available<=1
        for i in possible-D:
            E=s.A[i]&F
            if not any(len(hood(s,(E-set(Y))|(s.A[i]&G)))<=B+v
                       for Y in combinations(E,min(available,len(E)))):D.add(i)
    if A&D:return
    other={i for i in possible-A-D if left[i]>0}
    def search(A,D,Q):
        if slack(s,A,left,F,available)<0 or slack(s,D,right,H,spare)<0:return
        if not Q:
            counts['sieves']+=1
            if sieve(s,v,Z,j,G,D):yield A
            return
        a=max(Q,key=lambda i:left[i]+right[i])
        yield from search(A|{a},D,Q-{a})
        yield from search(A,D|{a},Q-{a})
    yield from search({i for i in A if left[i]>0},D,other)


def direct(s,v,family):
    count=Counter()
    for Z in family:
        W=hood(s,Z)
        survivors=[]
        for j in seven.classes(s,Z,s.I-Z):
            pool=s.A[j]-W
            for k in range(min(v,len(pool))+1):
                if len(W|s.C[j])-k>B+v:continue
                for G in combinations(pool,k):
                    count['tests']+=1
                    for L in profile(s,v,Z,j,set(G),count):
                        survivors.append((j,L))
        count['survivors']+=len(survivors)
        if survivors:
            gens=[p for p in s.ref if all(p[i]==i for i in Z)]
            possible={next(iter(y)) for j,L in survivors for y in orbit(frozenset({j}),gens)}
            for j,L in survivors:
                assert not L<=possible,(v,Z,j,L,possible)
    print('Direct',v,sorted(count.items()),flush=True)


if __name__=='__main__':
    s=Graph(7)
    seven.cuts(s,7)
    spectral(s)
    Z={k:seven.shapes(s,k) for k in (3,4,5,6)}
    component(s,Z)
    for k in (6,5,4,3):direct(s,k,Z[k])
