"""Finite shell checks for a triangle of regular sites."""
from itertools import combinations
from collections import Counter
import sympy as s
from geometry.check_cells import orbit


def matching(C,outside,closed):
    links={i:sorted(closed[i]&outside) for i in C}
    owner={i:i for i in C&outside}
    def augment(i,seen):
        for j in links[i]:
            if j in seen:continue
            seen.add(j)
            if j not in owner or augment(owner[j],seen):
                owner[j]=i
                return True
        return False
    for i in C-outside:augment(i,set())
    assert len(set(owner.values()))==len(owner)
    assert all(j in outside and i in C and j in closed[i] for j,i in owner.items())
    return len(owner)


def check(n,edges,N,d,B,m):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    assert len(R)==N
    U=set(range(N))
    index={r:i for i,r in enumerate(R)}
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    assert all(t.is_Integer for c in coeff for t in c)
    coeff=[tuple(map(int,c)) for c in coeff]
    pair=[[int(sum(a*b for a,b in zip(x,y))) for x in R] for y in coeff]
    adj=[{j for j in U if pair[i][j]==1} for i in U]
    assert all(len(S)==d for S in adj)
    closed=[{i}|adj[i] for i in range(N)]
    def neighborhood(S):return set().union(*(closed[i] for i in S))
    reflections=[[index[tuple(b-pair[i][j]*a for a,b in zip(R[i],R[j]))]
                  for j in range(N)] for i in range(N)]
    for g in reflections:
        assert set(g)==U and all({g[j] for j in adj[i]}==adj[g[i]] for i in U)

    # When a marked site p and m other marked sites adjacent to p
    # are contacts of the target q, test the forced labels at q.
    base={5:25,6:45,7:66}[n]
    added={5:26,6:47,7:70}[n]
    for T in combinations(adj[0],m):
        S={0,*T}
        W=neighborhood(S)
        assert len(W)>=base
        if n!=7:
            assert all(len(W|closed[i])>=added for i in U-S)

    def spreads(S):
        while S!=U:
            more={i for i in U-S if len(adj[i]&S)>=m}
            if not more:return False
            S|=more
        return True
    assert all(spreads({0,i}|(adj[0]&adj[i])) for i in adj[0])
    assert all(spreads(closed[0]-set(T)) for T in combinations(adj[0],2))

    # Additional checks for propagation at a defect.
    matrix=s.Matrix(N,N,lambda i,j:int(j in adj[i]))
    spec=matrix.eigenvals()
    assert min(spec)==-4
    if n==5:
        assert all(len(neighborhood({0,*T}))>=25 for T in combinations(U-{0},3))
        for T in combinations(adj[0],7):
            assert any(len(neighborhood({0,*V}))>=28 for V in combinations(T,3))
    else:
        assert spec[d]==1 and max(set(spec)-{d})==d//2
        assert d*(N-B)>2*N*(m+1)

    # Three-star motif. The indicated roots give the equilateral triangle
    # after adjoining zero. Check all remaining degrees exactly.
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    seed={(0,)*n,R[0],R[min(adj[0])]}
    others={add(x,y) for x in seed for y in R}-seed
    high=max(sum(add(x,y) in others for y in R) for x in others)
    assert high=={5:20,6:34,7:56}[n] and high+3<N
    print(n,"motif sites",len(seed)+len(others),"maximum defect degree",high,flush=True)

    def reps(T,S):
        gens=[g for g in reflections if all(g[i]==i for i in S)]
        left=set(T)
        while left:
            x=min(left)
            yield x
            left.remove(x)
            work=[x]
            while work:
                u=work.pop()
                for g in gens:
                    if g[u] in left:
                        left.remove(g[u])
                        work.append(g[u])
    tests=Counter()
    def check_cut(F,Z):
        forced=set().union(*(closed[i] for i in F))
        allowed=U-set().union(*(closed[i] for i in Z))
        assert F<=allowed
        dest=U-forced
        tests[len(Z)]+=1
        if len(allowed)+B+1<=len(forced)+len(allowed&dest):return
        if len(forced)+matching(allowed,dest,closed)-len(allowed)>B:return
        assert len(Z)<3,(n,F,Z,len(forced),len(allowed))
        for z in reps(dest-Z,F|Z):
            check_cut(F,Z|{z})
    for j in reps(U-{0},{0}):
        for k in reps(U-{0,j},{0,j}):
            check_cut({0,j,k},set())
    print(n,"cuts",sorted(tests.items()),flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,12,17,3)
    check(6,e6,72,20,33,4)
    check(7,e6+[(6,7)],126,32,55,3)
