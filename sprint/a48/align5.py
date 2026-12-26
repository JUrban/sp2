"""Finite D5 frame checks with five arbitrary omissions. Requires pplpy."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from functools import lru_cache

import ppl

from propagate import R, A, U, dot, small

idx = {x:i for i,x in enumerate(R)}


def sq(x):
    return dot(x,x)


def representatives():
    group = []
    for order in permutations(range(5)):
        for signs in product([-1,1],repeat=5):
            def image(x):
                return idx[tuple(x[i]*s for i,s in zip(order,signs))]
            if image(R[0]) == 0:
                group.append([image(x) for x in R])
    assert len(group) == 96
    seen = set()
    for k in range(1,6):
        for Y in combinations(U-{0},k-1):
            D = frozenset({0,*Y})
            if D in seen:
                continue
            seen.update(frozenset(g[i] for i in D) for g in group)
            yield D


@lru_cache(None)
def cut(D):
    p = ppl.C_Polyhedron(5,'universe')
    for j,r in enumerate(R):
        x = sum(c*ppl.Variable(i) for i,c in enumerate(r))
        p.add_constraint(x>=1 if j in D else x<=1)
    if p.is_empty():
        return set()
    V = []
    for g in p.minimized_generators():
        assert g.is_point()
        V.append(tuple(Fraction(int(u),int(g.divisor())) for u in g.coefficients()))
    assert V
    if any(all(dot(R[i],v)<=1 for v in V) for i in D):
        return set()
    if all(sq(v)<=2 for v in V):
        if not any(sq(v)==2 and v not in idx and all(dot(R[i],v)>1 for i in D)
                   for v in V):
            return set()
    W = {v for v in V if sq(v)>=2}
    for x,y in product(V,repeat=2):
        a,b = sq(x)-2,sq(y)-2
        if a<0<b:
            W.add(tuple((b*i-a*j)/(b-a) for i,j in zip(x,y)))
    return W


def eligible(D):
    if len(D) == 3:
        return small(D)
    edges = sum(i in A[j] for i,j in combinations(D,2))
    if len(D) == 4:
        return edges>=5
    return len(D)==5 and edges>=8


def contacts(reps):
    assert not cut(frozenset())
    counts = Counter()
    for D in reps:
        if cut(D):
            assert eligible(D)
            counts[len(D)] += 1
    print("Nonempty contact cuts by size",sorted(counts.items()))
    triples = 0

    @lru_cache(None)
    def incompatible(D,E):
        for x,y in product(cut(D),cut(E)):
            t = dot(x,y)
            if t<1 or (t==1 and x not in idx and y not in idx):
                return False
        return True

    for M in reps:
        if len(M)!=5:
            continue
        options = [D for k in (3,4,5) for sub in combinations(M,k)
                   if eligible(D:=frozenset(sub)) and cut(D)]
        assert all(incompatible(D,D) for D in options)
        for t in combinations(options,3):
            if any(incompatible(D,E) for D,E in combinations(t,2)):
                continue
            triples += 1
            assert set.union(*(set(D) for D in t)) == M
            assert not set.intersection(*(A[i] for i in M))
            for F in options:
                if F not in t:
                    assert any(incompatible(D,F) for D in t)
    print("Surviving extra triples",triples)


def classification():
    ref = [[idx[tuple(b-dot(R[i],R[j])*a for a,b in zip(R[i],R[j]))]
            for i in U] for j in U]

    def closure(T):
        C = set(T)
        while True:
            new = {ref[i][j] for i in C for j in C}-C
            if not new:
                return C
            C |= new

    def support(i):
        return {j for j,t in enumerate(R[i]) if t}

    def classify(C):
        if C == U:
            return 'full'
        for j in range(5):
            if all(j in support(i) or i in C for i in U):
                return 'D4'
        for J in combinations(range(5),3):
            if (all(i in C for i in U if support(i)<=set(J)) and
                    any(support(i).isdisjoint(J) for i in C)):
                return 'D3+A1'
        assert any(all(i in A[j] for i,j in combinations(X,2))
                   for X in combinations(C,4))
        return 'clique'

    for reverse in (False,True):
        counts = Counter()
        for T in combinations(A[0],5 if not reverse else 6):
            C = closure({*T,0} if reverse else T)
            if not reverse and 0 in C:
                continue
            counts[classify(C)] += 1
        print("Reverse in intersection",reverse,sorted(counts.items()))


def clique_conflicts():
    P = [tuple(5*a for a in v) for v in R]
    Q = [tuple(5*a-2*sum(v) for a in v) for v in R]
    for r in ((5,5,0,0,0),(5,-5,0,0,0)):
        conflict = {i:{j for j,t in enumerate(Q)
                       if 0<sq(tuple(a-b-c for a,b,c in zip(s,r,t)))<50}
                    for i,s in enumerate(P)}
        forced = {j for j,t in enumerate(Q)
                  if 0<sq(tuple(a+b for a,b in zip(r,t)))<50}

        def verify(rows,budget,removed):
            if budget<0 or len(removed)>5:
                return 1
            assert rows
            i = max(rows,key=lambda x:len(conflict[x]-removed))
            assert conflict[i]-removed
            return (verify(rows-{i},budget-1,removed)
                    +verify(rows-{i},budget,removed|conflict[i]))

        print("A4 conflict leaves for",r,verify(U,5,forced))


def possible_disagreements(reps):
    maxima = Counter()
    for M in reps:
        if len(M)!=5:
            continue
        bad = set()
        for j in range(5):
            E = {i for i in M if R[i][j]}
            if len(E)>=3:
                bad.update(i for i in U if not R[i][j] and len(A[i]&E)>=3)
        assert len(bad)<=3
        maxima[len(bad)] += 1
    print("Numbers of possible disagreements",sorted(maxima.items()))
    assert all(len(A[0]&A[i])==5 for i in A[0])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reps = list(representatives())
    print("Marked sets by size",sorted(Counter(map(len,reps)).items()))
    contacts(reps)
    classification()
    clique_conflicts()
    possible_disagreements(reps)
