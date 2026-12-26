"""Recheck the small shell separators by matching across the two frontiers."""
from collections import Counter
from itertools import combinations
from faces import Graph, orbit


def witnesses(s,allowed,B,pinned=False):
    # Grow all triples/quadruples with boundary > B and the remaining
    # five-sets. Stop at any proper subset already providing a witness.
    def grow(F,I,W):
        if len(F)>=3 and (len(W)>len(F)+B or len(F)==5):
            yield F
        else:
            for j in I:
                H=F|{j}
                if len(H)>=4 and any(len(set.union(*(s.C[k] for k in H-{i})))>=B+len(H)
                                    for i in F):
                    continue
                yield from grow(H,{i for i in I if i>j},W|s.C[j])
    assert not pinned or 0 in allowed
    base=frozenset({0}) if pinned else frozenset()
    return grow(base,allowed-base,s.C[0] if pinned else set())


def reduce_witnesses(s,starts,fixed):
    gens=[p for p in s.ref if all(p[i]==i for i in fixed)]
    todo=set(starts)
    while todo:
        T=todo.pop()
        todo-=orbit(T,gens)
        yield T


def direct(s,X,Y,need):
    """Produce need disjoint edges from X to Y. Ignore the rest of the graph."""
    if need<=0:return True
    pairs={}
    def add(i,used):
        for j in s.A[i]&Y:
            if j in used:continue
            used.add(j)
            if j not in pairs or add(pairs[j],used):
                pairs[j]=i
                return True
        return False
    for i in X:
        if add(i,set()) and len(pairs)>=need:
            assert len(set(pairs.values()))==need
            assert X.isdisjoint(Y)
            assert all(i in X and j in Y and i in s.A[j] for j,i in pairs.items())
            return True
    return False


def flow(s,X,Y,D,need):
    """Independent integral flow fallback on rare instances."""
    import networkx as nx
    G=nx.DiGraph()
    for i in X|Y|D:
        G.add_edge(2*i,2*i+1,capacity=1)
    for i in X:G.add_edge(-1,2*i,capacity=1)
    for j in Y:G.add_edge(2*j+1,-2,capacity=1)
    for i in X|D:
        for j in (Y|D)&s.A[i]:G.add_edge(2*i+1,2*j,capacity=1)
    return nx.maximum_flow_value(G,-1,-2)>=need


def verify(n,B):
    s=Graph(n)
    counts=Counter()
    for tail in combinations(range(1,len(s.I)),3):
        F=frozenset((0,)+tail)
        W=set.union(*(s.C[i] for i in F))
        if len(W)>B+4:continue
        counts[len(W)]+=1
        if n==6:
            assert len(W) in (41,43)
            assert min(len(s.C[j]-W) for j in s.I-F)>=45-len(W)
        else:
            assert len(W)==66
            assert sum(len(s.A[j]-W)<7 for j in s.I-F)<=4
            assert sum(len(s.C[j]-W)<=5 for j in s.I-F)<=1
    print(n,'quadruples by size',sorted(counts.items()),flush=True)
    total=Counter()
    first=Counter()
    for F in reduce_witnesses(s,witnesses(s,s.I,B,True),{0}):
        first[len(F)]+=1
        W=set.union(*(s.C[i] for i in F))
        for H in reduce_witnesses(s,witnesses(s,s.I-W,B),F):
            V=set.union(*(s.C[i] for i in H))
            assert not (F&V) and not (H&W)
            X=W-V-F
            Y=V-W-H
            need=B+1-len(V&W)
            if direct(s,X,Y,need):total['short']+=1
            else:
                assert flow(s,X,Y,s.I-W-V,need)
                total['flow']+=1
    print(n,'first',sorted(first.items()),'certificates',sorted(total.items()),flush=True)


if __name__=='__main__':
    verify(6,39)
    verify(7,64)
