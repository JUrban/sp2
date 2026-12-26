"""Alternative checks for the D5 frame classification and vacancy counts."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb
from contacts import R, N, index, dot, neg, adj, diff


def span(C):
    """Saturate by negatives and differences that are roots."""
    old=set()
    todo=set(C)
    while todo:
        i=todo.pop()
        old.add(i)
        for j in old:
            if (h:=index.get(diff(R[i],R[j]))) is not None and h not in old:
                todo.add(h)
        if (h:=index[neg(R[i])]) not in old:
            todo.add(h)
    return old


def classification():
    I=set(range(N))
    supp=[frozenset(i for i,t in enumerate(x) if t) for x in R]
    for reverse in [False, True]:
        stats=Counter()
        for start in combinations(adj[0],5+reverse):
            S=span(start+((0,) if reverse else ()))
            if (0 in S)!=reverse:continue
            if len(S)==40:
                kind='full'
            elif len(S)==24 and len(set.union(*(set(supp[i]) for i in S)))==4:
                kind='D4'
            elif any(sum(supp[i].isdisjoint(supp[j]) for j in S)==12 for i in S):
                kind='D3+A1'
            else:
                # A signed star center with edges to the other four coordinates
                assert any({max(supp[i]-{k}) for i in S if R[i][k]==1}==I-{k}
                           for k in I)
                kind='clique'
            stats[kind]+=1
        print('Reverse in intersection', reverse, sorted(stats.items()))


def matching(H):
    occupied={}
    def augment(i,seen):
        for j in H[i]:
            if j in seen:continue
            seen.add(j)
            if j not in occupied or augment(occupied[j],seen):
                occupied[j]=i
                return True
        return False
    for i in H:augment(i,set())
    assert len(set(occupied.values()))==len(occupied)
    assert all(j in H[i] for j,i in occupied.items())
    return len(occupied)


def conflict(X):
    """The conflict columns are the scaled physical locations of q's labels."""
    cols={tuple(5*(a+b)-2*sum(v) for a,b in zip(X,v)) for v in R}
    def near(y):return 0<dot(y,y)<50
    forced={c for c in cols if near(c)}
    H={}
    for s in R:
        scaled=tuple(5*t for t in s)
        if (edges:={c for c in cols-forced if near(diff(scaled,c))}):
            H[s]=edges
    lower=len(forced)+matching(H)
    print('Conflict',X,'forced columns',len(forced),'cover bound',lower)
    if lower<=10:
        # Count rows entirely protected by removing any five columns.
        useful=set.union(*H.values())
        max_kept=max(sum(H[i]<=set(J) for i in H)
                     for J in combinations(useful,5-len(forced)))
        assert len(H)-max_kept>5
        print('Rows required with 5 column deletions',len(H)-max_kept)


def disagreements():
    possible=defaultdict(set)
    for i,x in enumerate(R):
        for k,t in enumerate(x):
            if t:continue
            B={j for j in adj[i] if R[j][k]}
            assert len(B)==4
            for triple in combinations(B,3):
                for pair in combinations(set(index.values())-set(triple),2):
                    possible[frozenset(triple+pair)].add(i)
    assert all(1<=len(E)<=3 for E in possible.values())
    counts=Counter(map(len,possible.values()))
    counts[0]=comb(40,5)-len(possible)
    print('Disagreements over all omission sets',sorted(counts.items()))
    assert all(len(adj[i])==12 for i in range(40))
    assert all(len(adj[i]&adj[j])==5 for i in range(40) for j in adj[i])


def holes():
    D={(0,)*N,(2,0,0,0,0),(-2,0,0,0,0)}|{x for x in R if x[0]}
    E={u+(0,) for u in product((0,1),repeat=4) if sum(u)%2==0}
    for V in [D,E]:
        # All neighbors fit into a coordinate box with half widths (3,2,2,2,2).
        counts=Counter()
        touched=[]
        for x in product(range(-3,4),*([range(-2,3)]*4)):
            if x in V or sum(x)%2:continue
            m=sum(diff(x,y) in index for y in V)
            if m:counts[m]+=1
            if V==E:
                h=diff(tuple(2*t for t in x),(1,1,1,1,0))
                assert dot(h,h)>=8
                if dot(h,h)==8:touched.append(x)
            else:
                for s in [3,-3]:
                    h=diff(tuple(4*t for t in x),(s,0,0,0,0))
                    assert dot(h,h)>=32
        assert max(counts)==(5 if V==D else 4)
        print('Deletion size',len(V),'multiplicities',sorted(counts.items()))
        if V==E:assert len(touched)==16


if __name__=='__main__':
    classification()
    conflict((1,1,0,0,0))
    conflict((1,-1,0,0,0))
    disagreements()
    holes()
