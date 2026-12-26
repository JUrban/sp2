"""Recheck D5 non-small triple boundary cuts via direct closed-neighborhood matchings."""
from itertools import combinations, permutations,product
from shells import R,U,N,J

idx={x:i for i,x in enumerate(R)}
def hood(S):
    return set.union(*(N[v] for v in S))

def small(S):
    return len(S)==3 and len(hood(S))==21

def stabilizer():
    for perm in permutations(range(5)):
        for signs in product([-1,1],repeat=5):
            def image(x):
                return tuple(x[t]*s for t,s in zip(perm,signs))
            if image(R[0])==R[0]:
                yield [idx[image(x)] for x in R]

def bound(F,Z):
    C=U-hood(Z)
    W=hood(F)
    match={}
    def augment(i,seen):
        for j in N[i]-W-seen:
            seen.add(j)
            if j not in match or augment(match[j],seen):
                match[j]=i
                return True
        return False
    for i in C:
        augment(i,set())
    assert len(set(match.values()))==len(match)
    assert all(i in C and j not in W and j in N[i] for j,i in match.items())
    return len(W)+len(match)-len(C)

def check():
    group=list(stabilizer())
    assert len(group)==96
    assert all(len(N[i])==13 for i in U)
    assert all(len(N[i]&N[j])==7 for i in U for j in N[i]-{i})
    assert all(not small(S) or
               (all(i in N[j] for i,j in combinations(S,2)) and
                not set.intersection(*(N[i]-{i} for i in S))) for S in combinations(U,3))
    assert all(any(not small(T) for T in combinations(S,3)) for S in combinations(U,4))
    minimum=40
    total=0
    cases=set()
    for i,j in combinations(U-{0},2):
        F={0,i,j}
        if small(F) or (i,j) in cases:continue
        cases.update(tuple(sorted((g[i],g[j]))) for g in group)
        for Z in combinations(U-hood(F),3):
            if small(Z):continue
            val=bound(F,Z)
            assert val>=20
            minimum=min(minimum,val)
            total+=1
    print("Non-small triple pairs tested",total,"minimum boundary certificate",minimum)

    def forces(i,M):
        X=(N[i]-{i})&M
        if len(X)!=2:return len(X)>2
        q=R[i]
        return not small([idx[tuple(-x for x in q)]]+
                         [idx[tuple(a-b for a,b in zip(R[j],q))] for j in X])

    def spread(M):
        while True:
            add={i for i in U-M if forces(i,M)}
            if not add:return M
            M=M|add
    for j in J:
        S=spread({0,j})
        assert len(S)==8 and all(spread(S|{i})==U for i in U-S)
    print("All 12 starting edges force 8 then 40")
if __name__=="__main__":
    assert __debug__
    check()
