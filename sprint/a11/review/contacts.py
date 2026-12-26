"""Independent D5 contact and disagreement checks. Standard library only."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd,lcm

if not __debug__: raise RuntimeError("Run with assertions enabled")
N=5
R=tuple(x for x in product((1,0,-1),repeat=N) if x.count(0)==N-2)
assert len(R)==40
index={x:i for i,x in enumerate(R)}
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def unit(i):return tuple(int(i==j) for j in range(N))
def diff(x,y):return tuple(a-b for a,b in zip(x,y))
def vec(x):return tuple(x)
def neg(x):return tuple(-a for a in x)
adj=[{i for i,x in enumerate(R) if dot(x,y)==1} for y in R]

# Enumerate the vertices of bounded rational polyhedra in R^5 without PPL.
def solve(M):
    rows=[list(r)+[b] for r,b in M]
    for i in range(N):
        if not rows[i][i]:
            try:j=next(j for j in range(i+1,N) if rows[j][i])
            except StopIteration:return None
            rows[i],rows[j]=rows[j],rows[i]
        for j in range(N):
            if j==i or not rows[j][i]:continue
            u,v=rows[i][i],rows[j][i]
            rows[j]=[u*a-v*b for a,b in zip(rows[j],rows[i])]
            m=gcd(*rows[j])
            if m:rows[j]=[a//m for a in rows[j]]
    return tuple(Fraction(r[-1],r[i]) for i,r in enumerate(rows))


def chamber_sets(k=5):
    # For sorted nonnegative x, the positive roots have nonnegative prefix sums.
    # Their pairing order agrees with componentwise order of those sums.
    prefix=[tuple(sum(r[:i]) for i in range(1,N+1)) for r in R]
    pos={i for i,c in enumerate(prefix) if min(c)>=0}
    assert len(pos)==20
    above={i:{j for j in pos if i!=j and min(diff(prefix[j],prefix[i]))>=0}
           for i in pos}
    order=[(diff(unit(i+1),unit(i)),0) for i in range(N)]
    # Box [-2,2]^5 cannot exclude a norm-squared-two candidate.
    box=[(unit(0),2)]
    seen=set()
    def descend(D):
        if D in seen:return
        seen.add(D)
        F={i for i in pos-D if above[i]<=D}
        low={i for i in D if not any(i in above[j] for j in D)}
        H=order+box+[(R[i],1) for i in F]+[(neg(R[i]),-1) for i in low]
        V={x for M in combinations(H,N) if (x:=solve(M)) is not None
           and all(dot(x,r)<=b for r,b in H)}
        # The lower inequalities on D must each be strict somewhere.
        if V and all(any(dot(R[i],v)>1 for v in V) for i in D):
            sq={x:dot(x,x) for x in V}
            assert all(a<=25 and (a==2 or abs(a-2)>=Fraction(1,1000)) for a in sq.values())
            if max(sq.values())<=2:
                assert all(a<2 or v in index for v,a in sq.items())
            else:
                W={x for x in V if sq[x]>=2}
                for x in V:
                    for y in V:
                        if sq[x]<2<sq[y]:
                            t=(2-sq[x])/(sq[y]-sq[x])
                            W.add(tuple(a+(b-a)*t for a,b in zip(x,y)))
                assert all(integer(x)[1]<=20 for x in W)
                yield D,W
        if len(D)<k:
            for i in F:
                yield from descend(D|{i})
    yield from descend(frozenset())
    print('Dominant sets visited',len(seen))


def integer(v):
    den=lcm(*(x.denominator for x in v))
    return (tuple(int(x*den) for x in v),den,v in index)


def candidates():
    base=list(chamber_sets())
    assert all(len(D)>=3 for D,W in base)
    print('Dominant candidates',Counter(len(D) for D,W in base),flush=True)
    by_set=defaultdict(set)
    # It suffices to fold each possible contact separately. The lists are
    # allowed to shrink in comparison to a cut in the full polyhedron.
    for D,W in base:
        assert all(x[0]<=2 and x[-1]>=0 for x in W)
        scaled=list(map(integer,W))
        for order in permutations(range(N)):
            for signs in product((1,-1),repeat=N):
                def image(x):
                    return tuple(s*x[i] for s,i in zip(signs,order))
                key=frozenset(index[image(R[i])] for i in D)
                by_set[key].update((image(x),q,r) for x,q,r in scaled)
    print('All violation sets by (size, cut points)',
          sorted(Counter((len(D),len(W)) for D,W in by_set.items()).items()),flush=True)
    return by_set


def possible_pair(W,V):
    # In a convex combination representing a norm-squared-two nonroot,
    # some nonroot vertex must have positive weight.
    return any(dot(x,y)<q*r or (not a and not b and dot(x,y)==q*r)
               for x,q,a in W for y,r,b in V)


def audit():
    W=candidates()
    # Each choice of omissions can contain only a few candidates.
    sets=list(W)
    assert all(not possible_pair(W[D],W[D]) for D in sets)
    @lru_cache(None)
    def allows(D,E):
        return possible_pair(W[D],W[E])
    # Compute every five-set's candidate list without a stabilizer quotient.
    buckets=defaultdict(list)
    for D in sets:
        for Y in combinations(set(index.values())-D,5-len(D)):
            M=frozenset(D.union(Y))
            buckets[M].append(D)
    pairs=triples=0
    witnesses=[]
    for M,options in buckets.items():
        if len(options)<2:continue
        edges={frozenset([D,E]) for D,E in combinations(options,2) if allows(D,E)}
        pairs+=len(edges)
        if len(edges)<3:continue
        for T in combinations(options,3):
            if all(frozenset([D,E]) in edges for D,E in combinations(T,2)):
                triples+=1
                assert frozenset.union(*T)==M
                assert not set.intersection(*(adj[i] for i in M))
                assert all(any(frozenset([D,E]) not in edges for D in T)
                           for E in options if E not in T)
                witnesses.append((M,T))
    print('Five-sets with candidates',len(buckets),'compatible pairs, triples',pairs,triples,flush=True)
    if witnesses:
        M,T=witnesses[0]
        print('First triple',[[R[i] for i in D] for D in T])


if __name__=='__main__':audit()
