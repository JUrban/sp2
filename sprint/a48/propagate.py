"""Finite shell inputs for degree 19 in D5. Use standard-library Python."""
from itertools import product, combinations
from graph import bits, mask, long_paths


R = [x for x in product(range(-1, 2), repeat=5) if x.count(0) == 3]
U = set(range(40))
assert len(R) == 40


def dot(x, y):
    return sum(a*b for a, b in zip(x,y))


A = [{i for i in U if dot(R[i], r) == 1} for r in R]
N = [v | {i} for i, v in enumerate(A)]


def hood(T):
    return set().union(*(N[i] for i in T))


def small(T):
    """A triple with closed neighborhood of size 21."""
    return len(T) == 3 and len(hood(T)) == 21


def geometry():
    assert all(len(v) == 12 for v in A)
    for T in combinations(U, 3):
        if not small(T):
            continue
        assert all(i in A[j] for i,j in combinations(T, 2))
        assert not set.intersection(*(A[i] for i in T))
        assert all(not small({T[0],T[1],j}) for j in U-set(T))
    for j in A[0]:
        assert len(A[0] & A[j]) == 5
    # From a neighbor j of 0, the six private labels each have
    # multiplicity 1, 4 or 6 across the twelve neighborhoods.
    deg = {i: len(A[i]&A[0]) for i in U-N[0]}
    assert sorted(deg.values()) == [0] + [1]*12 + [4]*12 + [6]*2
    for j in A[0]:
        assert sorted(deg[i] for i in N[j]-N[0]) == [1,4,4,4,4,6]
    print("triple and multiplicity checks passed", flush=True)


def cuts():
    count = 0
    adj = [mask(v) for v in A]
    for i,j in combinations(U-{0},2):
        F = {0,i,j}
        if small(F):
            continue
        W = hood(F)
        for Z in combinations(U-W,3):
            if small(Z):
                continue
            V = hood(Z)
            count += 1
            long_paths(mask(W-V-F),mask(V-W-set(Z)),mask(U-W-V),20-len(W&V),adj)
    print("20 boundary vertices for", count, "pairs of triples", flush=True)


def full_shell():
    # Fix target j=0. Its g good neighbors are G inside A[0].
    # Verify that a prescribed set S of low-count neighbors in
    # A[0]-G cannot all have at most two good neighbors.
    def impossible(S, excluded):
        if len(excluded) > 19:
            return True
        if not S:
            return False
        j = min(S, key=lambda v:len(N[v]&excluded))
        free = N[j]-excluded
        needed = max(0,len(free)-2)
        return all(impossible(S-{j}, excluded|set(X))
                   for X in combinations(free-A[0], needed))
    tests = []
    for g in range(3):
        count = 0
        for G in combinations(A[0], g):
            for S in combinations(A[0]-set(G), 3+g):
                assert impossible(set(S), N[0]-set(G))
                count += 1
        tests.append(count)
    print("h=0, tests by g", tests, flush=True)


def incomplete_shell():
    # Fix missing label 0. Check every allowed missing set Z
    # and every minimal-size set of good labels T outside N[Z].
    adj = [mask(v) for v in A]
    for h in (1,2,3):
        count = 0
        for Y in combinations(U-{0}, h-1):
            Z = {0,*Y}
            if h == 3 and not small(Z):
                continue
            P = U-hood(Z)
            budget = len(P)-(21-h)
            if budget < 0:
                continue
            # A label with more than 2+budget neighbors in P always
            # has at least three good neighbors.
            candidates = [(i,adj[i]) for i in U-Z if len(A[i]&P) <= 2+budget]
            allowed, absent = mask(P), mask(Z)
            for extras in combinations(P,budget):
                T = allowed ^ mask(extras)
                count += 1
                low = 0
                for j, neighborhood in candidates:
                    if not T >> j & 1 and (neighborhood & T).bit_count() <= 2:
                        low |= 1 << j
                for j in bits(low):
                    g = (adj[j] & T).bit_count()
                    k = (adj[j] & ~(low | absent)).bit_count()
                    assert k >= (9 if h == 1 and g > 0 else 10)
        print("h=%d, minimal sets" % h, count, flush=True)


def spread():
    # At a good center an unmarked vertex j cannot see three marked
    # neighbors, or two making a non-small triple with the center at j.
    index = {x:i for i,x in enumerate(R)}
    def sub(x,y):
        return tuple(a-b for a,b in zip(x,y))
    def forces(j, marked):
        B = A[j]&marked
        if len(B) != 2:
            return len(B) > 2
        triple = {index[sub(R[i],R[j])] for i in B}
        triple.add(index[tuple(-v for v in R[j])])
        return not small(triple)
    def closure(M):
        while True:
            new = {j for j in U-M if forces(j,M)}
            if not new:
                return M
            M |= new
    assert 1 in A[0]
    start = closure({0,1})
    assert len(start) == 8
    for j in U-start:
        assert closure(start|{j}) == U
    print("regular shell closure", len(start), "then", len(U), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geometry()
    cuts()
    full_shell()
    incomplete_shell()
    spread()
