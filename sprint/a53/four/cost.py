"""Exact covering-cost certificate for two four-dimensional frames. See cost.md."""
from collections import defaultdict
from fractions import Fraction as R
from itertools import combinations, permutations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Enable Python assertions")
LIMIT = R(4, 3)


def neg(v):
    return tuple(-i for i in v)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def transposed(A):
    return tuple(zip(*A))


def canonical(A):
    """Sort rows and choose their signs independently."""
    return tuple(sorted(max(v, neg(v)) for v in A))


def det3(v, w, u):
    return (v[0]*(w[1]*u[2]-w[2]*u[1]) + v[1]*(w[2]*u[0]-w[0]*u[2])
            + v[2]*(w[0]*u[1]-w[1]*u[0]))


def normal(A):
    """Signed minors of a four-by-three matrix."""
    return tuple((-1)**i * det3(*(A[:i]+A[i+1:])) for i in range(4))


def gram_triples():
    by_square = defaultdict(list)
    for v in product(range(-4, 5), repeat=4):
        by_square[dot(v, v)].append(v)
    by_gram = defaultdict(set)
    for u in [(1,1,0,0), (1,1,1,0), (1,1,1,1), (2,0,0,0)]:
        a = dot(u, u)
        for s in range(a, 7):
            for v in by_square[s]:
                d = dot(u, v)
                if not 0 <= 2*d <= a:
                    continue
                A = a*s-d*d
                if R(1,a)+R(37*a,9*A) <= LIMIT:
                    continue
                # Require the coordinate pairs of the first two vectors
                # to have positive leading sign and be in descending order.
                uv = transposed((u, v))
                if canonical(uv) != uv[::-1]:
                    continue
                for t in range(a, 17):
                    for w in by_square[t]:
                        e, f = dot(u,w), dot(v,w)
                        if not 0 <= 2*e <= a:
                            continue
                        F, B = a*f-d*e, a*t-e*e
                        if 2*abs(F) > A or B < A:
                            continue
                        C, rem = divmod(A*B-F*F, a)
                        assert not rem and C > 0
                        if R(1,a)+R(a,A)+R(7*A,3*C) <= LIMIT:
                            continue
                        X = canonical(transposed((u,v,w)))
                        assert dot(normal(X), normal(X)) == C
                        by_gram[a,s,t,d,e,f,A,C].add(X)
    return by_gram


def rotation(g, X, Y, sign):
    """Map the columns of X onto those of Y. Return denominator and numerator."""
    a,s,t,d,e,f,A,C = g
    adj = ((s*t-f*f, e*f-d*t, d*f-e*s),
           (e*f-d*t, a*t-e*e, d*e-a*f),
           (d*f-e*s, d*e-a*f, A))
    p, q = normal(X), normal(Y)
    Z = tuple(tuple(dot(row,v) for row in adj) for v in Y)
    N = tuple(tuple(dot(u,v)+sign*b*c for v,c in zip(X,p)) for u,b in zip(Z,q))
    div = gcd(C, *sum(N, ()))
    k = C//div
    U = tuple(tuple(i//div for i in u) for u in N)
    assert all(dot(u,v)==k*k*(i==j) for i,u in enumerate(U) for j,v in enumerate(U))
    assert tuple(tuple(dot(u,v) for v in transposed(X)) for u in U) == tuple(
        tuple(k*y for y in row) for row in Y)
    return k, U


def subgroup(k, U):
    """Compute kH modulo k in the target frame."""
    G = {(0,)*4}
    for v in transposed(U):
        G = {tuple((a+j*b)%k for a,b in zip(u,v)) for j in range(k) for u in G}
    return G


def group_class(k, G):
    """Canonical subgroup under the 384 signed permutations."""
    return min(tuple(sorted(tuple((x[i]*s)%k for i,s in zip(pi,signs)) for x in G))
               for pi in permutations(range(4)) for signs in product([-1,1],repeat=4))


def candidates():
    by_gram = gram_triples()
    print("Gram matrices",len(by_gram),"triples",sum(map(len,by_gram.values())))
    examined = 0
    cases = set()
    for g, triples in by_gram.items():
        a,s,t,d,e,f,A,C = g
        for X,Y,h in product(triples,triples,[-1,1]):
            examined += 1
            k,U = rotation(g,X,Y,h)
            if k==2 or any(abs(z)==k for v in U for z in v):
                continue
            G = subgroup(k,U)
            n = len(G)
            if 4*n*n*A < 3*C*C or R(1,a)+R(a,A)+R(A,C)+R(C,n*n) <= LIMIT:
                continue
            cases.add((k,group_class(k,G)))
    print("Matrices examined",examined,"remaining group classes",len(cases))
    return sorted(cases)


def slab_normals(k, G):
    # Heuristic choice of valid strips. Only membership and spanning matter.
    shortest = {}
    for h in G:
        for v in product(*[(j,j-k) if j else (0,k,-k) for j in h]):
            if v==(0,)*4:
                continue
            c = min(tuple((a-2*b)%(2*k) for a,b in zip(v,r)) for r in G)
            d = dot(v,v)
            if c not in shortest or shortest[c][0] > d:
                shortest[c] = (d,[v])
            elif shortest[c][0] == d:
                shortest[c][1].append(v)
    X = [v for _,V in shortest.values() if len(V)==2 for v in V if v>neg(v)]
    assert all(tuple(x%k for x in v) in G for v in X)
    return X


def vertex_bound(k, G):
    """Maximize squared norm on |x.v| <= v.v / k over a bounded polytope."""
    X = slab_normals(k,G)
    Y = [dot(v,v) for v in X]
    peak = R(-1)
    for I in combinations(range(len(X)),4):
        U = [X[i] for i in I]
        W = [Y[i] for i in I]
        F = [normal(transposed(U[:i]+U[i+1:])) for i in range(4)]
        Z = [dot(v,w) for v,w in zip(U,F)]
        if not Z[0]:
            continue
        assert len(set(map(abs,Z))) == 1
        den = abs(Z[0])
        F = [tuple(b*(a if z>0 else -a) for b in v) for a,v,z in zip(W,F,Z)]
        # By central symmetry only one sign is necessary on the last row.
        for sig in product([-1,1],[-1,1],[-1,1],[1]):
            x = tuple(dot(sig,j) for j in transposed(F))
            assert all(dot(x,v)==den*s*d for v,s,d in zip(U,sig,W))
            if any(abs(dot(x,v))>den*y for v,y in zip(X,Y)):
                continue
            peak = max(peak,R(dot(x,x),(k*den)**2))
    assert peak > 0  # an independent normal quadruple was found
    return len(X),peak


def main():
    for k,G in candidates():
        size,bound = vertex_bound(k,G)
        print("k",k,"order",len(G),"strips",size,"cost <=",bound)
        if bound > LIMIT:
            assert k==5 and len(G)==5 and (1,1,2,2) in G
            assert bound == R(36,25)


if __name__ == '__main__':
    main()
