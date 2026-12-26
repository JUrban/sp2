"""Quantitative margins for sprint/a11/extension.md. Run with PYTHONPATH=."""
from functools import lru_cache
from collections import Counter
import sympy as sp
from sprint.a11.extension import generators, orbit, dot


gap = sp.Rational(1,10**8)


def check(n, edges, N, k, cross, triangle, deep):
    A = 2*sp.eye(n)
    for i,j in edges:
        A[i-1,j-1]=A[j-1,i-1]=-1
    H = A.inv()
    R = sorted(orbit(A, A.col(0)))
    assert len(R) == N
    U = frozenset(range(N))

    @lru_cache(None)
    def coeff(x):
        return tuple(H*sp.Matrix(x))

    def ip(x,y):
        return dot(x,coeff(y))

    def sq(x):
        return ip(x,x)

    def form(i,x):
        return dot(coeff(R[i]),x)

    def Z(x):
        return frozenset(i for i in U if form(i,x) > 1)

    adj = [{i for i in U if form(i,r) == 1} for r in R]
    pos = {i for i in U if min(coeff(R[i])) >= 0}
    assert len(pos)*2 == N
    larger = {i:{j for j in pos-{i}
                 if all(a<=b for a,b in zip(coeff(R[i]),coeff(R[j])))}
              for i in pos}
    theta, = [i for i in pos if not larger[i]]
    assert all(theta in larger[i] for i in pos-{theta})

    def spread(initial):
        S = set(initial)
        while True:
            new = {i for i in U-S if len(adj[i]&S) >= k}
            if not new:
                return S
            S |= new

    assert spread({0}|adj[0]) == U
    corners = [tuple(sp.Rational(int(i==j),coeff(R[theta])[i]) for j in range(n))
               for i in range(n)] + [(0,)*n]

    def cut(V, f):
        data = [(x,f(x)) for x in V]
        assert all(abs(t) >= gap or t == 0 for x,t in data)
        W = {x for x,t in data if t >= 0}
        for x,t in data:
            if t < 0:
                for y,s in data:
                    if s > 0:
                        W.add(tuple((s*a-t*b)/(s-t) for a,b in zip(x,y)))
        return W

    def chamber(stop):
        seen = set()
        def visit(D):
            if D in seen or stop(D):
                return
            seen.add(D)
            F = {i for i in pos-D if larger[i] <= D}
            V, ray = generators(n,upper=[coeff(R[i]) for i in F],chamber=True)
            assert all(sq(x) <= 100 for x in V)
            yield D,F,V,ray
            for i in F:
                yield from visit(D|{i})
        yield from visit(frozenset())

    # Record the same surviving violation sets as a11/extension.py.
    # An equality-only chamber can use the actual violation set
    # of the extremal vertex, possibly a proper subset of D.
    cases = {}
    needed = set()
    for D,F,V,ray in chamber(lambda D: len(D)>k):
        assert not ray
        assert all(sq(x)>=2 or 2-sq(x)>=gap for x in V)
        above = any(sq(x)>2 for x in V)
        if above:
            cases[D] = True
        else:
            for x in V:
                if sq(x) != 2 or x in R:
                    continue
                actual = Z(x)
                assert actual <= D
                assert all(form(i,x) >= 1+gap for i in actual)
                if n == 7 and len(actual) == 6:
                    assert all(2*form(i,x) == 3 for i in actual)
                needed.add(actual)
                if D == actual:
                    cases[D] = False
    assert needed <= cases.keys()
    for D,above in cases.items():
        assert k-1 <= len(D) <= k or (n == 7 and len(D) == 6 and not above)
        V,ray = generators(n, [coeff(R[i]) for i in D], [coeff(R[i]) for i in U-D])
        assert not ray and all(sq(x)<=100 for x in V)
        W = cut(V,lambda x:sq(x)-2)
        assert W
        for x in W:
            for y in W:
                assert ip(x,y)>=1
                if x not in R and y not in R:
                    assert ip(x,y)>=1+gap
    print(n, "contact sets by size and strict norm excess",
          sorted(Counter((len(D),b) for D,b in cases.items()).items()),flush=True)

    def cluster(D,F):
        for v in deep:
            if not {i for i in U if form(i,v)==1} <= spread(D):
                continue
            for i in F:
                W = cut(corners,lambda x:sq(x)-2*form(i,x))
                if (all(sq(x)-ip(x,v)+sq(v)/4 <= sp.Rational(1,2)-gap for x in W)
                    and all(sq(x)-2*ip(x,v)<=-gap for x in W if sq(x))):
                    return True
        return False

    counts = Counter()
    for D,F,V,ray in chamber(lambda D: spread(D)==U):
        def defect(x):
            return sq(x)-2*form(theta,x)
        if not ray and all(not sq(x) or defect(x)<=-gap or
                           (x in (cross,triangle) and defect(x)==0) for x in V):
            candidates = [x for x in V if sq(x) and defect(x)==0]
            for x in candidates:
                assert Z(x) <= D
                assert all(form(i,x)>=1+gap for i in Z(x))
            counts['extremal' if candidates else 'excluded']+=1
        else:
            assert cluster(D,F)
            counts['cluster']+=1
    print(n, "hole tests", sorted(counts.items()),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    e6 = [(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,4,(0,0,0,1,1),None,
          [(1,0,0,0,0),(0,0,0,1,0),(0,0,0,0,1)])
    check(6,e6,72,6,(1,0,0,0,0,1),(0,0,0,1,0,0),
          [(1,0,0,0,0,0),(0,0,0,0,0,1)])
    check(7,e6+[(6,7)],126,8,(0,0,0,0,0,1,0),(0,0,1,0,0,0,0),
          [(0,0,0,0,0,0,1)])
