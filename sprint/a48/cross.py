"""D5 star checks for three arbitrary omissions at explicit tolerance."""
from itertools import combinations
import ppl
from propagate import R, A, N, U, hood, small, geometry, dot


def overlap():
    # Coordinates are unscaled Cartesian D5. Fix any adjacent pair.
    T = {0,1}
    assert 1 in A[0]
    W = hood(T)
    P = ppl.C_Polyhedron(5, 'universe')
    for j in range(5):
        P.add_constraint(ppl.Variable(j) >= -2)
        P.add_constraint(ppl.Variable(j) <= 2)
    for i in W:
        u = sum(a*ppl.Variable(j) for j,a in enumerate(R[i]))
        if i in T:
            P.add_constraint(5*u <= 2)
        else:
            P.add_constraint(u <= 1)
    records = []
    for g in P.minimized_generators():
        assert g.is_point()
        y = tuple(map(int,g.coefficients()))
        d = int(g.divisor())
        assert 0 < d <= 10**6
        records.append(sum(dot(y,R[i]) == d for i in W-T))
    assert max(records) <= 6
    print("Cartesian overlap vertices", len(records), "maximum count", max(records))


def chamber():
    P = ppl.C_Polyhedron(5, 'universe')
    a,b,c,d,e = [ppl.Variable(i) for i in range(5)]
    for h in (a>=b,b>=c,c>=d,d>=e,e>=0,a+e<=1,b+c<=1):
        P.add_constraint(h)
    count = 0
    for g in P.minimized_generators():
        assert g.is_point()
        y = tuple(map(int,g.coefficients()))
        D = int(g.divisor())
        assert y == (D,D,0,0,0) or 4*dot(y,y) <= 7*D*D
        count += 1
    assert count > 0
    print("chamber vertices", count)


def closures():
    def closure(M):
        while True:
            new = {i for i in U-M if len(M&A[i]) >= 3}
            if not new:
                return M
            M |= new
    # Test the small-triple definition and identify the signed axes.
    examples = 0
    for T in combinations(U,3):
        sums = [abs(sum(R[i][j] for i in T)) for j in range(5)]
        assert small(T) == (sorted(sums) == [0,0,2,2,2])
        examples += int(small(T))
    X = {i for i in U if R[i][0] == -1}
    assert len(X) == 8
    for T in combinations(X,3):
        if all(j in A[i] for i,j in combinations(T,2)):
            assert closure(set(T)) == X
    assert all(closure(X|{i}) == U for i in U-X)
    assert closure(N[0].copy()) == U
    print("small triples", examples, "cross closure passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geometry()
    overlap()
    chamber()
    closures()
