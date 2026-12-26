"""Small-triple D5 star checks for the explicit tolerance."""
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


def closures():
    index = {x:i for i,x in enumerate(R)}
    def sub(x,y):
        return tuple(a-b for a,b in zip(x,y))
    def closure(M):
        while True:
            new = set()
            for i in U-M:
                B = M&A[i]
                S = {index[sub(R[j],R[i])] for j in B}
                S.add(index[tuple(-v for v in R[i])])
                if len(S) >= 3 and not small(S):
                    new.add(i)
            if not new:
                return M
            M |= new
    # Test the small-triple definition and identify the signed axes.
    examples = 0
    for T in combinations(U,3):
        if not small(T):
            continue
        sums = [abs(sum(R[i][j] for i in T)) for j in range(5)]
        assert sorted(sums) == [0,0,2,2,2]
        examples += 1
    for j in A[0]:
        k, = [v for v in range(5) if R[0][v]*R[j][v] == 1]
        X = {i for i in U if R[i][k] == R[0][k]}
        assert len(X) == 8 and closure({0,j}) == X
        assert all(closure(X|{i}) == U for i in U-X)
    assert closure(N[0].copy()) == U
    print("small triples", examples, "cross closure passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geometry()
    overlap()
    closures()
