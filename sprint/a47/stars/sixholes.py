"""E7 gap checks adapted from a11/gaps.py and geometry/check_incomplete.py."""
from itertools import combinations
from pathlib import Path
import sys
import sympy as sy
import ppl

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from geometry.check_cells import orbit

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check():
    n = 7
    A = 2*sy.eye(n)
    for i, j in [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7)]:
        A[i-1, j-1] = A[j-1, i-1] = -1
    H = A.inv()
    R = sorted(orbit(A, A.col(0)))
    assert len(R) == 126
    U = set(range(len(R)))
    coeff = [tuple(H*sy.Matrix(x)) for x in R]
    pos = {i for i in U if min(coeff[i]) >= 0}
    assert len(pos) == 63
    gt = {i: {j for j in pos if all(a <= b for a, b in zip(coeff[i], coeff[j])) and i != j}
          for i in pos}
    theta, = [i for i in pos if not gt[i]]
    assert all(theta in gt[i] for i in pos-{theta})
    assert all(all(x == int(x) for x in row) for row in coeff)
    dot = [[int(sum(a*b for a, b in zip(x, y))) for x in R] for y in coeff]
    adj = [{j for j in U if dot[i][j] == 1} for i in U]
    assert all(len(z) == 32 for z in adj)
    index = {r: i for i, r in enumerate(R)}
    reflection = [[index[tuple(b-dot[i][j]*a for a, b in zip(R[i], R[j]))]
                   for j in range(len(R))] for i in range(len(R))]
    pairs = set()
    for i in adj[0]:
        j = index[tuple(a-b for a, b in zip(R[0], R[i]))]
        assert j in adj[0] and i != j
        pairs.add(tuple(sorted((i, j))))
    assert len(pairs) == 16
    cases = 0
    for lost in combinations(sorted(pairs), 3):
        found = {0} | {i for i, j in pairs-set(lost)}
        while found != U:
            new = {reflection[i][j] for i in found for j in found}
            assert new-found
            found |= new
        cases += 1
    print("Three pairs lost, reflection cases", cases)

    def forbidden(S):
        return len(S) > 6 or (len(S) == 6 and len(S.union(*(adj[i] for i in S))) > 77)

    def rounds(missing):
        missing = set(missing)
        count = 0
        while missing != U:
            new = {i for i in U-missing if forbidden({i} | (adj[i] & missing))}
            if not new:
                return None
            missing |= new
            count += 1
        return count

    close = rounds({0} | adj[0])
    assert close <= 3

    def test(mode):
        seen = set()
        leaves = []
        values = []

        def visit(deleted):
            if deleted in seen:
                return
            seen.add(deleted)
            if mode == "contact" and forbidden(deleted):
                leaves.append(0)
                return
            if mode == "hole" and rounds(deleted) is not None:
                leaves.append(rounds(deleted))
                return
            frontier = {i for i in pos-deleted if gt[i] <= deleted}
            poly = ppl.C_Polyhedron(n, "universe")
            for i in range(n):
                poly.add_constraint(ppl.Variable(i) >= 0)
            for i in frontier:
                poly.add_constraint(sum(int(t)*ppl.Variable(j) for j, t in enumerate(coeff[i])) <= 1)
            assert not poly.is_empty()
            for point in poly.minimized_generators():
                assert point.is_point()
                b = sy.Matrix([sy.Rational(int(t), int(point.divisor())) for t in point.coefficients()])
                sq = b.dot(H*b)
                if mode == "hole":
                    if sq:
                        values.append(sq/(2*b.dot(sy.Matrix(coeff[theta]))))
                elif tuple(b) != R[theta]:
                    values.append(sq)
            for i in frontier:
                visit(deleted | {i})

        visit(frozenset())
        assert leaves
        return len(seen), len(leaves), max(leaves), max(values)

    a, b = test("contact"), test("hole")
    print("Closed neighborhood", close, "contact", a, "hole", b)
    assert a[-1] <= sy.Rational(15, 8)
    assert b[-1] <= sy.Rational(7, 8)
    assert b[-2] <= 4


if __name__ == "__main__":
    check()
