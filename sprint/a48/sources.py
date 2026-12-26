"""Incidences from available and remaining sources, E6 and E7."""
from fractions import Fraction as F
from itertools import combinations
import sympy as sy
from exceptional import Shell, bits


def parameters(shell):
    B, d = shell.B, shell.d
    v = d//2 - 3
    for l in range(d+1):
        k = d-l
        for g in range(min(k,3)+1):
            for h in range(4):
                for t in range(min(h,l)+1):
                    if shell.n == 6 and h-t >= 2:
                        # Two absences outside N[j]. Their closed neighborhoods
                        # and N[j] jointly contain at least 43 labels.
                        assert 43-g > B+h
                        continue
                    e = B+h-(d+1)+g
                    c = B+2-d+t-g
                    needL = v*l + 3*t + g*max(0,l-d//2)
                    needS = v*k + 2*g + t*max(0,k-d//2)
                    yield l, e, c, needL, needS


def matrix(shell):
    A, d = shell.A, shell.d
    cols = [A[i] & A[0] for i in bits(shell.U ^ shell.C[0])]
    M = [x for x in cols if x.bit_count() > 1]
    lam = {6:6,7:8}[shell.n]
    assert len(M) == {6:30,7:60}[shell.n]
    assert all(x.bit_count() == lam for x in M)
    assert sorted(x for x in cols if x.bit_count() <= 1) == [0]+[1<<i for i in bits(A[0])]
    assert all(sum(x>>i & 1 for x in M) == d//2-1 for i in bits(A[0]))
    return M, lam


def six():
    shell = Shell(6)
    A, C, U = shell.A, shell.C, shell.U
    M, lam = matrix(shell)
    assert min((C[0]|C[i]|C[j]).bit_count()
               for i,j in combinations(bits(U ^ C[0]),2)) == 43
    cases = list(parameters(shell))
    full = A[0]
    L = 0
    count = 0
    seen = set()
    while True:
        l = L.bit_count()
        k = shell.d-l
        degrees = tuple(sorted((x&L).bit_count() for x in M))
        if (l,degrees) not in seen:
            seen.add((l,degrees))
            low = sorted(list(degrees)+[1]*l, reverse=True)
            high = sorted([lam-z for z in degrees]+[1]*k, reverse=True)
            for size,e,c,a,b in cases:
                if size == l:
                    assert sum(low[:e]) < a or sum(high[:c]) < b
        count += 1
        if L == full:
            break
        L = (L-full) & full
    assert count == 2**20
    print("E6 label subsets", count, "distinct profiles", len(seen), flush=True)


def seven():
    shell = Shell(7)
    M, lam = matrix(shell)
    d, m = shell.d, len(M)
    X = sy.Matrix([[int(x>>i&1) for i in bits(shell.A[0])] for x in M])
    spec = (X.T*X).eigenvals()
    assert spec == {120:1,40:6,8:15,0:10}

    def possible(size, capacity, need):
        # t selected singleton columns, the rest from M.
        variance = F(40*size*(d-size),d)
        mean = F(lam*size,d)
        assert 0 <= capacity <= m
        for t in range(min(size,capacity)+1):
            z = capacity-t
            gap = need-t-z*mean
            if gap <= 0 or gap**2 <= F(z*(m-z),m)*variance:
                return True
        return False

    count = 0
    for l,e,c,a,b in parameters(shell):
        assert not (possible(l,e,a) and possible(d-l,c,b))
        count += 1
    print("E7 eigenvalues", sorted(spec.items()), "cases", count, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    six()
    seven()
