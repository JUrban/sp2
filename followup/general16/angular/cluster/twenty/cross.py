"""Independent polytope and full matrix check. Requires pplpy and python-flint."""

from itertools import combinations
import ppl
from flint import fmpq as Q, fmpq_mat as Matrix


def require(b):
    if not b:
        raise ArithmeticError("check failed")


def vertices(k):
    # Units of 1/1000 for the inequalities.
    p = ppl.C_Polyhedron(4 if k < 0 else 5)
    ds = list(map(ppl.Variable, range(4)))
    x = ppl.Variable(4)
    D = sum(ds)
    add = p.add_constraint
    for a in ds:
        add(a >= -160)
        add(a <= 1001)
    add(D <= 1202)
    if k < 0:
        add(D <= 601 if k == -2 else D >= 601)
        for t in ds:
            add(2 * t >= -D)
            add(2 * t <= 3 * D)
    else:
        add(x >= 601)
        add(D >= x)
        if k == 0:
            for a in ds:
                add(x + a <= 1001)
        elif k == 1:
            add(x <= 500 + ds[0])
            add(x + ds[0] <= 1001)
        else:
            add(x <= 500 + ds[0])
            add(x <= 500 + ds[1])
            add(x + ds[0] + ds[1] <= 2001)
    for group in [ds] if k <= 0 else [ds[:k], ds[k:]]:
        for a, b in zip(group, group[1:]):
            add(a <= b)
    for v in p.minimized_generators():
        require(v.is_point())
        yield [Q(int(c), 1000 * int(v.divisor())) for c in v.coefficients()]


single = range(12)
pairs = [(12 + j, 16 + j) for j in range(4)]
all_edges = set(combinations(range(20), 2)) - set(pairs)
rep = [p[1] for p in pairs]


def residues(k, v):
    D = sum(v[:4])
    if k >= 0:
        firsts = [[(0, 1), (0, 16), (16, 17)][k]]
        w = v[4]
    else:
        yield []
        if not D:
            return
        firsts = [(0, 1)] + [(0, i) for i in rep] + list(combinations(rep, 2))
        w = Q(601, 1000) if k == -1 else D
    for a in firsts:
        yield [(a, w)]
        if D > w:
            for b in sorted(all_edges - {a}):
                yield [(a, w), (b, D - w)]


def basis():
    # The first block has four redundant columns, carrying projected basis vectors.
    C = Matrix(20, 4)
    H = Matrix(20, 16)
    u = Matrix([[-Q(1, 8)] * 12 + [0] * 4])
    for i in single:
        H[i, i] = 1
    for a, (i, j) in enumerate(pairs):
        H[i, 12 + a] = 1
        H[j, 12 + a] = -1
        for t in (i, j):
            for h in range(4):
                C[t, h] = int(a == h) - Q(1, 4)
            for h in single:
                H[t, h] = -Q(1, 8)
    return C, H, u.transpose() * u / 500


def run(k):
    C, H, adj = basis()
    Ct, Ht = C.transpose(), H.transpose()
    weight = [1, 1, 1, 3 if k < 0 else 1]

    def tau(M):
        return sum(weight[i] * M[i, i] for i in range(4))

    total = num = 0
    low = Q(1)
    for v in vertices(k):
        num += 1
        A = Matrix(20, 20)
        for i in range(20):
            A[i, i] = 1
        for l, (i, j) in enumerate(pairs):
            A[i, j] = A[j, i] = v[l] - 1
        for es in residues(k, v):
            total += 1
            X = Matrix(A)
            for (i, j), w in es:
                X[i, j] = X[j, i] = -w
            F = Ct * X * C
            K = Ct * X * H
            L = Ht * X * H - adj
            # The first block uses unnormalized repeated coordinates here.
            require(L.det() > 0)
            q = tau(K * L.inv() * K.transpose())
            if not sum(v[:4]):
                require(tau(F) == q == 0)
            else:
                require(tau(F) > 0 and 24 * q < 23 * tau(F))
                low = min(low, 1 - q / tau(F))
    print("domain", k, num, "vertices", total, "tests, minimum relative slack", low, flush=True)
    return total


if __name__ == "__main__":
    total = sum(run(k) for k in range(-2, 3))
    print("All", total, "tests pass. Each nonzero case has relative slack greater than 1/24.")
