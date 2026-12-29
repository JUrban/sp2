"""Replay in the full 21 coordinates, using python-flint rational matrices."""

from flint import fmpq as Q, fmpq_mat as Matrix
from itertools import combinations, permutations
from collections import defaultdict


def require(b):
    if not b:
        raise ArithmeticError("check failed")


# Put the singles first, and put the partners of the five pairs five apart.
N = 21
pairs = [(i, i + 5) for i in range(11, 16)]
edges = sorted(set(combinations(range(21), 2)) - set(pairs))


def slot(i):
    return None if i < 11 else (i - 11) % 5


def bases():
    C = Matrix(21, 4)
    H = Matrix(21, 16)
    u = Matrix([[Q(-1, 10)] * 11 + [0] * 5])
    for a, (i, j) in enumerate(pairs):
        H[i, 11 + a] = 1
        H[j, 11 + a] = -1
        for x in (i, j):
            for b in range(4):
                C[x, b] = int(a == b) - int(a == 4)
            for b in range(11):
                H[x, b] = u[0, b]
    for i in range(11):
        H[i, i] = 1
    return C, H, (C.transpose() * C).inv(), u.transpose() * u / 500


def inputs():
    budget = Q(21, 20)
    yield "only g", [], budget * 5 / 9, False
    for first in [(9, 10), (10, 20), (14, 20)]:
        for x, name in [(Q(9, 10), "large high"), (Q(3, 4), "large low"), (Q(3, 4), "small")]:
            penalty = name.startswith("large") and first[0] >= 11
            if name == "large low" and not penalty:
                continue
            yield name, [(first, x)], Q(0), penalty
            yield name, [(first, x)], (budget - x) * 5 / 9, penalty
            for other in edges:
                if other != first:
                    yield name, [(first, x), (other, budget - x)], Q(0), penalty


def forms(es, g, a, b):
    # Construct I-B. Determine the deficits from the required diagonal
    # evaluations of the centered first block by an independent linear solve.
    U = Matrix(N, N)
    for i in range(11):
        U[i, i] = 1
    for i, j in pairs:
        U[i, i] = U[j, j] = 1
        U[i, j] = U[j, i] = -1
    D = g
    A = Q(0)
    for (i, j), w in es:
        D += w
        if slot(i) != None and slot(j) != None:
            A += w
        U[i, j] = U[j, i] = -w
    A += 4 * D
    vals = Matrix(5, 1)
    for i in range(5):
        val = A * (4 * int(i == a) + int(i == b))
        for (u, v), w in es:
            if slot(u) != None and slot(v) != None:
                val += w * (5 * int(i == slot(u)) - 1) * (5 * int(i == slot(v)) - 1)
        vals[i, 0] = val
    delta = inv * vals
    require(sum(delta.entries()) == D)
    for i, (u, v) in enumerate(pairs):
        U[u, v] = U[v, u] = delta[i, 0] - 1
    return U, delta, A


inv = Matrix([[16 if i == j else 1 for i in range(5)] for j in range(5)]).inv()


def trace(M):
    return sum(M[i, i] for i in range(M.nrows()))


def main():
    C, H, G, err = bases()
    Ct, Ht = C.transpose(), H.transpose()
    count = defaultdict(int)
    low = defaultdict(lambda: Q(1))
    for label, es, g, penalty in inputs():
        for a, b in permutations(range(5), 2):
            U, d, A = forms(es, g, a, b)
            F = Ct * U * C
            K = Ct * U * H
            L = Ht * U * H - err
            require(trace(G * F) == A / 5)
            require(L.det() > 0)
            x = trace(G * K * L.inv() * K.transpose())
            if penalty:
                i, j = es[0][0]
                x += (d[slot(i), 0] + d[slot(j), 0] - Q(3, 4)) / 16
            gap = 1 - 5 * x / A
            require(gap > Q(1, 20))
            count[label] += 1
            low[label] = min(low[label], gap)
    for label in sorted(count):
        print(label, count[label], "minimum relative slack", low[label])
    print("All", sum(count.values()), "tests pass. Each relative slack is greater than 1/20.")


if __name__ == "__main__":
    main()
