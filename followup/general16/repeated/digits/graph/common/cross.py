"""Independent checks using roots in Cartesian coordinates and distinct subsets."""

from fractions import Fraction as Q
from itertools import product, combinations
from math import isqrt
from collections import Counter


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def dual(A):
    n = len(A)
    W = [list(map(Q, v)) + [Q(i == j) for j in range(n)] for i, v in enumerate(A)]
    for i in range(n):
        j = next(j for j in range(i, n) if W[j][i])
        W[i], W[j] = W[j], W[i]
        W[i] = [u / W[i][i] for u in W[i]]
        for j in range(n):
            if j != i:
                W[j] = [u - W[j][i] * v for u, v in zip(W[j], W[i])]
    return list(zip(*(x[n:] for x in W)))


def e8():
    roots = []
    for i, j in combinations(range(8), 2):
        for s, t in product((-1, 1), repeat=2):
            roots.append(tuple(s * (u == i) + t * (u == j) for u in range(8)))
    for r in product((-1, 1), repeat=8):
        if r.count(1) % 2 == 0:
            roots.append(tuple(Q(t, 2) for t in r))
    assert len(roots) == len(set(roots)) == 240
    basis = [tuple((i == j + 1) - (i == j) for i in range(8)) for j in range(6)]
    basis = [
        basis[1],
        (1, 1, 0, 0, 0, 0, 0, 0),
        basis[0],
        tuple(Q(t, 2) for t in (1, -1, -1, -1, -1, -1, -1, 1)),
    ] + basis[2:]
    assert all(r in roots for r in basis)
    W = dual(basis)
    coords = [tuple(int(dot(w, r)) for w in W) for r in roots]
    for v, r in zip(coords, roots):
        assert tuple(dot(v, b) for b in zip(*basis)) == r
    marks = tuple(max(x[i] for x in coords) for i in range(8))
    assert marks in coords and all(x > 0 for x in marks)
    print("Cartesian root coefficients bounded by", marks)
    for k in (16, 30, 32, 33):
        # Meet in the middle on first and last four coefficients.
        def choices(m):
            lo = int(k != 16)
            lim = k - lo
            for t in product(*(range(lo, (lim - lo * (sum(marks) - d)) // d + 1) for d in m)):
                if dot(m, t) <= lim:
                    yield t

        C = Counter()
        for x, y in product(choices(marks[:4]), choices(marks[4:])):
            u = x + y
            if dot(u, marks) > k - (k != 16):
                continue
            R = [r for r, z in zip(roots, coords) if not dot(u, z) % k]
            if k != 16 and R:
                continue
            if k == 16 and any(abs(dot(p, q)) == 1 for p, q in combinations(R, 2)):
                continue
            lift = tuple(dot(u, a) for a in zip(*W))
            C[dot(lift, lift) / 2 % k] += 1
        assert all((-v) % k not in C for v in C)
        print(k, "survivors", sum(C.values()), sorted(map(int, C)))


def d16():
    for k in (*range(16, 31), 32, 33):
        for h in (0, 1):
            # Two times each coordinate. Group by residues up to sign, retaining
            # every possible lifted square modulo 8k.
            T = {}
            for x in range(h, 8 * k, 2):
                u = x % (2 * k)
                T.setdefault(min(u, 2 * k - u), set()).add(x * x % (8 * k))
            Z = {(0, 0)}
            for S in T.values():
                V = Z.copy()
                for _ in range(1 + (k == 16)):
                    V = {(i + 1, (q + s) % (8 * k)) for i, q in V if i < 16 for s in S}
                    Z.update(V)
            assert (16, 0) not in Z
    print("D16 residue lifts checked for all exclusions")


def lower():
    # Order 16. The two nontrivial glue fibers have minimum norm 4.
    c = tuple(range(-7, 8)) + (-2, 0, 2)
    u = tuple((j == 1) - (j == 2) for j in range(18))
    z = tuple((j == 7) - (j == 0) for j in range(18))
    v = tuple(Q(t, 16) + y for t, y in zip(c, z))
    glue = (Q(2, 3),) * 5 + (Q(-1, 3),) * 10 + (Q(2, 3), Q(-1, 3), Q(-1, 3))
    assert dot(glue, glue) == 4 and dot(c, glue) % 1 == 0
    assert dot(v, v) == 4 and dot(u, u) == 2 and dot(u, v) == Q(-1, 16)
    assert all(
        (c[r] - c[s]) % 16 for I in (range(15), range(15, 18)) for r, s in combinations(I, 2)
    )
    print("A14+A2 glue and two tests checked")
    # Distinct coordinates at the full-capacity orders
    todo = {31, *range(34, 801)}
    for t in combinations(range(2, 23), 14):
        d = 1 + dot(t, t)
        if d % 2 == 0:
            q = d // 2
            for r in range(1, 1 + isqrt(q)):
                if not q % r:
                    for k in (r, q // r):
                        if k >= 2 * t[-1]:
                            todo.discard(k)
        if not todo:
            break
    assert not todo
    # Half capacity: use only 0..9
    for k in (*range(17, 31), 32, 33):
        I = tuple(range(min(9, k // 2) + 1)) * 2
        ok = False
        for t in combinations(I, 16):
            if 0 in t and 1 in t and dot(t, t) % (2 * k) == 0:
                ok = True
                break
        assert ok
    print("all finite lower bounds checked through 800")


if __name__ == "__main__":
    assert __debug__
    e8()
    d16()
    lower()
