"""Exact primal and dual pair certificates on G / 4G. NumPy and SymPy only."""

from itertools import combinations, product
from fractions import Fraction as Q

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form


def check(ok):
    if not ok:
        raise ArithmeticError("check failed")


def integral(m):
    check(all(z.is_Integer and abs(z) < 1000 for z in m))
    return np.array(m.tolist(), dtype=np.int32)


def grid():
    # Columns generate twice the physical grid G.
    I = sp.eye(16)
    a = [4 * I[:, i] for i in range(16)] + [sp.ones(16, 1)]
    a += [2 * (I[:, i] + I[:, 15]) for i in range(15)]
    a += [sp.Matrix([(i >> j) & 1 for i in range(16)]) for j in range(4)]
    B = hermite_normal_form(sp.Matrix.hstack(*a)).T / 2
    check(B.det() == sp.Rational(1, 16))
    # A row x denotes xB in Euclidean coordinates.
    return B


def automorphisms(B):
    I = sp.eye(16)
    H = sp.Matrix(4, 4, lambda i, j: (-1) ** int((int(i) & int(j)).bit_count()))
    mats = [
        I.extract([i ^ 1 for i in range(16)], range(16)),
        I.extract([(i // 8 + 2 * i) % 16 for i in range(16)], range(16)),
        I.extract([i ^ ((i & 1) << 1) for i in range(16)], range(16)),
        sp.diag(*[(-1) ** int(i % 4 == 3) for i in range(16)]),
        sp.diag(H, H, H, H) / 2,
    ]
    primal, dual = [], []
    for A in mats:
        check(A * A.T == I)
        M = B * A * B.inv()
        primal.append(integral(M) % 4)
        dual.append(integral(M.inv().T) % 4)
    return primal, dual


bits = (np.arange(1 << 16, dtype=np.int32)[:, None] >> np.arange(16, dtype=np.int32)) & 1


def index(low):
    return (low & 1) @ (1 << np.arange(16, dtype=np.int32))


def orbits(gens):
    """Orbits on the low bits and matrices taking one low vector to each other."""
    image = np.array([index(bits @ A) for A in gens]).T
    maps = np.zeros((1 << 16, 16, 16), dtype=np.int32)
    seen = np.zeros(1 << 16, dtype=bool)
    orbs = {}
    for i in range(1 << 16):
        if seen[i]:
            continue
        queue = [i]
        seen[i] = True
        maps[i] = np.eye(16, dtype=np.int32)
        for j in queue:
            for k, dest in enumerate(image[j]):
                if not seen[dest]:
                    queue.append(int(dest))
                    maps[dest] = (maps[j] @ gens[k]) % 4
                    seen[dest] = True
        q = np.array(queue)
        check(np.array_equal(index(bits[i] @ maps[q]), q))
        orbs[i] = (q, maps[q])
    check(sum(len(q) for q, _ in orbs.values()) == 1 << 16)
    return orbs


def shells():
    """Yield the short physical vectors, doubled, in batches."""
    E = np.eye(16, dtype=np.int32)
    v = [
        2 * (s * E[i] + t * E[j])
        for i, j in combinations(range(16), 2)
        for s, t in product((-1, 1), repeat=2)
    ]
    yield 2, np.array(v)
    signs = np.array(list(product((-1, 1), repeat=8)), dtype=np.int32)
    one = np.array([2 * s * np.eye(8, dtype=np.int32)[j] for s in (-1, 1) for j in range(8)])
    three = []
    for K in combinations(range(8), 3):
        for v in product((-2, 2), repeat=3):
            u = np.zeros(8, dtype=np.int32)
            u[list(K)] = v
            three.append(u)
    three = np.array(three)
    p = signs.sum(axis=1) % 4
    even, odd = signs[p == 0], signs[p == 2]
    special = np.vstack([even * (1 + 2 * row) for row in np.eye(8, dtype=np.int32)])
    for h in range(1, 16):
        for b in range(2):
            I = np.array([i for i in range(16) if (i & h).bit_count() % 2 == b])
            J = np.array([i for i in range(16) if i not in I])
            for sq, U, V in [
                (2, even, np.zeros((1, 8), dtype=np.int32)),
                (3, odd, one),
                (5, odd, three),
                (5, special, one),
            ]:
                w = np.zeros((len(U), len(V), 16), dtype=np.int32)
                w[:, :, I] = U[:, None, :]
                w[:, :, J] = V[None, :, :]
                yield sq, w.reshape(-1, 16)


def walsh(values):
    A = values.copy()
    for i in range(16):
        s = A.reshape(-1, 2, 1 << i)
        a = s[:, 0].copy()
        s[:, 0] += s[:, 1]
        s[:, 1] = a - s[:, 1]
    return A


real = np.array([1, 0, -1, 0], dtype=np.int64)
imag = np.array([0, 1, 0, -1], dtype=np.int64)
ratio = Q(140288, 623)
coeff = {2: Q(543, 19936), 3: Q(1781, 637952), 5: -Q(75, 2551808)}
dual_coeff = {0: Q(39, 623), 14: Q(1, 24920), 6384: Q(1, 34888)}


def mul(scale, a):
    check((scale * a).denominator == 1)
    return int(scale * a)


def first(B, D):
    """Compute f-hat on all fibers above representatives of the dual low bits."""
    counts = dict.fromkeys(coeff, 0)
    scale = 2551808
    C = integral(2 * B.inv())
    r = np.zeros((len(D), 1 << 16), dtype=np.int64)
    t = r.copy()
    r[:, 0] = scale
    Y = bits[list(D)]
    for sq, v in shells():
        check((np.sum(v * v, axis=1) == 4 * sq).all())
        x = v @ C
        check((x % 4 == 0).all())
        x = (x // 4) % 4
        counts[sq] += len(x)
        low = index(x)
        phase = (Y @ x.T) % 4
        a = mul(scale, coeff[sq])
        for j, k in enumerate(phase):
            np.add.at(r[j], low, a * real[k])
            np.add.at(t[j], low, a * imag[k])
    check(counts == {2: 4320, 3: 61440, 5: 2211840})
    check(not t.any())
    f = walsh(r)
    check(int(f[0, 0]) == mul(scale, ratio))
    check(f.min() == 0)
    zero = {}
    print("Physical shells", counts, "scale", scale)
    for (i, (q, _)), row in zip(D.items(), f):
        n = int((row == 0).sum())
        print("Dual low", i, len(q), "minimum", int(row.min()), "zeros", n * len(q))
        if n:
            zero[i] = row == 0
    check(zero.keys() == dual_coeff.keys())
    return zero


def second(B, P, D, zero):
    """Transform the dual test g supported on the origin and the zeros of f-hat."""
    scale = 174440
    r = np.zeros((len(P), 1 << 16), dtype=np.int64)
    t = r.copy()
    r[:, 0] = scale
    for i, Z in zero.items():
        q, T = D[i]
        W = walsh(Z.astype(np.int64))
        base = (bits[i] @ T) % 4
        a = mul(scale, dual_coeff[i])
        for j, xlow in enumerate(bits[list(P)]):
            phase = (base @ xlow) % 4
            w = a * W[index(T @ xlow)]
            r[j, q] += w * real[phase]
            t[j, q] += w * imag[phase]
    check(not t.any())
    g = walsh(r)
    check(int(g[0, 0]) == mul(scale, ratio))
    check(g.min() == 0)
    print("Inverse scale", scale)
    total = 0
    for (i, (q, _)), row in zip(P.items(), g):
        n = int((row == 0).sum())
        print("Primal low", i, len(q), "minimum", int(row.min()), "zeros", n * len(q))
        total += n * len(q)
    # Verify g-hat vanishes on all forbidden differences directly.
    # Since each of the fibers is reached via its orbit matrices, take
    # every short vector back to the fiber over its representative.
    inv = np.empty((1 << 16, 16, 16), dtype=np.int32)
    pos = np.empty(1 << 16, dtype=np.int32)
    for j, (q, T) in enumerate(P.values()):
        # Invert the transporter matrices modulo four.
        for start in range(0, len(q), 2048):
            A = T[start : start + 2048]
            U = invert(A)
            check(((A @ U - np.eye(16, dtype=np.int32)) % 4 == 0).all())
            inv[q[start : start + 2048]] = U
        pos[q] = j
    C = integral(2 * B.inv())
    for _, v in shells():
        x = (v @ C // 4) % 4
        low = index(x)
        u = (x[:, None, :] @ inv[low])[:, 0, :] % 4
        check((index(u) == np.array(list(P))[pos[low]]).all())
        check((g[pos[low], index(u >> 1)] == 0).all())
    print("Extra zeros beyond shells 2,3,5", total - 4320 - 61440 - 2211840)
    print("PASS 4^16 classes in each direction, objective", ratio)


def invert(A):
    """Gauss-Jordan with odd pivots in a batch."""
    m = len(A)
    v = np.concatenate([A, np.tile(np.eye(16, dtype=np.int32), (m, 1, 1))], axis=2)
    for j in range(16):
        k = (v[:, j:, j] % 2).argmax(axis=1) + j
        z = np.arange(m)
        tmp = v[:, j, :].copy()
        v[:, j, :] = v[z, k, :]
        v[z, k, :] = tmp
        v[:, j, :] *= v[:, j, j, None].copy()
        c = v[:, :, j].copy()
        c[:, j] = 0
        v = (v - c[:, :, None] * v[:, None, j, :]) % 4
    return v[:, :, 16:]


if __name__ == "__main__":
    B = grid()
    A, C = automorphisms(B)
    P, D = orbits(A), orbits(C)
    Z = first(B, D)
    second(B, P, D, Z)
