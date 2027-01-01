"""Exact integer checks for the index-three and index-four projection. Run with NumPy and assertions."""

import base64
from fractions import Fraction as F
import json
from itertools import product
from math import lcm
from pathlib import Path
import zlib
import numpy as np


def gram():
    g = [[2 * (i == j) for j in range(8)] for i in range(8)]
    for i, j in [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]:
        g[i][j] = g[j][i] = -1
    return g


def shells(g):
    # Rational completion of squares in simple-root coordinates.
    h = [[F(v) for v in row] for row in g]
    for i in range(8):
        assert h[i][i] > 0
        for j in range(i + 1, 8):
            for k in range(i + 1, 8):
                h[j][k] -= h[i][j] * h[i][k] / h[i][i]
    assert np.prod([h[i][i] for i in range(8)], dtype=object) == 1
    out = [[] for _ in range(4)]

    def rec(t, r):
        i = 7 - len(t)
        if i < 0:
            s = sum(g[a][b] * t[a] * t[b] for a in range(8) for b in range(8))
            assert s == 6 - r and s % 2 == 0 and 0 <= s <= 6
            out[s // 2].append(t)
            return
        c = sum((x * v for x, v in zip(t, h[i][i + 1 :])), F(0)) / h[i][i]
        j = (-c) // 1
        for p, step in [(j, -1), (j + 1, 1)]:
            while (v := r - h[i][i] * (c + p) ** 2) >= 0:
                rec((p,) + t, v)
                p += step

    rec((), F(6))
    print("shells", list(map(len, out)))
    assert list(map(len, out)) == [1, 240, 2160, 6720]
    return [np.array(x, dtype=np.int64) for x in out]


def read(i):
    return json.loads((Path(__file__).parent / "matrices" / f"{i:02}.json").read_text())


def normal(a, q):
    if q in (3, 4):
        assert len(a) == 1 and any(x % (3 if q == 3 else 2) for x in a[0])
        return (min(tuple(a[0]), tuple(-x % q for x in a[0])),)
    assert len(a) == 2 and any(a[0]) and any(a[1]) and a[0] != a[1]
    return tuple(sorted([tuple(a[0]), tuple(a[1]), tuple(x ^ y for x, y in zip(*a))])[:2])


def orbit(g, a, q):
    queue = [normal(a, q)]
    seen = set(queue)
    for t in queue:
        for i in range(8):
            y = normal([tuple((z - x[i] * r) % q for z, r in zip(x, g[i])) for x in t], q)
            if y not in seen:
                queue.append(y)
                seen.add(y)
    return seen


def quotient(a, q, X):
    # For b+2t the encoding is the bits of b and the functionals on t.
    h = 3 if q == 3 else 4
    a = np.array(a, dtype=np.int64)
    assert a.shape == (1 if q != 2 else 2, 8) and a.min() >= 0 and a.max() < q
    w = np.array([1] if q != 2 else [1, 2], dtype=np.int64)
    trans = [None] * h
    for v in product(range(q), repeat=8):
        if all(x is not None for x in trans):
            break
        j = (a @ v % q) @ w
        if trans[j] is None:
            trans[j] = v
    assert all(x is not None for x in trans)
    powers = 1 << np.arange(8, dtype=np.int64)

    def code(x):
        return x % 2 @ powers + 256 * ((x // 2 @ a.T) % q @ w)

    T = (np.arange(256)[:, None] >> np.arange(8)) % 2
    reps = np.concatenate([T + 2 * np.array(v) for v in trans])
    assert np.array_equal(code(reps), np.arange(256 * h))
    dist = np.full(256 * h, 4, dtype=np.int64)
    for j in range(4):
        np.minimum.at(dist, code(X[j]), j)
    V = np.flatnonzero(dist >= 3)
    p = reps[V]
    Q = np.array([dist[code(p - v)] for v in p])
    assert np.array_equal(Q, Q.T)
    assert np.array_equal(Q == 0, np.eye(len(V), dtype=bool))
    return V, Q, dist[V]


def no_clique(Q):
    # A 5-clique translates to a 4-clique among neighbors of zero.
    A = [sum(1 << int(j) for j in np.flatnonzero(t >= 3) if j > i) for i, t in enumerate(Q)]
    for i, row in enumerate(A):
        while row:
            j = (row & -row).bit_length() - 1
            rest = A[j] & row
            while rest:
                k = (rest & -rest).bit_length() - 1
                assert not A[k] & rest, (i, j, k)
                rest &= rest - 1
            row &= row - 1


def doubles(Q, from_zero):
    # Index three. At horizontal distance squared four fix the other anchor.
    for b in np.flatnonzero(from_zero == 4):
        J = np.flatnonzero(Q[b] >= 3)
        E = Q[np.ix_(J, J)]
        assert not np.any(E >= 3) or len(J) <= 2
        for c in J[(from_zero[J] == 4) & (Q[b, J] == 4)]:
            assert not np.any(Q[c, J] >= 3)


def harmonics():
    H = []
    for d in range(5):
        z = F(2 - d, 2)
        p = [F(1), z]
        for j in range(1, 4):
            p.append(((2 * j + 6) * z * p[-1] - j * p[-2]) / (j + 6))
        H.append(p)
    D = lcm(*(c.denominator for row in H for c in row))
    assert D == 84
    return np.array([[int(D * v) for v in row] for row in H], dtype=np.int64)


def matrices(i, data, V, Q, H):
    n = len(V)
    assert data["labels"] == V.tolist()
    T = np.frombuffer(zlib.decompress(base64.b64decode(data["orbits"])), dtype="<u2").reshape(n, n)
    # Index table for the stored vectors. No symmetry properties are assumed.
    A = np.array(data["rows"], dtype=np.int64)
    assert A.shape == (5, int(T.max()) + 1)
    X = A[:, T]
    L = 10**12 * 84
    assert X.min() >= -10000000 and X.max() <= 10000000 and n < 600
    # Bound by actual squared norms before combining the matrices.
    U = X @ X.transpose(0, 2, 1)
    assert U.dtype == np.int64
    bound = int(np.diagonal(U, axis1=1, axis2=2).max())
    assert bound <= 50 * 10**12 and np.abs(H).max() <= 84
    assert 5 * 84 * bound + L < 2**63
    assert 600 * 10000000**2 < 2**63
    diag = None
    worst = -(10**18)
    cases = 0
    for d, h in enumerate(H):
        S = L + sum(h[j] * U[j] for j in range(5))
        if d == 0:
            diag = int(S.diagonal().max())
        ok = Q + d >= 4
        worst = max(worst, int(S[ok].max()))
        assert S[ok].max() <= 0
        cases += np.count_nonzero(ok)
    assert 0 < diag < (49 if i < 11 else 33) * L
    return cases, (diag // L), (49 if i < 11 else 33) * L - diag, -worst


def main():
    g = gram()
    X = shells(g)
    H = harmonics()
    seen = {2: set(), 3: set(), 4: set()}
    for i in range(15):
        data = read(i)
        a = data["functionals"] if i < 4 else [data["functionals"]]
        q = 2 if i < 4 else 4 if i < 11 else 3
        orb = orbit(g, a, q)
        assert not seen[q] & orb
        seen[q].update(orb)
        V, Q, from_zero = quotient(a, q, X)
        no_clique(Q)
        if q == 3:
            doubles(Q, from_zero)
        cases, m, gap, slack = matrices(i, data, V, Q, H)
        print(i, len(orb), len(V), cases, "cap", m, "slacks", gap, slack, flush=True)
    assert len(seen[2]) == 255 * 254 // 6
    assert len(seen[4]) == (4**8 - 2**8) // 2
    assert len(seen[3]) == (3**8 - 1) // 2
    print("kernel totals", len(seen[2]), len(seen[4]), len(seen[3]), "complete")


if __name__ == "__main__":
    main()
