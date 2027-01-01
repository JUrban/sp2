"""The reciprocal grid, indexed in lexicographic mask and coordinate order."""

import numpy as np
from collections import Counter
from fractions import Fraction as Q


def grid(h2):
    # The odd-coordinate pattern is affine on F_2^4.
    # Enumerate on each such pattern by the remaining squared norm.
    def gen(H):
        w = [0] * 16

        def rec(i, left, s):
            if i == 16:
                if left == 0 and s % 4 == 0:
                    yield tuple(w)
                return
            for z in range(-4 + H[i], 5, 2):
                if z * z <= left:
                    w[i] = z
                    yield from rec(i + 1, left - z * z, s + z)

        yield from rec(0, 4 * h2, 0)

    for h in range(16):
        for a in range(2):
            yield from gen([((j & h).bit_count() + a) % 2 for j in range(16)])


def label(Z):
    slope = ((Z[:, [1, 2, 4, 8]] ^ Z[:, 0, None]) % 2) @ np.array([1, 2, 4, 8])
    syndrome = np.bitwise_xor.reduce((Z // 2 % 2) * np.arange(16), axis=1)
    return 16 * slope + syndrome


def domain():
    D = np.array(list(grid(4)), dtype=np.int16)
    L = label(D)
    U = np.array(list(grid(2)), dtype=np.int16)
    Y = np.array(list(grid(3)), dtype=np.int16)
    n = [4320, 518400, 4320, 61440]
    sets = [D[L == 0], D[L != 0], U, Y]
    assert [len(v) for v in sets] == n
    return np.vstack(sets), np.repeat(np.arange(4, dtype=np.int16), n), n


def roots():
    A = [
        tuple(0 if i % 2 else (-1) ** (((i ^ 12) >> 2 & h).bit_count()) for i in range(16))
        for h in range(4)
    ]
    B = []
    for i in [0, 1]:
        for s in [-2, 2]:
            r = [0] * 16
            r[12 + 2 * i] = -2
            r[1 + 2 * i] = s
            B.append(tuple(r))
    return A, B


def crossed(X, Y, h):
    return X @ Y.T > h


def weights(H, M, D, original):
    k = (original @ D.T == 12).sum(axis=1)
    m = (original @ H.T == 8).sum(axis=1)
    n = (original @ M.T == 8).sum(axis=1)
    assert (int(k.sum()), int(m.sum()), int(n.sum())) == (8 * len(D), 30 * len(H), 135 * len(M))
    cnt = Counter(zip(map(int, k), map(int, m), map(int, n)))
    excess = 2 * k + 8 * m + n - 16
    return (
        len(k[excess > 0]),
        int(excess[excess > 0].sum()),
        int(-excess[excess < 0].sum()),
        int(excess.max()),
    ), cnt


class Board:
    def __init__(self):
        Z, level, _ = domain()
        self.V = Z[level < 2].astype(np.int8)
        self.L = label(self.V)
        self.O = self.V[self.L == 0]
        self.X = Z[level == 2].astype(np.int8)
        self.A, self.B = (np.array(s, dtype=np.int8) for s in roots())
        self.a, self.b = map(int, label(np.stack((self.A[0], self.B[0]))))
        assert np.all(label(self.A) == self.a) and np.all(label(self.B) == self.b)
        self.phase = self.a ^ self.b
        self.C = Z[(level == 3) & (label(Z) == self.phase)].astype(np.int8)
        assert len(self.C) == 512
        self.H = self.V @ self.C.T > 6
        self.N = self.H.sum(axis=1)
        assert np.array_equal(self.N, np.where(self.V @ self.C[0] % 4 == 0, 16, 2))

    def case(self, u, v):
        assert u in range(1, 5)
        A = self.A[:u]
        B = (
            self.B[:v]
            if v <= 4
            else self.X[(label(self.X) == self.b) & (self.X @ A.T < 0).all(1)][:v]
        )
        assert len(B) == v
        H = np.vstack([A, B])
        hole = crossed(self.C, H, 2).any(1)
        Y = self.C[~hole]
        assert len(Y) == 512 - 16 * (u + v) + u * v
        ok = ~crossed(self.V, H, 4).any(1)
        hit = self.H[:, hole].sum(axis=1)
        contact = ok & (hit == self.N)
        L = self.L[contact]
        U = self.V[contact]
        sel = (L == self.a) | (L == self.b)
        Z = U[sel]
        assert len(Z) == 120 * (u + v) - u * v * (62 - u - v) // 2
        score = Q(135 * u * v, 16 * (120 * (u + v) - len(Z)))
        assert np.all(~crossed(Z, Y, 6))
        R = np.vstack([H, Y, Z])
        Q0 = (R * R).sum(1)
        assert (
            Q0[:, None] + Q0[None, :] - 2 * (R @ R.T) + 16 * np.eye(len(R), dtype=np.int16) >= 16
        ).all()
        m = max(hit[ok & (self.N == 16)], default=0)
        if max(u, v) <= 4:
            assert m <= 8 and not (hit[ok & (self.N == 16)] == 7).any()
            high = self.H[ok & (self.N == 16) & (hit == 8)]
            assert (high[:, ~hole].sum(0) <= 27).all()
        w, cnt = weights(H, Y, Z, self.O)
        print(
            u,
            v,
            "outer",
            len(Y),
            "candidates",
            len(U),
            "selected",
            len(Z),
            "overlap",
            m,
            "s",
            str(score),
            "loaded",
            *w,
            flush=True,
        )
        return U, sel, cnt
