"""Verify the weighted common-contact bound using only Python and NumPy.

All coordinates are doubled. Orthogonal matrices are multiplied by four.
"""

import numpy as np
from pathlib import Path
from collections import Counter

if not __debug__:
    raise RuntimeError("Run the verifier with assertions enabled")


def grid4():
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

        yield from rec(0, 16, 0)

    for h in range(16):
        for a in range(2):
            yield from gen([((j & h).bit_count() + a) % 2 for j in range(16)])


def label(Z):
    slope = ((Z[:, [1, 2, 4, 8]] ^ Z[:, 0, None]) % 2) @ np.array([1, 2, 4, 8])
    syndrome = np.bitwise_xor.reduce((Z // 2 % 2) * np.arange(16), axis=1)
    return 16 * slope + syndrome


def original_orbit(P):
    # For the optional improved factor, send p to a signed axis.
    I = np.eye(16, dtype=np.int16)
    F = np.array([[(-1) ** ((i & j).bit_count()) for i in range(4)] for j in range(4)], np.int16)
    G = [
        2 * I[np.arange(16) ^ 1],
        2 * I[[(2 * j + j // 8) % 16 for j in range(16)]],
        2 * I[[j ^ ((j & 1) << 1) for j in range(16)]],
        2 * I * (1 - 2 * (np.arange(16) % 4 == 3)),
        np.kron(I[:4, :4], F),
    ]
    where = {tuple(v): i for i, v in enumerate(P)}
    actions = []
    for h in G:
        assert np.array_equal(h @ h.T, 4 * I)
        Q = P @ h
        assert (Q % 2 == 0).all()
        actions.append([where[tuple(v)] for v in Q // 2])
    q = [where[tuple(4 * I[0])]]
    S = set(q)
    for i in q:
        for a in actions:
            if a[i] not in S:
                S.add(a[i])
                q.append(a[i])
    assert len(S) == 4320
    print("Signed-axis orbit", len(S))


def setup():
    D = np.array(list(grid4()), dtype=np.int16)
    assert D.shape == (522720, 16)
    assert ((D * D).sum(1) == 16).all()
    y = np.array([-1, -2, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, 1, 0], np.int16)
    T = label(D)
    P = D[T == 0]
    assert len(P) == 4320
    original_orbit(P)
    O = P[P @ y == 8]
    assert len(O) == 135
    L = D[D @ y == 6]
    assert len(L) == 31320
    weights = (L @ O.T == 12).sum(axis=1)
    assert Counter(weights.tolist()) == {1: 8640, 2: 22680}
    print("Original positions", len(P), "blocked by the mark", len(O))
    print("Common contacts by multiplicity", sorted(Counter(weights.tolist()).items()))
    return y, L, weights


def cert():
    data = list(map(int, (Path(__file__).parent / "cert.txt").read_text().split()))
    it = iter(data)
    assert next(it) == 5
    G = np.array([next(it) for _ in range(5 * 256)], dtype=np.int64)
    assert np.abs(G).max() <= 4
    G = G.astype(np.int16).reshape(5, 16, 16)
    cells = []
    for n in [446, 1044]:
        base = tuple(next(it) for _ in range(16))
        assert next(it) == n
        a = [(tuple(next(it) for _ in range(16)), next(it)) for _ in range(n)]
        cells.append((base, a))
    assert next(it, None) is None
    return G, cells


E = 4 * np.eye(16, dtype=np.int16)
code = 9 ** np.arange(16, dtype=np.int64)


class Lens:
    def __init__(self):
        self.y, self.V, self.w = setup()
        self.N = len(self.V)
        K = self.V @ code
        self.order = np.argsort(K)
        self.keys = K[self.order]
        assert (np.diff(self.keys) > 0).all()
        self.index = {tuple(map(int, v)): j for j, v in enumerate(self.V)}
        self.G, cell = cert()
        self.base = [self.index[b] for b, a in cell]
        self.reps = [np.array([self.index[x] for x, u in a]) for _, a in cell]
        self.q = [np.array([u for x, u in a], dtype=np.int64) for _, a in cell]
        assert all(abs(int(u)) < 2_000_000_000 for q in self.q for u in q)
        assert np.array_equal(self.w[self.base], [1, 2])
        self.acts = np.stack([self.action(h) for h in self.G])
        self.transport()
        self.rows = [self.row(t) for t in range(2)]

    def lookup(self, U):
        assert (U % 4 == 0).all() and np.abs(U).max() <= 16
        K = self.order[np.searchsorted(self.keys, (U // 4) @ code)]
        assert np.array_equal(4 * self.V[K], U)
        return K

    def action(self, h):
        assert np.abs(h).max() <= 4 and np.array_equal(h @ h.T, 4 * E)
        assert np.array_equal(self.y @ h, 4 * self.y)
        p = self.lookup(self.V @ h)
        assert np.array_equal(self.w[p], self.w)
        return p

    def transport(self):
        T = np.zeros((self.N, 16, 16), np.int16)
        T[self.base] = E
        q = list(self.base)
        seen = np.zeros(self.N, bool)
        seen[q] = True
        for k in q:
            for j, h in zip(self.acts[:, k], self.G):
                if not seen[j]:
                    seen[j] = True
                    q.append(j)
                    r = T[k] @ h
                    assert (r % 4 == 0).all()
                    T[j] = r // 4
        assert seen.all() and np.abs(T).max() <= 4
        assert (T @ T.transpose(0, 2, 1) == 4 * E).all()
        assert np.array_equal((self.V[self.base][self.w - 1, None, :] @ T)[:, 0, :], 4 * self.V)
        self.T = T

    def loops(self, t):
        I = np.flatnonzero(self.w == t + 1)
        G = set()
        for p, h in zip(self.acts, self.G):
            H = self.T[I] @ h @ self.T[p[I]].transpose(0, 2, 1)
            assert (H % 16 == 0).all()
            G.update(map(bytes, H // 16))
        return [np.frombuffer(u, dtype=np.int16).reshape(16, 16) for u in sorted(G)]

    def row(self, t):
        H = self.loops(t)
        A = np.stack([self.action(h) for h in H])
        assert (A[:, self.base[t]] == self.base[t]).all()
        g = np.full(self.N, -1, int)
        q = list(self.reps[t])
        g[q] = np.arange(len(q))
        for j in q:
            for k in A[:, j]:
                if g[k] < 0:
                    g[k] = g[j]
                    q.append(k)
        assert (g >= 0).all() and (g[A] == g).all()
        print("Orbit", t + 1, "distinct loops", len(H), "representative pairs", len(self.reps[t]))
        return self.q[t][g]

    def verify(self):
        scale = 30_000_000**2
        norm = [sum(int(x) ** 2 for x in q) for q in self.rows]
        assert max(norm) < 2**63
        # The absolute sum in every scalar product is bounded by the
        # larger squared norm. Hence no signed 64-bit overflow.
        ratios = []
        for t in range(2):
            i = self.base[t]
            d = (t + 1) * scale
            a = (t + 1) * d + norm[t]
            assert a < 1075 * d
            print("weight", t + 1, "diagonal numerator", a, "denominator", d)
            for k in self.reps[t]:
                if self.V[i] @ self.V[k] > 8:
                    continue
                j = self.lookup(self.V @ self.T[k].T)
                z = int(self.rows[t] @ self.rows[self.w[k] - 1][j])
                ratios.append(z + scale * (t + 1) * int(self.w[k]))
        assert max(ratios) <= 0
        print("Allowed pair representatives", len(ratios), "maximum signed surplus", max(ratios))
        print("PASS. Every separated subset has integer weight at most 1074.")


if __name__ == "__main__":
    Lens().verify()
