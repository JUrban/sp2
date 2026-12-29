"""Second check using coordinate matrices, NumPy, SciPy and python-flint."""

from itertools import product, permutations
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from flint import fmpz_mat

root = Path(__file__).parent
n = 61440
target = 512


def check(ok):
    if not ok:
        raise ArithmeticError("cross-check failed")


def shell():
    parts = []
    signs = np.array(list(product([-1, 1], repeat=8)), np.int16)
    signs = signs[signs.sum(1) % 4 == 2]
    for h in range(1, 16):
        for b in (0, 1):
            positions = [j for j in range(16) if (j & h).bit_count() % 2 == b]
            for k in range(16):
                if k in positions:
                    continue
                for a in [-2, 2]:
                    x = np.zeros((128, 16), np.int16)
                    x[:, positions] = signs
                    x[:, k] = a
                    parts.append(x)
    w = np.vstack(parts)
    check(w.shape == (n, 16))
    check((np.sum(w * w, axis=1) == 12).all() and (w.sum(1) % 4 == 0).all())
    return w


v = shell()
code = 5 ** np.arange(16, dtype=np.int64)
order = np.argsort(v @ code)
key = v[order] @ code
check((np.diff(key) > 0).all())


def image(w):
    # Input is 4 times the doubled coordinates.
    check((w % 4 == 0).all() and np.abs(w).max() <= 8)
    q = (w // 4) @ code
    k = order[np.searchsorted(key, q)]
    check(np.array_equal(4 * v[k], w))
    return k


unit = np.eye(16, dtype=np.int16) * 4


def generators():
    h = np.array([[2, 2], [2, -2]], np.int16)
    s = np.kron(h, h) // 2
    return np.stack(
        [
            unit[np.arange(16) ^ 1],
            unit[[(2 * j + j // 8) % 16 for j in range(16)]],
            unit[[j ^ (2 * (j % 2)) for j in range(16)]],
            unit * (1 - 2 * (np.arange(16, dtype=np.int16) % 4 == 3)),
            np.kron(np.eye(4, dtype=np.int16), s),
        ]
    ).astype(np.int16)


def action(g):
    check((np.abs(g) <= 4).all())
    check((g @ g.transpose(0, 2, 1) == 4 * unit).all())
    # Orthogonal matrices act injectively. Verify that every image is on the shell.
    return np.stack([image(v @ h) for h in g])


def partition(act):
    t = len(act)
    edges = coo_matrix(
        (np.ones(t * n, dtype=np.int16), (np.tile(np.arange(n), t), act.ravel())), shape=(n, n)
    )
    _, c = connected_components(edges, directed=False)
    r = np.unique(c, return_index=True)[1]
    check((np.diff(r) > 0).all() and (c[act] == c).all())
    return c, r


def coordinates(g):
    A = action(g)
    C, R = partition(A)
    T = np.zeros((n, 16, 16), np.int16)
    T[R] = unit
    path = [None] * n
    q = list(R)
    for j in R:
        path[j] = ()
    for x in q:
        for i, k in enumerate(A[:, x]):
            if path[k] is None:
                q.append(k)
                path[k] = path[x] + (i,)
                b = T[x] @ g[i]
                check((b % 4 == 0).all())
                T[k] = b // 4
    check(len(q) == n)
    check(((v[R[C], None, :] @ T)[:, 0, :] == 4 * v).all())
    return C, R, T, A, path


def subgroup(g, data, root, words):
    c, r, t, a, _ = data
    x, j = words.T
    check((x >= 0).all() and (j >= 0).all())
    check((r[c[x]] == root).all())
    inv = t[a[j, x]].transpose(0, 2, 1)
    h = t[x] @ g[j] @ inv
    check((h % 16 == 0).all())
    h = h // 16
    check((v[root] @ h == v[root] * 4).all())
    return h


def trees():
    for line in (root.parent / "trees.txt").read_text().splitlines():
        count, *data = map(int, line.split())
        yield np.array(data).reshape(count, 2)


def construct():
    it = trees()
    g = generators()
    all_points = coordinates(g)
    check(len(all_points[1]) == 1)
    h = subgroup(g, all_points, 0, next(it))
    pairs = coordinates(h)
    check(len(pairs[1]) == 15)
    cells = []
    for r in pairs[1]:
        k = subgroup(h, pairs, r, next(it))
        check((v[0] @ k == 4 * v[0]).all())
        cells.append(partition(action(k)))
    return all_points, pairs, cells


class Model:
    def __init__(self):
        a, b, self.cells = construct()
        self.t, self.u = a[2], b[2]
        self.color, self.r, _, self.perm, self.path = b
        self.off = np.cumsum([0] + [len(r) for c, r in self.cells])
        self.count = self.off[-1]
        self.cell = np.vstack([c for c, r in self.cells])
        self.mult = np.concatenate([np.bincount(c) for c, r in self.cells])
        check(self.count == 6031)
        self.representatives()
        print("Coordinate actions and all representative triples checked", flush=True)

    def label(self, x, y, z):
        # Left multiplication on columns is inverse transport.
        y = image((self.t[x] @ v[y, :, None])[:, :, 0])
        z = image((self.t[x] @ v[z, :, None])[:, :, 0])
        z = image((self.u[y] @ v[z, :, None])[:, :, 0])
        i = self.color[y]
        return self.off[i] + self.cell[i, z]

    def representatives(self):
        y = np.repeat(self.r, np.diff(self.off))
        z = np.concatenate([r for c, r in self.cells])
        x = np.zeros_like(y)
        neg = image(-4 * v)
        check(np.array_equal(self.label(x, y, z), np.arange(self.count)))

        def short(i, j):
            return (i != j) & (((v[i] - v[j]) ** 2).sum(1) < 16)

        bad = short(x, y) | short(x, z) | short(y, z)
        extra = short(neg[x], y) | short(neg[x], z)

        def triple(x, y, z):
            return np.min([self.label(*p) for p in permutations((x, y, z))], axis=0)

        T = triple(x, y, z)
        Q = self.count + np.min(
            [self.label(a, b, c) for a in [x, neg[x]] for b, c in [(y, z), (z, y)]], axis=0
        )

        def duplicate(i):
            return (i == x) | (i == neg[x])

        Q = np.where(duplicate(y), triple(x, neg[x], z), Q)
        Q = np.where(duplicate(z) | (y == z), triple(x, neg[x], y), Q)
        self.T = np.where(bad, -1, T)
        self.opposite = self.T[self.label(x, x, neg[x])[0]]
        self.Q = np.where(bad | extra, -1, Q)
        self.pair = self.T[self.label(y, y, z)]
        self.diagonal = self.label(x, y, y)[self.off[:-1]]
        self.coeff = np.zeros(2 * self.count + 1, dtype=object)
        check(self.T[0] == 0)
        print("Nonzero classes", len(set(self.T) - {-1}), len(set(self.Q) - set(self.T) - {-1}))

    def row(self, c, i, value):
        ids = [self.T, self.Q][c]
        self.coeff[ids[self.diagonal[i]]] += target * value
        a, b = self.off[i : i + 2]
        np.add.at(self.coeff, ids[a:b], -value * self.mult[a:b].astype(object))

    def squares(self, i, blocks):
        c, r = self.cells[i]
        m = np.bincount(c)
        gram, totals = {}, {}
        for k, rows in blocks.items():
            B = fmpz_mat(rows)
            check(B.ncols() == len(r))
            gram[k] = B.transpose() * B
            totals[k] = np.zeros(self.count, dtype=object)
        for j, y in enumerate(r):
            u = self.color[y]
            # Forward transport all second arguments from the pair representative.
            perm = np.arange(n)
            for letter in self.path[y]:
                perm = self.perm[letter, perm]
            check(perm[self.r[u]] == y)
            cls = self.cell[u]
            sl = slice(self.off[u], self.off[u + 1])
            right = c[perm]
            for k, A in gram.items():
                values = np.array([int(A[j, l]) * int(m[j]) for l in range(len(r))], dtype=object)
                np.add.at(totals[k][sl], cls, values[right])
        for k, w in totals.items():
            if k == 0 or k == 1:
                np.add.at(self.coeff, self.T if k == 0 else self.pair, w)
                np.add.at(self.coeff, self.Q if k == 0 else self.T, -w)
            else:
                check(k == 2)
                np.add.at(self.coeff, self.Q, w)
        print("Verified pair class", i, "cells", len(r), flush=True)

    def verify(self):
        groups = {}
        with (root / "certificate.txt").open() as f:
            while True:
                action, *fields = next(f).split()
                if action == "END":
                    break
                if action == "ROW":
                    self.row(*map(int, fields))
                elif action == "SINGLE":
                    w, = map(int, fields)
                    check(w >= 0)
                    self.coeff[0] += 255 * w
                    self.coeff[self.opposite] -= 256 * w
                elif action == "SUB":
                    r, w = map(int, fields)
                    check(0 <= r < self.count and w >= 0)
                    self.coeff[self.T[r]] += w
                    self.coeff[self.Q[r]] -= w
                else:
                    check(action == "SOS")
                    k, i, b = map(int, fields)
                    g = groups.setdefault(i, {})
                    check(k not in g)
                    g[k] = [list(map(int, next(f).split())) for _ in range(b)]
        for i, b in groups.items():
            self.squares(i, b)
        constant = self.coeff[0]
        errors = sum(max(0, w) for w in self.coeff[1:-1])
        print("Constant", constant, "error", errors, "total", constant + errors)
        check(constant + errors < 0)
        print("Cross-check passed")


if __name__ == "__main__":
    Model().verify()
