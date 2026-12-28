"""Second check using coordinate matrices, NumPy, SciPy and python-flint."""

from itertools import product, permutations, combinations
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from fractions import Fraction
from flint import fmpz_mat

root = Path(__file__).parent
n = 61440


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


def roots():
    E = np.eye(16, dtype=np.int16)
    q = [
        2 * (s * E[i] + t * E[j])
        for i, j in combinations(range(16), 2)
        for s, t in product((-1, 1), repeat=2)
    ]
    parts = [np.array(q)]
    w = np.array(list(product((-1, 1), repeat=8)), np.int16)
    w = w[w.sum(1) % 4 == 0]
    for h in range(1, 16):
        for b in (0, 1):
            t = np.zeros((len(w), 16), np.int16)
            t[:, [j for j in range(16) if (j & h).bit_count() % 2 == b]] = w
            parts.append(t)
    return np.vstack(parts)


v = np.vstack([shell(), roots()])
bound = n
n = len(v)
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
    for line in (root / "trees.txt").read_text().splitlines():
        count, *data = map(int, line.split())
        yield np.array(data).reshape(count, 2)


class Anchor:
    def __init__(self, x, start, all_points, g, words):
        h = subgroup(g, all_points, x, next(words))
        self.color, self.r, self.u, self.perm, self.path = pairs = coordinates(h)
        check(len(self.r) == (22 if x == 0 else 15))
        self.cells = []
        for r in self.r:
            k = subgroup(h, pairs, r, next(words))
            check((v[x] @ k == 4 * v[x]).all())
            self.cells.append(partition(action(k)))
        self.x = x
        self.off = start + np.cumsum([0] + [len(r) for c, r in self.cells])
        self.cell = np.vstack([c for c, r in self.cells])
        self.y = np.repeat(self.r, np.diff(self.off))
        self.z = np.concatenate([r for c, r in self.cells])
        print("Anchor", x, "blocks", len(self.r), "triples", len(self.y), flush=True)


class Model:
    def __init__(self):
        g = generators()
        a = coordinates(g)
        self.t = a[2]
        check(list(a[1]) == [0, bound])
        it = trees()
        self.blocks = [Anchor(0, 0, a, g, it)]
        self.blocks.append(Anchor(bound, len(self.blocks[0].y), a, g, it))
        self.count = self.blocks[1].off[-1].item()
        check(self.count == 10798)
        self.representatives()
        self.denom = 0

    def label(self, x, y, z):
        y = image((self.t[x] @ v[y, :, None])[:, :, 0])
        z = image((self.t[x] @ v[z, :, None])[:, :, 0])
        result = np.empty_like(x)
        for j, g in enumerate(self.blocks):
            I = np.flatnonzero((x >= bound) == j)
            if not len(I):
                continue
            w = image((g.u[y[I]] @ v[z[I], :, None])[:, :, 0])
            r = g.color[y[I]]
            result[I] = g.off[r] + g.cell[r, w]
        return result

    def representatives(self):
        y, z = [np.concatenate([getattr(g, k) for g in self.blocks]) for k in ["y", "z"]]
        x = np.concatenate([np.full_like(g.y, g.x) for g in self.blocks])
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
        Q = np.where((y == x) | (y == neg[x]), triple(x, neg[x], z), Q)
        Q = np.where((z == x) | (z == neg[x]) | (y == z), triple(x, neg[x], y), Q)
        self.pair = self.label(y, y, z)
        self.left = self.label(x, x, y)
        self.coeff = np.zeros(2 * self.count + 1, dtype=object)
        # Compare triples in translated coordinates. For each translation
        # verify the actual vectors by looking up both displaced sites.
        row, col = [], []
        N = (v * v).sum(1)
        for i in np.unique(T[~bad]):
            a, b = v[y[i]] - v[x[i]], v[z[i]] - v[x[i]]
            mask = np.ones(n, dtype=bool)
            for u in [a, b]:
                if not u.any():
                    continue
                q = N + 2 * (v @ u) + u @ u
                mask &= (q == 8) | (q == 12)
            r = np.flatnonzero(mask)
            for j in range(0, len(r), 2048):
                ix = r[j : j + 2048]
                k = self.label(ix, image(4 * (v[ix] + a)), image(4 * (v[ix] + b)))
                check(not bad[k].any())
                js = np.unique(T[k]).tolist()
                row.extend([i] * len(js))
                col.extend(js)
        links = coo_matrix((np.ones(len(row)), (row, col)), shape=(self.count, self.count))
        groups = connected_components(links, directed=False)[1]
        rep = np.unique(groups, return_index=True)[1]
        name = np.r_[rep[groups], self.count + np.arange(self.count)]
        self.T = np.where(bad, -1, name[T])
        self.Q = np.where(bad | extra, -1, name[Q])
        check(self.T[0] == 0 and len(set(self.T) - {-1}) == 1015)
        print(
            "Nonzero triples",
            len(set(self.T) - {-1}),
            "paired",
            len(set(self.Q) - set(self.T)),
            flush=True,
        )

    def variance(self, u):
        for a, b in (u[:2], u[2:]):
            weights = np.where(np.arange(n) < bound, a, b).astype(object)
            self.denom += (a * bound + b * (n - bound)) ** 2
            for g in self.blocks:
                m = bound if g.x == 0 else n - bound
                # In each pair block the first cell need not contain y.
                ids = self.T[self.left[g.off[:-1]]]
                w = int(weights[g.x]) * m
                np.add.at(self.coeff, ids, w * weights[g.r] * np.bincount(g.color).astype(object))

    def squares(self, a, i, blocks):
        g = self.blocks[a]
        c, r = g.cells[i]
        m = np.bincount(c)
        gram, totals = {}, {}
        for k, rows in blocks.items():
            B = fmpz_mat(rows)
            check(B.ncols() == len(r))
            gram[k] = B.transpose() * B
            totals[k] = np.zeros(self.count, dtype=object)
        for j, y in enumerate(r):
            u = g.color[y]
            # Forward transport all second arguments from the pair representative.
            perm = np.arange(n)
            for letter in g.path[y]:
                perm = g.perm[letter, perm]
            check(perm[g.r[u]] == y)
            cls = g.cell[u]
            sl = slice(g.off[u], g.off[u + 1])
            right = c[perm]
            for k, A in gram.items():
                values = np.array([int(A[j, l]) * int(m[j]) for l in range(len(r))], dtype=object)
                np.add.at(totals[k][sl], cls, values[right])
        for k, w in totals.items():
            if k == 0 or k == 1:
                np.add.at(self.coeff, self.T if k == 0 else self.T[self.pair], w)
                np.add.at(self.coeff, self.Q if k == 0 else self.T, -w)
            else:
                check(k in [2, 3])
                np.add.at(self.coeff, self.Q if k == 2 else self.T, w)
        print("Verified", a, i, "cells", len(r), flush=True)

    def verify(self, path=root, finish=None, target=Fraction(111, 100)):
        groups = {}
        with (path / "certificate.txt").open() as f:
            while True:
                action, *fields = next(f).split()
                if action == "END":
                    break
                if action == "COV":
                    self.variance(list(map(int, fields)))
                elif action in ["SUB", "CAP"]:
                    j, t = map(int, fields)
                    check(0 <= j < self.count and t >= 0)
                    self.coeff[self.T[j] if action == "SUB" else self.T[self.left[j]]] += t
                    self.coeff[self.Q[j] if action == "SUB" else self.T[j]] -= t
                else:
                    check(action == "SOS")
                    a, k, i, b = map(int, fields)
                    g = groups.setdefault((a, i), {})
                    check(k not in g)
                    g[k] = [list(map(int, next(f).split())) for _ in range(b)]
        for (a, i), b in groups.items():
            self.squares(a, i, b)
        if finish is not None:
            finish(self)
        constant = self.coeff[0]
        errors = sum(max(0, w) for w in self.coeff[1:-1])
        upper = constant + errors
        print("Constant", constant, "error", errors, "total", upper)
        check(self.denom > 0 and upper > 0)
        ratio = Fraction(256 * upper, self.denom + upper)
        print("Vacancy coefficient", self.denom)
        print("Relative density", ratio, "=", float(ratio))
        check(ratio < target)
        print("Cross-check passed")


if __name__ == "__main__":
    Model().verify()
