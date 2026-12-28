"""Coordinate replay of the five orbit calculation with exact Gram products."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import sys
import numpy as np
from flint import fmpz_mat
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

root = Path(__file__).parent
sys.path.insert(0, str(root.parent / "mean"))
from cross import Model, check, generators, unit, v, image


def shell():
    # Coordinates are doubled. For an eight-element support of odd entries,
    # use either two signed units off the support or one large odd entry.
    e = np.eye(16, dtype=np.int16)
    yield 4 * e
    yield -4 * e
    signs = np.array(list(product([-2, 2], repeat=4)), dtype=np.int16)
    for positions in combinations(range(16), 4):
        w = np.zeros((16, 16), dtype=np.int16)
        w[:, positions] = signs
        yield w
    w = np.array(list(product([-1, 1], repeat=16)), dtype=np.int16)
    yield w[w.sum(1) % 4 == 0]
    axis = np.eye(8, dtype=np.int16)
    pairs = np.array(
        [
            a * axis[i] + b * axis[j]
            for i, j in combinations(range(8), 2)
            for a, b in product([-2, 2], repeat=2)
        ]
    )
    s = np.array(list(product([-1, 1], repeat=8)), dtype=np.int16)
    for h in range(1, 16):
        for b in (0, 1):
            ix = [k for k in range(16) if (k & h).bit_count() % 2 == b]
            iy = [k for k in range(16) if k not in ix]
            x = np.zeros((len(pairs), 128, 16), dtype=np.int16)
            x[:, :, ix] = s[s.sum(1) % 4 == 0]
            x[:, :, iy] = pairs[:, None, :]
            yield x.reshape((-1, 16))
            w = np.zeros((8, 128, 16), dtype=np.int16)
            w[:, :, ix] = s[s.sum(1) % 4 == 2] * (1 + 2 * axis[:, None, :])
            yield w.reshape((-1, 16))


def fifth():
    signs = np.array(list(product([-1, 1], repeat=8)), dtype=np.int16)
    ev = signs[signs.sum(1) % 4 == 0]
    odd = signs[signs.sum(1) % 4 != 0]
    e = np.eye(8, dtype=np.int16)
    steps = np.vstack((2 * e, -2 * e))
    three = np.array(
        [
            a * e[i] + b * e[j] + c * e[k]
            for i, j, k in combinations(range(8), 3)
            for a, b, c in product([-2, 2], repeat=3)
        ]
    )
    for h in range(1, 16):
        for b in [0, 1]:
            ix = [j for j in range(16) if (h & j).bit_count() % 2 == b]
            iy = [j for j in range(16) if j not in ix]
            x = np.zeros((len(three), 128, 16), dtype=np.int16)
            x[:, :, ix] = odd
            x[:, :, iy] = three[:, None, :]
            yield x.reshape((-1, 16))
            w = np.zeros((16, 8, 128, 16), dtype=np.int16)
            w[:, :, :, ix] = ev * (1 + 2 * e[:, None, :])
            w[:, :, :, iy] = steps[:, None, None, :]
            yield w.reshape((-1, 16))


V = np.vstack([v, *shell(), *fifth()])
N = len(V)
off = np.array([0, 89, 144, 192, 475, 949])
L = off[-1].item()
check(N == 2800320 and (V.sum(1) % 4 == 0).all())
check(((V[len(v) : 588480] ** 2).sum(1) == 16).all())
check(((V[588480:] ** 2).sum(1) == 20).all())
code = 9 ** np.arange(16, dtype=np.int64)
order = np.argsort(V @ code)
key = V[order] @ code
check((np.diff(key) > 0).all())


def lookup(x):
    j = order[np.searchsorted(key, x @ code)]
    check(np.array_equal(V[j], x))
    return j


def perm(m):
    check(np.array_equal(m @ m.T, 4 * unit))
    w = V @ m
    check((w % 4 == 0).all())
    return lookup(w // 4).astype(np.int32)


def atlas(roots):
    g = generators()
    p = np.stack([perm(k) for k in g])
    tr = np.zeros((N, 16, 16), dtype=np.int16)
    parent = np.full((N, 2), -1, dtype=np.int32)
    color = np.full(N, -1, dtype=np.int32)
    for k, i in enumerate(roots):
        check(color[i] < 0)
        tr[i] = unit
        color[i] = k
        queue = [i]
        for x in queue:
            for j, y in enumerate(p[:, x]):
                if color[y] >= 0:
                    check(color[y] == k)
                    continue
                q = tr[x] @ g[j]
                check((q % 4 == 0).all())
                tr[y] = q // 4
                color[y] = k
                parent[y] = x, j
                queue.append(y)
    check(list(np.bincount(color)) == [61440, 4320, 4320, 518400, 2211840])
    check(np.array_equal((V[roots[color], None, :] @ tr)[:, 0, :], 4 * V))
    print("Five orbits", np.bincount(color), flush=True)
    return g, p, tr, color, parent


def cells(i, root, g, p, tr, color, stream, offset):
    nloop = int(next(stream))
    check(nloop == 18)
    rows = []
    for _ in range(nloop):
        w = list(map(int, next(stream).split()))
        x = lookup(np.array(w[:-1]))
        j = w[-1]
        check(color[x] == i and 0 <= j < 5)
        h = tr[x] @ g[j] @ tr[p[j, x]].T
        check((h % 16 == 0).all())
        m = h // 16
        check((V[root] @ m == 4 * V[root]).all())
        rows.append(perm(m))
    b = coo_matrix(
        (
            np.ones(nloop * N, dtype=np.int16),
            (np.tile(np.arange(N, dtype=np.int32), nloop), np.concatenate(rows)),
        ),
        shape=(N, N),
    )
    num, c = connected_components(b, directed=False)
    check(int(next(stream)) == num == off[i + 1] - off[i])
    a = np.stack([np.array(list(map(int, next(stream).split()))) for _ in range(num)])
    r = lookup(a[:, :16])
    check(len(np.unique(c[r])) == num)
    name = np.empty(num, dtype=np.int32)
    name[c[r]] = offset + np.arange(num)
    print("Cells", i, num, flush=True)
    return name[c], r, a[:, -1]


def records(stream, model):
    b = {}
    local = 0
    while True:
        action, *fields = next(stream).split()
        if action == "END":
            break
        i, *fields = map(int, fields)
        if action == "LOCAL":
            check(0 <= i <= 1)
            j, h = fields
            check(0 <= j < len(model.blocks[i].cells) and h > 0)
            model.squares(i, j, {3: [list(map(int, next(stream).split())) for _ in range(h)]})
            local += h
        else:
            check(action in ("OCC", "VAC") and i in (3, 4) and (i, action) not in b)
            (h,) = fields
            B = fmpz_mat([list(map(int, next(stream).split())) for _ in range(h)])
            check(h > 0 and B.ncols() == 1 + off[i + 1] - off[i])
            b[i, action] = B.transpose() * B
    print("Local squares", local, flush=True)
    return b


class Geometry:
    def __init__(self, stream, model):
        self.roots = r = lookup(
            np.stack([np.array(list(map(int, next(stream).split()))) for _ in range(5)])
        )
        g, self.p, self.tr, self.color, self.parent = atlas(r)
        data = [cells(i, r[i], g, self.p, self.tr, self.color, stream, off[i]) for i in range(5)]
        self.index = np.stack([u[0] for u in data])
        self.rep = rep = np.concatenate([u[1] for u in data])
        link = np.concatenate([u[2] for u in data])
        x = r[np.repeat(np.arange(5), np.diff(off))]
        check((self.labels(x, rep) == np.arange(L)).all())
        rev = self.labels(rep, x)
        check((rev[rev] == np.arange(L)).all())
        self.first = x
        ok = link >= 0
        check(ok.sum() == 314 and (ok[rev] == ok).all())
        xs = np.concatenate([np.full_like(z.y, z.x) for z in model.blocks])
        ys = np.concatenate([z.y for z in model.blocks])
        zs = np.concatenate([z.z for z in model.blocks])
        q = link[ok]
        u = lookup(v[ys[q]] - v[xs[q]])
        w = lookup(v[zs[q]] - v[xs[q]])
        check((self.labels(u, w) == np.flatnonzero(ok)).all())
        check((model.T[link[ok]] == model.T[link[rev[ok]]]).all())
        # Coefficients use the first model.count slots for short triples,
        # the next L for unlinked occupied triples and L more for pairs.
        # The last slot is the zero variable.
        cut = model.count
        cknown = (self.color[x] >= 2) & (self.color[rep] >= 2)
        self.C = np.where(
            ok, model.T[link], np.where(cknown, cut + np.minimum(rev, np.arange(L)), -1)
        )
        nmove = int(next(stream))
        steps = np.array([list(map(int, next(stream).split())) for _ in range(nmove)])
        h, j = steps[:, :2].T
        u = steps[:, 2:]
        w = u + V[rep[h]] - V[x[h]]
        check((self.labels(lookup(u), lookup(w)) == j).all())
        diag = np.flatnonzero(x == rep)
        check(len(diag) == 5)
        row = np.r_[np.arange(L), diag, h]
        col = np.r_[rev, np.full(5, diag[0]), j]
        adj = coo_matrix((np.ones(len(row), dtype=np.int32), (row, col)), shape=(L, L))
        count, z = connected_components(adj, directed=False)
        y = np.arange(count) + cut + L
        short = (self.color[x] < 2) & (self.color[rep] < 2)
        r1 = image(4 * V[x[short]])
        r2 = image(4 * V[rep[short]])
        known = model.T[model.label(r1, r1, r2)]
        y[z[short]] = known
        self.P = y[z]
        check((self.P[short] == known).all() and (self.P[diag] == 0).all())
        check((self.C[rev] == self.C).all())
        check((self.C[~cknown] == -1).all())
        self.D = self.labels(self.roots, self.roots)
        check(len(set(self.C[self.C >= cut])) == 232 and len(set(self.P[self.P >= cut])) == 55)
        print("Translations", nmove, "triple links", ok.sum(), flush=True)

    def labels(self, x, y):
        u = (self.tr[x] @ V[y, :, None])[:, :, 0]
        check((u % 4 == 0).all())
        return self.index[self.color[x], lookup(u // 4)]

    def add(self, i, blocks, total):
        lo, hi = off[i : i + 2]
        width = int(hi - lo)
        c = self.index[i] - lo
        size = np.bincount(c)
        occ = blocks[i, "OCC"]
        vac = blocks[i, "VAC"]
        u = occ - vac
        total[0] += int(occ[0, 0])
        triple = np.zeros(L, dtype=object)
        pair = np.zeros(L, dtype=object)
        allsites = np.arange(N, dtype=np.int32)
        for j, x in enumerate(self.rep[lo:hi]):
            m = int(size[j])
            t = self.color[x]
            total[0] += 2 * m * int(vac[0, j + 1])
            total[self.C[self.D[t]]] += 2 * m * int(u[0, j + 1])
            # Move the second argument forward by the path from the root to x.
            z = x
            path = []
            while self.parent[z, 0] >= 0:
                z, k = self.parent[z]
                path.append(k)
            check(z == self.roots[t])
            p = allsites
            for k in reversed(path):
                p = self.p[k, p]
            check(p[z] == x)
            table = np.bincount(width * self.index[t] + c[p], minlength=L * width)
            at = np.flatnonzero(table)
            r, l = np.divmod(at, width)
            values = table[at].astype(object)
            for gram, coef in [(u, triple), (vac, pair)]:
                row = np.array([m * int(gram[j + 1, k + 1]) for k in range(width)], dtype=object)
                np.add.at(coef, r, values * row[l])
            if (j + 1) % 100 == 0:
                print("Summed", j + 1, "of", width, flush=True)
        np.add.at(total, self.C, triple)
        np.add.at(total, self.P, pair)
        return int(vac[0, 0])


def verify():
    model = Model()
    with (root / "certificate.txt").open() as stream:
        blocks = records(stream, model)
    with (root / "cells.txt").open() as stream:
        g = Geometry(stream, model)
    total = np.zeros(model.count + 2 * L + 1, dtype=object)
    total[: model.count] = model.coeff[: model.count]
    check(not model.coeff[model.count : -1].any())
    vacancy = sum(g.add(i, blocks, total) for i in [3, 4])
    error = sum(max(0, x) for x in total[1:-1])
    upper = total[0] + error
    print("Constant", total[0], "positive coefficients", int((total[1:-1] > 0).sum()))
    print("Error", error, "upper", upper)
    print("Vacancy", vacancy)
    check(vacancy > 0 and upper < 0)
    ratio = Fraction(256 * vacancy, vacancy - upper)
    print("Relative density", ratio, "=", float(ratio))
    check(ratio < Fraction(1033, 1000))
    print("Cross-check passed")


if __name__ == "__main__":
    verify()
