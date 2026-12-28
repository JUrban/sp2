"""Coordinate replay of contact information with exact Gram products."""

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
from cross import Model, check, generators, unit, v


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


V = np.vstack(list(shell()))
N = len(V)
check(N == 522720 and ((V * V).sum(1) == 16).all() and (V.sum(1) % 4 == 0).all())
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
                queue.append(y)
    check(list(np.bincount(color)) == [4320, 518400])
    check(np.array_equal((V[roots[color], None, :] @ tr)[:, 0, :], 4 * V))
    return g, p, tr, color


def cells(i, root, g, p, tr, color, stream, offset):
    nloop = int(next(stream))
    check(nloop == 28)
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
    check(int(next(stream)) == num == [24, 117][i])
    a = np.stack([np.array(list(map(int, next(stream).split()))) for _ in range(num)])
    r = lookup(a[:, :16])
    check(len(np.unique(c[r])) == num)
    name = np.empty(num, dtype=np.int32)
    name[c[r]] = offset + np.arange(num)
    print("Contact cells", i, num, flush=True)
    return name[c], r, a[:, -1]


def verify(model):
    with (root / "cells.txt").open() as stream:
        roots = lookup(np.stack([np.array(list(map(int, next(stream).split()))) for _ in range(2)]))
        g, p, tr, color = atlas(roots)
        a, b = [cells(i, roots[i], g, p, tr, color, stream, 24 * i) for i in [0, 1]]
    index = np.stack([a[0], b[0]])
    rep = np.r_[a[1], b[1]]
    link = np.r_[a[2], b[2]]

    def labels(x, y):
        u = (tr[x] @ V[y, :, None])[:, :, 0]
        check((u % 4 == 0).all())
        return index[color[x], lookup(u // 4)]

    i = np.arange(141)
    mark = roots[(i >= 24).astype(int)]
    check((labels(mark, rep) == i).all())
    rev = labels(rep, mark)
    check((rev[rev] == i).all())
    valid = link >= 0
    check(valid.sum() == 83 and (valid[rev] == valid).all())
    xs = np.concatenate([np.full_like(z.y, z.x) for z in model.blocks])
    ys = np.concatenate([z.y for z in model.blocks])
    zs = np.concatenate([z.z for z in model.blocks])
    q = link[valid]
    shella = lookup(v[ys[q]] - v[xs[q]])
    shellb = lookup(v[zs[q]] - v[xs[q]])
    check((labels(shella, shellb) == i[valid]).all())
    check((model.T[link[valid]] == model.T[link[rev[valid]]]).all())
    with (root / "squares.txt").open() as stream:
        m = int(next(stream))
        B = fmpz_mat([list(map(int, next(stream).split())) for _ in range(m)])
    check(B.ncols() == 117)
    gram = B.transpose() * B
    coeff = np.zeros(141, dtype=object)
    c = index[1] - 24
    mass = np.bincount(c)
    for j, x in enumerate(rep[24:]):
        # Reverse transport the entire contact sphere with a coordinate matrix.
        u = index[color[x], perm(tr[x].T)]
        table = np.bincount(117 * u + c, minlength=117 * 141).reshape((141, 117))
        row = np.array([int(gram[j, l]) * int(mass[j]) for l in range(117)], dtype=object)
        coeff += table.astype(object) @ row
    left = np.zeros_like(coeff)
    np.add.at(left, np.minimum(i, rev), coeff)
    error = sum(max(0, x) for x in left[~valid])
    np.add.at(model.coeff, model.T[link[valid]], left[valid])
    model.coeff[0] += error
    print("Contact squares", m, "positive unlinked error", error, flush=True)


if __name__ == "__main__":
    Model().verify(root, verify, Fraction(131, 125))
