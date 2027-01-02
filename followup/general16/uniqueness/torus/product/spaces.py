"""Two copies of the 8-dimensional plus space, translated pair squares."""

from functools import lru_cache
import itertools

import numpy as np

P = np.arange(256)
Q = np.array([((i >> 4) & (i & 15)).bit_count() % 2 for i in P])
H = 1 - 2 * (Q[:, None] ^ Q[None, :] ^ Q[P[:, None] ^ P[None, :]])
pairs = list(itertools.combinations(range(4), 2))
pres = [0, 1, 17]


def tupletype(h, x, y):
    # Ordered (0,h,x,y). Bits 0-5 colors, bits 6-11 equalities, bit 12 dependence
    ans = 4096 * ((h ^ x) == y)
    points = (0, h, x, y)
    for i, (a, b) in enumerate(pairs):
        w = points[a] ^ points[b]
        ans = ans + (Q[w] + 64 * (w == 0)) * (1 << i)
    return ans


@lru_cache(None)
def maptype():
    perms = []
    for p in itertools.permutations(range(4)):
        order = [pairs.index(tuple(sorted((p[i], p[j])))) for i, j in pairs]
        perms.append(order)
    out = {}
    for parts in itertools.product(range(4), repeat=4):
        eq = sum((parts[i] == parts[j]) << s for s, (i, j) in enumerate(pairs))
        # formula for how many distinct entries
        out[eq] = len(set(parts))
    return np.array(perms), out


@lru_cache(None)
def color(a, b):
    # Symmetrize the colors, the order, and the two factors
    if (a & 4032) != (b & 4032) or (a & b & 63):
        return None
    perms, sizes = maptype()
    eq = (a >> 6) & 63
    s = sizes[eq]
    assert s >= 1
    if s < 4:
        ind = [
            i
            for i in range(4)
            if not any((eq >> pairs.index((j, i))) & 1 for j in range(i))
        ]
        k = [pairs.index(e) for e in itertools.combinations(ind, 2)]
        weights = sorted((sum((x >> t) & 1 for t in k) for x in (a, b)))
        return (s, *weights, 0)
    norm = []
    for x, y in [(a, b), (b, a)]:
        rel = (a >> 6) & 63
        labels = np.array(
            [
                (((rel >> r) & 1) * 3) + ((x >> r) & 1) + 2 * ((y >> r) & 1)
                for r in range(6)
            ]
        )
        norm.append(
            (x >> 12, y >> 12, min(labels[perms] @ np.array([4**i for i in range(6)])))
        )
    d, e, v = min(norm)
    return (s, d, e, int(v))


@lru_cache(None)
def relation(h):
    codes = tupletype(h, P[:, None], P[None, :])
    uniq, pos, inv, sizes = np.unique(
        codes, return_index=True, return_inverse=True, return_counts=True
    )
    rel = inv.reshape(256, 256)
    x, y = np.divmod(pos, 256)
    return rel, uniq, sizes, x, y


@lru_cache(None)
def algebra(h):
    rel, uniq, sizes, x, y = relation(h)
    d = len(uniq)
    # m[i,j,k] for matrix product A_i A_j, at the k-th relation
    m = np.stack(
        [
            np.bincount(d * rel[v, :] + rel[:, w], minlength=d**2).reshape(d, d)
            for v, w in zip(x, y)
        ],
        axis=2,
    )
    L = m.transpose(0, 2, 1) * np.sqrt(sizes[None, :, None] / sizes[None, None, :])
    R = m.transpose(1, 2, 0) * np.sqrt(sizes[None, :, None] / sizes[None, None, :])
    tr = rel[y, x]
    assert np.max(abs(L[tr] - L.transpose(0, 2, 1))) < 1e-10
    rng = np.random.default_rng(1284 + h)
    u = np.asarray(rng.normal(size=d))
    v = np.asarray(rng.normal(size=d))
    # Check faithful algebra in one random product
    assert np.max(abs((u[rel] @ v[rel]) - np.einsum("ijk,i,j->k", m, u, v)[rel])) < 1e-9
    B = np.einsum("i,ijk->jk", v / np.sqrt(sizes), R)
    vals, vecs = np.linalg.eigh((B + B.T) / 2)
    groups = np.split(np.arange(d), np.flatnonzero(np.diff(vals) > 1e-8) + 1)
    ret = []
    trace = {}
    for group in groups:
        vs = vecs[:, group]
        a = np.einsum("ijk,ja,kb->iab", L, vs, vs, optimize=True)
        assert (
            np.max(
                abs(np.einsum("ijk,ka->ija", L, vs) - np.einsum("ja,iab->ijb", vs, a))
            )
            < 1e-7
        )
        key = tuple(np.trace(a, axis1=1, axis2=2).round(7))
        trace[key] = trace.get(key, 0) + 1
        if trace[key] == 1:
            ret.append(a)
    assert sum(a.shape[1] ** 2 for a in ret) == d
    return ret


@lru_cache(None)
def coefficients(h, marked=False):
    """A list of local type codes, a coefficient vector per code in the relation algebra."""
    rel, uniq, sizes, x, y = relation(h)
    if marked:
        return uniq, np.eye(len(x), dtype=int)
    # v=(x1,x2), w=(y1,y2), pair gaps 0,v,z,z+w
    codes = tupletype(x[:, None], P[None, :], P[None, :] ^ y[:, None])
    allcodes = np.unique(codes)
    m = np.stack(
        [
            np.bincount(
                np.searchsorted(allcodes, r), weights=H[h], minlength=len(allcodes)
            )
            for r in codes
        ],
        axis=1,
    ).astype(int)
    return allcodes, m


@lru_cache(None)
def blocktype(i, j, marked):
    t1, c1 = coefficients(i, marked)
    t2, c2 = coefficients(j, marked)
    layers = {}
    for a, u in zip(t1, c1):
        for b, v in zip(t2, c2):
            c = color(int(a), int(b))
            if c is not None:
                if c not in layers:
                    layers[c] = np.zeros((u.size, v.size), dtype=int)
                layers[c] += np.outer(u, v)
    return layers


def generate(marked):
    for i, j in itertools.combinations_with_replacement(pres, 2):
        if marked and (not i or (i == 17 and j == 17)):
            continue
        yield i, j, blocktype(i, j, marked)


if __name__ == "__main__":
    for h in pres:
        print(
            h,
            len(relation(h)[2]),
            [a.shape[-1] for a in algebra(h)],
            coefficients(h)[1].shape,
        )
    for marked in [False, True]:
        cmap = set()
        for i, j, layers in generate(marked):
            nz = [c for c in layers if np.any(layers[c])]
            print("marked" if marked else "square", i, j, len(layers), len(nz))
            cmap.update(nz)
        print(len(cmap), [sum(c[0] == k for c in cmap) for k in range(1, 5)])
