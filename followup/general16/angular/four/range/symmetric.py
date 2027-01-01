"""Coordinates for permutation-invariant four-point moment conditions.

The nodes are unisolvent interpolation nodes only. In particular their weights
are free in sign and their Gram matrices are not required to be feasible.
"""

import os
from functools import lru_cache
from itertools import combinations, permutations

import numpy as np
from blocks import actions
from scipy import sparse
from scipy.special import eval_gegenbauer

# Actions on vertices, edges and the three pairs of opposite edges.
elements = np.array(list(permutations(range(4))))


def standard(perms):
    n = perms.shape[1]
    E = np.eye(n)
    H = np.linalg.qr((E[1:] - E[0]).T)[0]
    return np.einsum("ij,pjk,kl->pil", H.T, E[perms].transpose(0, 2, 1), H)


one = np.ones((24, 1, 1))
three = standard(elements)
sign = np.round(np.linalg.det(three))[:, None, None]
two = standard(np.minimum(actions[:, :3], 5 - actions[:, :3]))
irreps = {"1": one, "sgn": sign, "2": two, "3": three, "3s": three * sign}


def heads(k, n=6):
    if n == 1:
        yield (k,)
        return
    for i in range(k + 1):
        for v in heads(k - i, n - 1):
            yield (i, *v)


@lru_cache(maxsize=32)
def leaders(d):
    """One multi-index for each orbit with total degree at most d."""
    v = np.array([a for k in range(d + 1) for a in heads(k)], dtype=np.int16)
    factor = (d + 1) ** np.arange(5, -1, -1)
    h = v @ factor
    ok = np.ones(len(h), bool)
    for p in actions:
        ok &= v @ factor[p] >= h
    return v[ok]


def leja(d, shape=3.0, left=-0.94, right=0.5):
    """Distinct rational nodes with spacing influenced by dimension."""
    if raw := os.getenv("NODES"):
        return np.array([float(x) for x in raw.split(",")][: d + 1])
    v = np.arange(round(left * 2000), round(right * 2000) + 1) / 2000
    w = (1 - v * v) ** shape
    seq = []
    for _ in range(d + 1):
        x = v[np.argmax(w)]
        seq.append(x)
        w *= abs(v - x)
    return np.array(seq)


def coordinates(d):
    nodes = leja(d, float(os.getenv("SHAPE", "3.0")), float(os.getenv("LEFT", "-.94")))
    assert len(set(nodes)) == d + 1 and np.all(abs(nodes) < 1)
    return nodes[leaders(d)]


@lru_cache(maxsize=20)
def projection(d):
    """Orthogonal change from product polynomials to representation rows.

    The vector of dimension l attached to a fixed vector h of the stabilizer
    is sqrt(l * orbit_size) times the group average of rho(g) h multiplied
    by the monomial with exponents transported by g.
    """
    starts = leaders(d)
    terms = []
    maps = {key: [] for key in irreps}
    lengths = {key: [0] for key in irreps}
    for v in starts:
        deg = int(v.sum())
        perm = v[np.argsort(actions, axis=1)]
        orbit, ids = np.unique(perm, axis=0, return_index=True)
        stab = np.all(perm == v, axis=1)
        n = len(orbit)
        terms.extend(orbit)
        for key, R in irreps.items():
            l = R.shape[1]
            P = np.mean(R[stab], axis=0)
            s, H = np.linalg.eigh(P)
            H = H[:, s > 0.5]
            mats = np.einsum("abc,cd->dba", R[ids], H) * np.sqrt(l / n)
            maps[key].append(mats.reshape((-1, n)))
            count = H.shape[1]
            for _ in range(len(lengths[key]), deg + 1):
                lengths[key].append(lengths[key][-1])
            lengths[key][-1] += count
    S = {
        key: sparse.block_diag([sparse.coo_matrix(A) for A in L], format="csr")
        for key, L in maps.items()
    }
    for A in S.values():
        A.data[abs(A.data) < 1.0e-14] = 0.0
        A.eliminate_zeros()
    U = sparse.vstack(list(S.values()))
    assert U.shape[0] == U.shape[1] == len(terms)
    assert sparse.linalg.norm(U.T @ U - sparse.eye(len(terms))) < 1.0e-10
    return np.array(terms), S, lengths


def univariate(x, h):
    """Orthonormal polynomials in the one-edge marginal of independent points."""
    x = np.asarray(x)
    g = np.ones((h + 1,) + x.shape)
    norm = 1.0
    for k in range(1, h + 1):
        norm *= (k + 13) / k
        g[k] = eval_gegenbauer(k, 7, x) / np.sqrt(norm * 7 / (7 + k))
    return g


def factors(x, d, batch=128):
    """Return all evaluation vectors at once, grouped by the irrep dimension."""
    terms, S, lengths = projection(d)
    E = {}
    for key in irreps:
        E[key] = np.empty((len(x), lengths[key][-1], irreps[key].shape[1]))
    for off in range(0, len(x), batch):
        X = x[off : off + batch]
        g = univariate(X, d)
        V = np.ones((len(terms), len(X)))
        for j in range(6):
            V *= g[terms[:, j], :, j]
        for key in irreps:
            T = E[key][off : off + batch]
            T[:] = (S[key] @ V).T.reshape(T.shape)
    return E, lengths


def elementary(Z):
    P = [np.ones(len(Z))]
    for x in Z.T:
        P.append(np.zeros(len(x)))
        for j in range(len(P) - 1, 0, -1):
            P[j] += x * P[j - 1]
    return P[1:]


def gramians(x):
    G = np.broadcast_to(np.eye(4), (len(x), 4, 4)).copy()
    i, j = np.triu_indices(4, 1)
    k = [0, 1, 3, 2, 4, 5]
    G[:, i, j] = G[:, j, i] = x[:, k]
    return G


def selectors(x, d, full=True):
    """Degree, name, and values of nonnegative generators on the domain."""
    yield 0, "square", np.ones(len(x))
    G = gramians(x)
    F = np.stack([np.linalg.det(G[:, f][:, :, f]) for f in combinations(range(4), 3)], axis=1)
    L = (1 + x) * (0.5 - x)
    for label, deg, V in [("edge", 2, L), ("face", 3, F)]:
        for i, v in enumerate(elementary(V), 1):
            if deg * i <= d and (i == 1 or full):
                yield deg * i, label + str(i), v
    if d >= 4:
        yield 4, "tet", np.linalg.det(G)


def selftest():
    rng = np.random.default_rng(216)
    for k in ("3", "2", "3s"):
        R = irreps[k]
        for h in range(24):
            for j in range(24):
                p = elements[h][elements[j]]
                l = np.flatnonzero(np.all(elements == p, axis=1))[0]
                assert np.linalg.norm(R[h] @ R[j] - R[l]) < 1.0e-12
    x = rng.uniform(-0.6, 0.5, (5, 6))
    v = x[:, actions].reshape((-1, 6))
    A, _ = factors(v, 5)
    for key, Z in A.items():
        R = irreps[key]
        W = Z.reshape((len(x), 24, Z.shape[1], Z.shape[2]))
        np.testing.assert_allclose(np.einsum("abk,ckl->acbl", W[:, 0], R), W, atol=2.0e-12)
    G = gramians(v).reshape((len(x), 24, 4, 4))
    for j in range(24):
        p = elements[j]
        np.testing.assert_allclose(G[:, 0][:, p][:, :, p], G[:, j])
    for _, _, u in selectors(v, 16):
        W = u.reshape((len(x), 24))
        assert np.allclose(W[:, 0:1], W)
    for d in [6, 8, 10, 12, 14, 16]:
        _, _, leng = projection(d // 2)
        print(d, len(leaders(d)), {k: a[-1] for k, a in leng.items()})
    print("Permutation tests passed")


if __name__ == "__main__":
    selftest()
