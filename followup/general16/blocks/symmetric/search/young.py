from weights import *
from sym import multisets, orbit_sizes, tensor_layout, local
from collections import Counter


@lru_cache(None)
def rank_dim(n, d):
    return [s[: s.index(0)] if 0 in s else s for s in parts(n, d)]


def tableaux(l, d):
    def ok(T):
        for i in range(len(T) - 1):
            if any(a >= b for a, b in zip(T[i], T[i + 1])):
                return False
        return True

    return [a for a in product(*(combinations_with_replacement(range(d), r) for r in l)) if ok(a)]


def rows(t):
    return [sum(r, ()) for r in product(*(sorted(set(permutations(a))) for a in t))]


def cols(l):
    n = sum(l)
    offset = np.cumsum([0] + list(l))
    columns = [tuple(int(offset[i] + j) for i, a in enumerate(l) if a > j) for j in range(l[0])]
    for p in product(*(permutations(c) for c in columns)):
        v = list(range(n))
        for c, r in zip(columns, p):
            for i, j in zip(c, r):
                v[i] = j
        yield tuple(v), (-1) ** sum(v[i] > v[j] for i, j in combinations(range(n), 2))


def term_rows(l, d):
    V = tableaux(l, d)
    n = sum(l)
    maps = list(cols(l))
    A = []
    B = []
    S = []
    for i, t in enumerate(V):
        C = Counter()
        for v in rows(t):
            A.append((i, v))
            for p, s in maps:
                C[tuple(v[j] for j in p)] += s
        for a, b in C.items():
            if b:
                B.append((i, a))
                S.append(b)
    return A, B, S, len(V)


@lru_cache(None)
def entries(n, d):
    u = multisets(n, d * d)
    idx = np.zeros(d ** (2 * n), np.int32)
    b = d ** (2 * np.arange(n))
    ids = np.arange(len(u))
    for p in permutations(range(n)):
        idx[u[:, p] @ b] = ids
    X = []
    dims = []
    for l in rank_dim(n, d):
        A, B, S, size = term_rows(l, d)
        av = np.array([i for i, v in A])
        bv = np.array([i for i, v in B])
        a = np.array([v for i, v in A]) @ b * d
        c = np.array([v for i, v in B]) @ b
        z = []
        for i in range(0, len(a), 300):
            sel = slice(i, i + 300)
            C = idx[(a[sel, None] + c)].ravel()
            Y = (av[sel, None] * size + bv).ravel()
            Z = np.tile(S, len(a[sel]))
            Q = sparse.csr_matrix((Z, (C, Y)), shape=(len(u), size**2))
            Q.eliminate_zeros()
            z.append(Q)
        R = sum(z)
        R.eliminate_zeros()
        X.append(R)
        dims.append(size)
    M = sparse.hstack(X, format="csr")
    assert M.shape == (len(u), len(u))
    return M, dims, u


@lru_cache(None)
def rev(n, d):
    from scipy.sparse.csgraph import connected_components

    M, ds, u = entries(n, d)
    # components determined by row and column multiplicities
    a = np.stack(
        [(u // d == i).sum(1) for i in range(d)] + [(u % d == i).sum(1) for i in range(d)], axis=1
    )
    w = 5 ** np.arange(2 * d)
    code = a @ w
    K = M.tocsc()
    ck = code[K.indices[K.indptr[:-1]]]
    mat = M.tocoo()
    assert np.all(code[mat.row] == ck[mat.col])
    I = np.argsort(code)
    J = np.argsort(ck)
    assert np.all(code[I] == ck[J])
    M = M[J[:0]] if False else M[I][:, J].tocoo()
    parts, ct = np.unique(code, return_counts=True)
    ops = []
    r = []
    c = []
    z = []
    offsets = np.cumsum([0] + ct.tolist())
    loc = np.repeat(offsets[:-1], ct)
    hi = np.repeat(ct, ct)
    for h in sorted(set(ct)):
        ix = np.where(ct == h)[0]
        use = hi[M.row] == h
        rr = M.row[use]
        cc = M.col[use]
        temp = np.zeros((len(ix), h, h))
        temp[np.searchsorted(offsets[ix], loc[rr]), rr - loc[rr], cc - loc[rr]] = M.data[use]
        inverse = np.linalg.inv(temp)
        k, s, t = np.where(abs(inverse) > 1e-12)
        r.append(J[offsets[ix[k]] + s])
        c.append(I[offsets[ix[k]] + t])
        z.append(inverse[k, s, t])
    return sparse.csr_matrix(
        (np.concatenate(z), (np.concatenate(r), np.concatenate(c))), shape=M.shape
    )


def combine_y(n, dims, alpha):
    start = np.cumsum([0] + [k * k for k in dims])
    I = []
    codes = []
    sizes = []
    for a in comps(n, len(dims)):
        code = np.array([0], np.int64)
        blocks = []
        U = sparse.eye(1, format="csr")
        for i, k in enumerate(dims):
            if not a[i]:
                continue
            _, D, W = entries(a[i], k)
            add = alpha[start[i] : start[i + 1]][W].sum(1)
            code = (code[:, None] + add).ravel()
            U = sparse.kron(U, rev(a[i], k), format="csr")
            blocks.append(D)
        codes.append(code)
        rows, M = tensor_layout(blocks)
        I.append(U[rows])
        sizes.extend(M)
    return np.concatenate(codes), sizes, sparse.block_diag(I, format="csr")


if __name__ == "__main__":
    for n, d in [(4, 6), (4, 3), (2, 6)]:
        t = tm()
        T, D, W = entries(n, d)
        print(n, d, T.shape, D, T.nnz, tm() - t, flush=True)
        U = rev(n, d)
        print("rev", U.nnz, abs(U @ T - sparse.eye(len(W))).max(), tm() - t, flush=True)
