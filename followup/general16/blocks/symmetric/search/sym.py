from weights import *
from scheme import pair


def multisets(n, d):
    return np.array(list(combinations_with_replacement(range(d), n)), np.int16)


def orbit_sizes(W):
    n = W.shape[1]
    L = len(W)
    r = np.ones(L, np.int32)
    out = np.full(L, factorial(n), np.int64)
    for i in range(1, n):
        r = 1 + (W[:, i] == W[:, i - 1]) * r
        out //= r
    return out


def sym_power(X, W, alpha, mult):
    n = W.shape[1]
    N = len(W)
    A = alpha[W].sum(1)
    assert len(np.unique(A)) == N
    p = np.count_nonzero(X, axis=1)
    r = np.zeros((len(X), max(p)), np.int32)
    a = np.zeros_like(r, dtype=float)
    for i, x in enumerate(X):
        row = np.flatnonzero(x)
        r[i, : len(row)] = row
        a[i, : len(row)] = x[row]
    I = np.arange(len(W), dtype=np.int32)
    J = np.zeros(N, np.int64)
    z = np.ones(N)
    for i in range(n):
        d = W[I, i]
        m = p[d]
        parent = np.repeat(np.arange(len(I), dtype=np.int32), m)
        k = np.arange(len(parent), dtype=np.int32) - np.repeat(np.cumsum(m, dtype=np.int32) - m, m)
        u = d[parent]
        I = I[parent]
        J = J[parent] + alpha[r[u, k]]
        z = z[parent] * a[u, k]
    C = inverse(A, J)
    z *= np.sqrt(mult[I] / mult[C])
    F = sparse.csr_matrix((z, (I, C)), shape=(N, N))
    F.eliminate_zeros()
    return F


def hadamard(W, alpha, mult):
    # k=1, reordered as the nine matrix entries followed by the singleton
    assert len(alpha) == 10
    A = alpha[W].sum(1)
    nb = (W >= 8).sum(1)
    second = (W == 9).sum(1)
    L = np.repeat(np.arange(len(W), dtype=np.int32), nb + 1)
    i = np.arange(len(L)) - np.repeat(np.cumsum(nb + 1) - (nb + 1), nb + 1)
    j = second[L]
    n = nb[L]
    C = inverse(A, A[L] + (i - j) * (alpha[9] - alpha[8]))
    p = np.zeros((W.shape[1] + 1,) * 3)
    for d in range(W.shape[1] + 1):
        for v, u in product(range(d + 1), repeat=2):
            p[d, v, u] = sum(
                (-1) ** i * comb(v, i) * comb(d - v, u - i) for i in range(u + 1)
            ) * sqrt(comb(d, v) / comb(d, u) / 2**d)
    f = sparse.csr_matrix((p[n, j, i], (L, C)), shape=(len(W),) * 2)
    f.eliminate_zeros()
    return f


def tensor_layout(dims):
    # Kron of flattened blocks to flattened tensor products
    N = prod(sum(z * z for z in v) for v in dims)
    a, b, c = np.array([0]), 0, 0
    sizes = [1]
    U = np.array([0], np.int32)
    for S in dims:
        out = []
        counts = []
        off = 0
        r = sum(z * z for z in S)
        for t in sizes:
            J = U[off : off + t * t].reshape(t, t)
            off += t * t
            k = 0
            for z in S:
                grid = np.arange(k, k + z * z, dtype=np.int32).reshape(z, z)
                out.append((J[:, None, :, None] * r + grid[None, :, None, :]).ravel())
                counts.append(t * z)
                k += z * z
        sizes = counts
        U = np.concatenate(out)
    assert len(U) == N
    return U, sizes


def combine(n, dims, alpha):
    # Make the Schur transformation as a sparse matrix, only for small n.
    start = np.cumsum([0] + [k * k for k in dims])
    cache = {}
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
            if (i, a[i]) not in cache:
                T = Weights(a[i], k, alpha[start[i] : start[i + 1]])
                cache[i, a[i]] = T.code, T.sizes, T.matrix()
            add, S, X = cache[i, a[i]]
            code = (code[:, None] + add).ravel()
            U = sparse.kron(U, X, format="csr")
            blocks.append(S)
        codes.append(code)
        rows, M = tensor_layout(blocks)
        I.append(U[rows])
        sizes.extend(M)
    return np.concatenate(codes), sizes, sparse.block_diag(I, format="csr")


def local(k):
    item = pair(k)
    X = item["X"]
    if k == 1:
        J = [0, 1, 3, 5, 6, 8, 2, 7, 4, 9]
        assert np.allclose(X[:8, J][:, :8], np.eye(8))
        X = X[:, J]
        for field in ["w", "types"]:
            item[field] = item[field][J]
    return X, item


def testsmall(n, k):
    t = tm()
    X, item = local(k)
    d = len(X)
    alpha = multiplier(d)
    W = multisets(n, d)
    mult = orbit_sizes(W)
    S = sym_power(X, W, alpha, mult) if k != 1 else hadamard(W, alpha, mult)
    print("sym", len(W), S.nnz, tm() - t, flush=True)
    codes, sizes, J = combine(n, item["dims"], alpha)
    idx = inverse(alpha[W].sum(1), codes)
    F = J @ S[idx]
    t1 = tm()
    print(
        "shape",
        len(sizes),
        max(sizes),
        sum(z**3 for z in sizes),
        "nnz",
        F.nnz,
        tm() - t,
        flush=True,
    )
    probe = np.random.default_rng(42).standard_normal((len(W), 2))
    print("roundtrip", np.max(abs((F.T @ (F @ probe)) - probe)), tm() - t1, flush=True)
    # shift invariant identity operator
    typ = item["types"]
    Z = (typ[:, 2] == 0) * np.sqrt(item["w"])
    vals = Z[W].prod(1) * np.sqrt(mult)
    I = F @ vals
    err = 0
    off = 0
    for m in sizes:
        L = I[off : off + m * m].reshape(m, m)
        off += m * m
        err = max(err, np.max(abs(L - L[0, 0] * np.eye(m))))
        assert np.min(np.diag(L)) >= 1 - 1.0e-6
    print("identity err", err)
    return F, sizes, W, alpha


if __name__ == "__main__":
    testsmall(int(sys.argv[1]), int(sys.argv[2]))
