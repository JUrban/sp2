from weights import *


def block(n, S, alpha, W):
    t = tm()
    data = []
    sizes = []
    codes = []
    off = 0
    Id = []
    Dest = []
    p = 0
    for r in range(n, -1, -1):
        T = Weights(r, 3, alpha[:9])
        codes.append(T.code + np.multiply(np.int64(n - r), alpha[9]))
        for ix, U, o in T.L:
            data.append((p, p + ix.size, U))
            p += ix.size
            Id.append(ix.ravel() + off)
            Dest.append(o.ravel() + off)
        sizes += T.sizes
        off += len(T.code)
    print("decomposed", len(sizes), len(data), sum(m**3 for m in sizes), tm() - t, flush=True)
    src = inverse(alpha[W].sum(1), np.concatenate(codes))[np.concatenate(Id)]
    dst = np.concatenate(Dest)
    assert np.all(np.sort(dst) == np.arange(len(W)))
    assert np.all(np.sort(src) == np.arange(len(W)))
    F = S[src].tocsr()

    # batched matrix products in the sorting of the ordered weights
    def transform(A, direct):
        if direct:
            X = F @ A.T
        else:
            X = A.T[dst].copy(order="C")
        out = np.empty_like(X)
        for st, en, U in data:
            z = U.shape[0]
            V = U.T if direct else U
            Y = out[st:en].reshape(-1, z, 2)
            np.matmul(V, X[st:en].reshape(-1, z, 2), out=Y)
        if direct:
            H = np.empty_like(out)
            H[dst] = out
            return H.T
        return (F.T @ out).T

    return lambda v: transform(v, True), lambda v: transform(v, False), sizes


if __name__ == "__main__":
    from powdr import *

    s = Power(16, 1, 4)
    D = Move(s, 10000)
    t = tm()
    Y = D.start()
    for _ in range(3):
        start = tm()
        q = s.fw(Y)
        mid = tm()
        u = s.bw(q)
        fin = tm()
        print("fw", mid - start, "bw", fin - mid, "err", np.max(abs(u - Y)), flush=True)
    print("project", D.project(Y, True), tm() - t)
    print("err", np.max(abs(D.affine(Y, 0) - Y)), tm() - t)
    print("affine", np.max(abs(D.affine(Y, 2000) - Y)), tm() - t)
