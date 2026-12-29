from block import *

ordr = ([0, 1, 4, 5, 7, 11, 14, 13, 9], [7, 0, 17, 9, 14, 4, 6, 5, 21, 11, 1, 13, 19, 16])[mode]


def modes():
    seen = set()
    want = {}
    for i in ordr:
        f = np.load(f"mode{mode}-" + str(i) + ".npz")
        l = []
        for k in range(len(f.files) // 3):
            e = float(f["e" + str(k)])
            if e in seen:
                continue
            seen.add(e)
            l.append(k)
        want[i] = l
    return want


def run(i):
    ks = modes()[i]
    if not ks:
        return
    f = np.load(f"mode{mode}-" + str(i) + ".npz")
    A, L, n, j, B = load(i)
    g = []
    for k in ks:
        V = f["V" + str(k)]
        z = f["z" + str(k)]
        W = np.zeros((len(z), len(z), N))
        g.append((V, z, W))
    # For each ordered source shell, one sparse multiplication per block.
    for u in range(q):
        y = np.where(j == u)[0]
        r0 = off[u]
        r1 = off[u + 1]
        grp = []
        for V, z, W in g:
            b = np.where(z == u)[0]
            if len(b):
                grp.append((V, z, W, b))
        if not grp:
            continue
        Q = A[y]
        yy = np.repeat(np.arange(len(y)), np.diff(Q.indptr))
        zz = Q.indices // N
        h = Q.indices % N - r0
        assert h.min() >= 0 and h.max() < r1 - r0
        val = Q.data * np.sqrt(B[y[yy]] / B[zz])
        F = sp.coo_matrix((val, (h, yy * n + zz)), shape=(r1 - r0, len(y) * n)).tocsr()
        for V, z, W, b in grp:
            J = W[b]
            for o in range(q):
                c = np.where(z == o)[0]
                if not len(c):
                    continue
                ix = np.where(j == o)[0]
                P = np.kron(V[np.ix_(y, b)], V[np.ix_(ix, c)])
                rr = np.where(ijk[1, r0:r1] == o)[0]
                if not len(rr):
                    continue
                # one matrix contraction for every r in (u,o)
                mat = F[rr].tocoo()
                K = mat.col // n * len(ix) + np.searchsorted(ix, mat.col % n)
                G = sp.csr_matrix((mat.data, (mat.row, K)), shape=(len(rr), len(ix) * len(y)))
                t = G @ P
                W[np.ix_(b, c, rr + r0)] = t.T.reshape(len(b), len(c), len(rr))
    acc = {}
    for k, (V, z, W) in zip(ks, g):
        err = abs(W - W.transpose(1, 0, 2)[:, :, adj]).max()
        print("mode", i, k, len(z), "err", err, "nnz", np.sum(abs(W) > 1e-10), flush=True)
        W[abs(W) < 1e-10] = 0
        acc["W" + str(k)] = W
        acc["z" + str(k)] = z
    np.savez_compressed(f"acc{mode}-" + str(i), **acc)


if __name__ == "__main__":
    want = modes()
    if len(sys.argv) > 2:
        for arg in sys.argv[2:]:
            run(int(arg))
    else:
        ss = 0
        for i, ks in want.items():
            f = np.load(f"mode{mode}-" + str(i) + ".npz")
            z = [len(f["z" + str(k)]) for k in ks]
            print(i, ks, z)
            ss += sum(t * t for t in z)
        print("sum", ss)
