from schur import *


def extension(m):
    # For each permutation of the weight, subscript positions of the sorted weight
    return np.argsort(-np.array(perms(m)), axis=1, kind="stable")


class Weights:
    def __init__(self, n, d, seed):
        self.n = n
        self.d = d
        if n == 0:
            self.code = np.array([0], np.int64)
            self.sizes = [1]
            self.L = [(np.zeros((1, 1), np.int32), np.ones((1, 1)), np.zeros((1, 1), np.int32))]
            return
        T = Transform(n, d)
        sel = np.array(seed).reshape(d, d)
        self.sizes = T.sizes
        offsets = np.cumsum([0] + [z * z for z in T.sizes])
        slots = {label: i for i, label in enumerate(T.weights)}
        L = []
        codes = []
        o = 0
        for (m, k), U in T.mats.items():
            a, b = extension(m), extension(k)
            ar, br = len(a), len(b)
            row = sel[a[:, None, :, None], b[None, :, None, :]].reshape(-1, d * d)
            tab = np.array(tables(m, k), np.int64)
            K = row @ tab.T
            mper = perms(m)
            kper = perms(k)
            idx = []
            for l in T.weights:
                D = T.dim[l]
                if m not in D or k not in D:
                    continue
                R = slots[l]
                p, q = D[m], D[k]
                ai = np.array([T.start[l, z] for z in mper])
                bi = np.array([T.start[l, z] for z in kper])
                row0 = (ai[:, None] + np.arange(p))[:, None, :, None] * T.sizes[R]
                col0 = (bi[:, None] + np.arange(q))[None, :, None, :]
                idx.append((offsets[R] + row0 + col0).reshape(ar * br, -1))
            out = np.concatenate(idx, axis=1)
            assert out.shape == K.shape
            L.append(
                (np.arange(o, o + K.size, dtype=np.int32).reshape(K.shape), U, out.astype(np.int32))
            )
            o += K.size
            codes.append(K.ravel())
        self.code = np.concatenate(codes)
        self.L = L
        assert np.all(np.sort(np.concatenate([t[2].ravel() for t in L])) == np.arange(o))
        tables.cache_clear()

    def matrix(self):
        I, J, V = [], [], []
        for idx, U, out in self.L:
            i, j = np.where(np.abs(U) > 1e-12)
            I.append(out[:, j].ravel())
            J.append(idx[:, i].ravel())
            V.append(np.tile(U[i, j], len(idx)))
        return sparse.csr_matrix(
            (np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(len(self.code),) * 2
        )


def multiplier(size):
    return np.random.default_rng(140223).integers(-(2**62), 2**62, size=size, dtype=np.int64)


def inverse(x, y):
    idx = np.argsort(x)
    a = idx[np.searchsorted(x[idx], y)]
    assert np.all(x[a] == y)
    return a


if __name__ == "__main__":
    for n, d in [(4, 6), (4, 3), (12, 3), (16, 3)]:
        t = tm()
        T = Weights(n, d, multiplier(d * d))
        ss = 0
        for idx, U, out in T.L:
            ss += len(idx) * U.size
        print(n, d, len(T.code), len(T.L), ss, tm() - t, flush=True)
        assert len(np.unique(T.code)) == len(T.code)
        if n < 12:
            print(T.matrix().nnz)
