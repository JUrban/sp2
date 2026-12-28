from powdr import *
from scheme import kron


def prep(k, n):
    X, item = local(k)
    d = len(X)
    alpha = multiplier(d)
    W = multisets(n, d)
    mult = orbit_sizes(W)
    if n == 1:
        F = sparse.csr_matrix(X)
        sizes = item["dims"]
    else:
        S = sym_power(X, W, alpha, mult)
        code, sizes, J = combine(n, item["dims"], alpha)
        idx = inverse(alpha[W].sum(1), code)
        F = J @ S[idx]
        F.sort_indices()
    return F, sizes, W, item, mult


def generic(L):
    d = [x.shape[0] for x in L]

    def make(M):
        def unitary(V):
            z = V.reshape((-1, *d))
            for i, X in enumerate(M[::-1]):
                axis = len(M) - i
                p = z.swapaxes(0, axis)
                u = (X @ p.reshape(X.shape[0], -1)).reshape(p.shape)
                z = u.swapaxes(0, axis)
            return z.reshape(V.shape)

        return unitary

    return make(L), make([u.T.tocsr() for u in L])


def config(s):
    t = tm()
    forms = []
    changes = [[] for _ in range(6)]
    for k, n in s.parts:
        F, sizes, W, item, mult = prep(k, n)
        typ = item["types"]
        rank = {tuple(u): i for i, u in enumerate(typ)}
        url = multiplier(len(typ))
        a = url[W].sum(1)
        for j, p in enumerate(permutations(range(3))):
            ii = np.array([rank[tuple(u[list(p)])] for u in typ])
            changes[j].append(inverse(a, url[ii][W].sum(1)))
        w = item["w"][W].prod(1) * mult
        Q = multisets(n, k + 2)
        alpha = multiplier(k + 2)
        z = alpha[Q].sum(1)
        Y = np.stack([inverse(z, alpha[typ[:, i]][W].sum(1)) for i in range(3)], axis=1)
        forms.append((F, sizes, w, Q, Y))
    F, L, w, q, y = zip(*forms)
    s.fw, s.bw = generic(F)
    lay, sizes = tensor_layout(L)
    s.set_layout(sizes)
    s.layout = lay[s.layout]
    s.N = 2 ** sum((k + 1) * n for k, n in s.parts)
    s.w = kron(w)
    s.size = len(s.w)
    s.X = []
    s.q = np.array([np.concatenate(x) for x in product(*q)])
    s.n = len(s.q)
    s.blocks = np.repeat(*zip(*s.parts))
    s.cost = np.where(s.q > s.blocks, s.blocks / 4, s.q).sum(1)
    s.isok = s.cost >= 4

    def merge(y):
        m = y[0].astype(np.int32)
        for i, b in enumerate(y[1:], 1):
            m = (m[:, None, ...] * (int(b.max()) + 1) + b.astype(np.int32)).reshape(
                -1, *m.shape[1:]
            )
        return m

    s.T = merge(y)
    s.cnt = np.bincount(s.T[:, 2], weights=s.w) / s.N
    assert s.cnt[0] == 1
    s.valid = s.isok[s.T].all(1)
    low = merge(changes[0])
    for x in changes[1:]:
        np.minimum(low, merge(x), out=low)
    s.index = np.where(low == np.arange(s.size))[0]
    s.no = len(s.index)
    v = np.empty(s.size, np.int32)
    v[s.index] = np.arange(s.no)
    s.orbit = v[low]
    s.norb = np.bincount(s.orbit)
    s.active = s.valid[s.index]
    assert np.all(s.w == s.w[s.index[s.orbit]])
    assert np.all(np.sort(s.T, axis=1) == np.sort(s.T[s.index[s.orbit]], axis=1))
    print(
        "multiple",
        s.parts,
        "types",
        s.n,
        s.size,
        s.no,
        sum(s.active),
        "dims",
        s.dims[:4],
        "eig",
        sum(x**3 for x in sizes),
        "setup",
        round(tm() - t, 2),
        flush=True,
    )


class Multi(Power):
    def __init__(self, m):
        self.parts = list(Counter(m).items())
        config(self)


if __name__ == "__main__":
    s = Multi([int(k) for k in sys.argv[1]])
    g = float(sys.argv[2])
    step = float(sys.argv[3])
    D = Move(s, g)
    P = D.start()
    print(
        "tests",
        D.project(P, True),
        D.project(D.project(P), True),
        np.max(abs(D.affine(P, 0) - P)),
        flush=True,
    )
    D.iterate(int(sys.argv[4]), step, 1.7, log=30, out="part" + sys.argv[1])
