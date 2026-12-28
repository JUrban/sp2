from scheme import *


class DR:
    def __init__(self, s, g):
        self.s = s
        self.g = g
        # prepare tensor transform in C-order
        self.X = s.X
        self.w = np.sqrt(s.w)
        self.iw = 1 / self.w
        self.K = np.empty_like(s.layout)
        self.K[s.layout] = np.arange(len(s.layout))
        self.fw = self.unitary(s.X)
        self.bw = self.unitary([x.T for x in s.X])
        self.T = s.T
        valid = s.valid
        self.kx, self.ky, self.kz = np.min(s.T, axis=1) == 0, None, None
        rep = s.T[self.kx]
        self.diag = np.max(rep, axis=1)
        self.pair = s.T[:, 2]
        self.idx = np.where(valid)[0]
        self.ix = s.orbit[valid]
        self.iu = self.pair[valid]
        self.weight = s.w[valid] / s.cnt[self.iu]
        self.norb = np.maximum(s.norb, 1)
        self.x = np.zeros(s.n)
        self.x[0] = 1.0
        self.mi = np.where(s.isok)[0]
        self.G = s.N - 1 + 3 * g * g
        self.count = s.cnt
        self.sq = s.w / s.cnt[self.pair]
        self.occ = s.orbit
        self.repzero = np.where(self.kx & (self.pair == 0))[0]
        assert len(self.repzero) == s.n
        self.reg = np.max(s.T[self.repzero], axis=1)
        self.map = 0

    def unitary(self, L):
        a, b, c = [len(m) for m in L]
        W = [np.ascontiguousarray(m) for m in L]

        # last dimension first
        def fun(U):
            v = U.reshape(-1, c) @ W[2].T
            v = W[1] @ v.reshape(-1, b, c)
            v = W[0] @ v.reshape(-1, a, b * c)
            return v.reshape(U.shape)

        return fun

    def project(self, Y, measure=False):
        s = self.s
        V = Y[:, s.layout].T.copy()
        loss = 0
        bad = 0
        off = 0
        for m, h in s.dims:
            A = V[off : off + m * m * h].reshape(h, m, m, 2).transpose(3, 0, 1, 2)
            assert np.shares_memory(A, V)
            off += m * m * h
            if m == 1:
                loss += np.sum(np.minimum(0, A) ** 2)
                bad = min(bad, A.min())
                np.maximum(A, 0, out=A)
                continue
            ev, B = np.linalg.eigh(A)
            loss += np.sum(np.minimum(0, ev) ** 2)
            bad = min(bad, ev.min())
            np.maximum(ev, 0, out=ev)
            A[:] = (B * ev[..., None, :]) @ B.swapaxes(-1, -2)
        if measure:
            return loss**0.5, bad
        return V[self.K].T

    def extract(self, Y):
        V = self.bw(Y) * self.iw
        V[0] /= self.g
        return V

    def affine(self, Y, step, x=None):
        s = self.s
        g = self.g
        d = s.n
        w = s.w
        a, b = self.extract(Y)
        # LS of p to a, x minus p to b. repeated vertices fixed by x
        # Given x, average over the six symmetries.
        project = np.bincount(self.diag, weights=a[self.kx], minlength=d) * g * g
        project[self.reg] += 1 - b[self.repzero]
        t = np.bincount(self.pair, weights=self.sq * b, minlength=d)
        t -= np.bincount(self.pair[self.kx], weights=b[self.kx], minlength=d)
        base = project + t + step
        # each valid nondegenerate unordered triple has this value before nonnegativity
        y0 = g * g * a[self.idx] - b[self.idx]
        x = self.x
        for _ in range(3):
            p = np.bincount(self.ix, weights=y0 + x[self.iu], minlength=s.no) / (
                (g * g + 1) * self.norb
            )
            np.maximum(p, 0, out=p)
            delta = np.bincount(self.iu, weights=self.weight * p[self.ix], minlength=d)
            x[self.mi] = (base[self.mi] + delta[self.mi]) / self.G
            x[self.mi] = np.maximum(x[self.mi], 0.0)
        A = p[self.occ]
        A[self.kx] = x[self.diag]
        C = np.stack([g * A, x[self.pair] - A])
        return self.fw(C * self.w)

    def start(self, x=None):
        if x is None:
            x = self.s.isok * float(4096 / self.s.N)
            x[0] = 1
        self.x[:] = x
        p = np.zeros_like(self.w)
        p[self.idx] = np.prod(x[self.T[self.idx]], axis=1) ** (2 / 3)
        p[self.kx] = x[self.diag]
        return self.fw(np.stack([self.g * p, x[self.pair] - p]) * self.w)

    def iterate(self, n=100, step=200, rel=1.6, log=10, out="dr", V=None):
        if V is None:
            V = self.start()
        start = tm()
        for i in range(n):
            U = self.affine(V, step)
            Z = self.project(2 * U - V)
            delta = Z - U
            V += rel * delta
            if i % log == 0 or i in [1, 2, 5, n - 1]:
                obj = self.x @ self.count
                norm = np.sum(delta**2) ** 0.5
                print(
                    i,
                    round(tm() - start, 2),
                    round(obj, 7),
                    round(norm, 6),
                    round(np.sum(U**2) ** 0.5, 2),
                    round(self.x.max(), 3),
                    flush=True,
                )
                np.savez(out, x=self.x, V=V, g=self.g, step=step, obj=obj)


if __name__ == "__main__":
    s = Scheme()
    g = float(sys.argv[1])
    D = DR(s, g)
    step = float(sys.argv[2])
    n = int(sys.argv[3])
    D.iterate(n, step, log=max(10, n // 50), out=sys.argv[4])
