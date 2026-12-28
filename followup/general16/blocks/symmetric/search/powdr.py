from sym import *
from drl import DR
from collections import Counter
import os


class Power:
    def __init__(self, n=4, k=4, threshold=4, skip=False):
        self.blocks = k * np.ones(n, int)
        self.k = k
        self.length = n
        t = tm()
        X, item = local(k)
        d = len(X)
        self.item = item
        alpha = multiplier(d)
        W = multisets(n, d)
        self.W = W
        self.alpha = alpha
        mult = orbit_sizes(W)
        if os.environ.get("DEBUG"):
            print("built", len(W), tm() - t, flush=True)
        self.size = len(W)
        self.X = []
        if not skip:
            S = sym_power(X, W, alpha, mult) if k != 1 else hadamard(W, alpha, mult)
            if os.environ.get("DEBUG"):
                print("sym", len(W), S.nnz, tm() - t, flush=True)
            if n > 9 and k == 1:
                from big import block

                self.fw, self.bw, sizes = block(n, S, alpha, W)
            else:
                codes, sizes, J = combine(n, item["dims"], alpha)
                idx = inverse(alpha[W].sum(1), codes)
                F = J @ S[idx]
                F.sort_indices()
                self.F = F
                self.fw = lambda y: (F @ y.T).T
                self.bw = lambda y: (F.T @ y.T).T
            self.set_layout(sizes)
            if os.environ.get("DEBUG"):
                print("layout", len(sizes), max(sizes), tm() - t, flush=True)
        self.N = 2 ** ((k + 1) * n)
        self.w = mult.astype(float) * item["w"][W].astype(float).prod(1)
        self.q = multisets(n, k + 2)
        self.n = len(self.q)
        self.cost = np.where(self.q > k, k / 4, self.q).sum(1)
        self.isok = self.cost >= threshold
        typ = item["types"]
        T = []
        pa = multiplier(k + 2)
        Y = pa[self.q].sum(1)
        assert len(np.unique(Y)) == len(Y)
        for i in range(3):
            T.append(inverse(Y, (pa[typ[:, i]][W]).sum(1)))
        self.T = np.array(T, np.int32).T.copy()
        self.cnt = np.bincount(self.T[:, 2], weights=self.w) / self.N
        assert self.cnt.sum() == self.N and self.cnt[0] == 1
        self.valid = self.isok[self.T].all(1)
        rank = {tuple(u): i for i, u in enumerate(typ)}
        perm = np.array([[rank[tuple(u[list(a)])] for u in typ] for a in permutations(range(3))])
        Q = alpha[W].sum(1)
        assert len(np.unique(Q)) == len(Q)
        for p in perm[1:]:
            np.minimum(Q, alpha[p][W].sum(1), out=Q)
        self.orbits, self.index, self.orbit, self.norb = np.unique(
            Q, return_index=True, return_inverse=True, return_counts=True
        )
        self.no = len(self.orbits)
        self.orbit = self.orbit.astype("int32")
        self.active = self.valid[self.index]
        assert np.all(self.w == self.w[self.index[self.orbit]])
        assert np.all(np.sort(self.T, axis=1) == np.sort(self.T[self.index[self.orbit]], axis=1))
        print(
            "power",
            n,
            k,
            "types",
            self.n,
            len(W),
            self.no,
            sum(self.active),
            "setup",
            round(tm() - t, 2),
            flush=True,
        )

    def set_layout(self, sizes):
        ofs = np.cumsum([0] + [z * z for z in sizes])
        self.dims = sorted(Counter(sizes).items(), reverse=True)
        self.layout = np.concatenate(
            [
                np.arange(ofs[t], ofs[t + 1], dtype=np.int32)
                for t in np.argsort(-np.array(sizes), kind="stable")
            ]
        )


class Move(DR):
    def unitary(self, L):
        return self.s.bw if hasattr(self, "fw") else self.s.fw

    def iterate(self, n=100, step=200, rel=1.6, log=20, out="dd", V=None):
        if V is None:
            V = self.start()
        start = tm()
        odd = (self.s.cost % 2 != 0) * self.count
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
                    round(self.x @ odd, 4),
                    flush=True,
                )
                np.savez(out, x=self.x, V=V, g=self.g, step=step, obj=obj)


if __name__ == "__main__":
    s = Power(*map(int, sys.argv[1:4]))
    g = float(sys.argv[4])
    step = float(sys.argv[5])
    D = Move(s, g)
    P = D.start()
    print(
        "tests",
        D.project(P, True),
        D.project(D.project(P), True),
        np.max(abs(D.affine(P, 0) - P)),
        flush=True,
    )
    D.iterate(int(sys.argv[6]), step, 1.7, out=sys.argv[7])
