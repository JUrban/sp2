"""A simultaneous SDP screen on vacant grid sites. All estimates are numerical."""

import numpy as np
from ew import e8, blocks
import cvxpy as cp
from itertools import product
from scipy import sparse
import sys


def dominant(v, g):
    v = v.copy()
    while min(w := g @ v) < 0:
        i = w.argmin()
        v[i] -= w[i]
    return tuple(map(int, w))


class Joint:
    def __init__(self):
        H, rep, N, trans, Q, v, g = e8()
        B = blocks(H, rep, N, trans, Q)
        diff = [dominant(v[i] - v[j], g) for i, j in rep]
        sizes = np.array([1, 240, 2160, 6720])
        pairs = []
        keys = {}
        idx = []
        f = []
        types = []
        ips = []
        orbit = []
        ns = []
        nt = []
        for i, j in product(range(len(N)), repeat=2):
            a, b, x = Q[:, i]
            c, d, y = Q[:, j]
            s, t = a + c, b + d
            if max(s, t) > 3:
                continue
            r = s + t - x - y
            # The (0,0) site stands for a constant.
            if r != 0 and r < 4 and min(s, t) > 0:
                continue
            key = min((i, j), (j, i), (trans[i], trans[j]), (trans[j], trans[i]))
            keys.setdefault(key, len(keys))
            pairs.append((i, j))
            idx.append(keys[key])
            types.append((s, t, r))
            ips.append((a, c, b, d, x, y))
            f.append(np.sqrt(float(sizes[a] * sizes[b]) * sizes[c] * sizes[d] / (N[i] * N[j])))
            orbit.append(tuple(sorted((diff[i], diff[j]))))
            ns.append(sizes[a] * sizes[c])
            nt.append(sizes[b] * sizes[d])
        print("orbitals left", len(pairs), len(keys), len(set(orbit)))
        l, r = np.array(pairs).T
        self.n = len(keys)
        self.s, self.t, self.h = np.array(types).T
        self.ns, self.nt = np.array(ns), np.array(nt)
        self.ips = np.array(ips)
        self.idx = np.array(idx)
        self.scale = np.sqrt(self.ns * self.nt) / np.square(f)
        self.obs = orbit
        self.diag = {}
        for i, (a, c, b, d, x, y) in enumerate(ips):
            if self.h[i] == 0:
                self.diag[(a, c)] = idx[i]
        self.origin = self.diag[0, 0]
        self.agg = sparse.csr_matrix(
            (np.ones(len(l)), (np.arange(len(l)), idx)), shape=(len(l), self.n)
        )
        self.w = sparse.diags(np.sqrt(self.ns * self.nt)) @ self.agg
        self.cnt = np.array(
            [self.w.toarray()[(self.s == s) & (self.h == 0)].sum(axis=0) for s in range(4)]
        )
        self.e = {}
        for s, t in product(range(4), repeat=2):
            self.e[s, t] = self.w.toarray()[(self.s == s) & (self.t == t)].sum(axis=0)
        self.bl = []
        for i, (f1, ta, U) in enumerate(B):
            for f2, tb, V in B[i:]:
                keep = np.array(
                    [
                        (a, b)
                        for a, b in product(range(len(ta)), range(len(tb)))
                        if ta[a] + tb[b] <= 3
                    ]
                )
                if not len(keep):
                    continue
                u, w = keep.T
                d = len(keep)
                A = U[u][:, u][:, :, l] * V[w][:, w][:, :, r] * np.array(f)
                # The constant block has larger row sums.
                if f1 == f2 == 1:
                    rho = 1 / np.sqrt(1 + sizes[ta[u]] * sizes[tb[w]] / 4096)
                    A *= rho[:, None, None] * rho[None, :, None]
                A[abs(A) < 1e-10] = 0
                A = A.reshape(d * d, len(l), order="F")
                C = sparse.csr_matrix(A) @ self.agg
                self.bl.append((d, C))
        print("blocks", len(self.bl), max(d for d, C in self.bl))

    def event(self, first=None, second=None):
        s, t, h, idx = self.s, self.t, self.h, self.idx
        bad = set()
        if first == 0:
            bad.update(idx[s == 1])
        if first == 1:
            bad.update(idx[(s == 1) & (t == 1) & (h != 0)])
        if first == 2:
            bad.update(idx[(s == 2) | ((s == 1) & (t == 3) & (h != 4))])
        if second == 0:
            bad.update(idx[s == 2])
        good = sorted(set(range(self.n)) - bad)
        x = cp.Variable(len(good), nonneg=True)
        a = sparse.eye(self.n, format="csr")[:, good] @ x
        c = []
        for d, A in self.bl:
            B = A[:, good]
            nz = np.unique(B.nonzero()[0] % d)
            if len(nz) == 0:
                continue
            if len(nz) < d:
                B = B[(nz[:, None] + d * nz[None, :]).ravel(order="F")]
                d = len(nz)
            c.append(cp.reshape(B @ x, (d, d), order="F") >> 0)
        for i in np.flatnonzero((s != 0) & (t == 0)):
            aa, cc = self.ips[i, :2]
            if aa > cc or idx[i] in bad:
                continue
            c.append(a[idx[i]] == a[self.diag[aa, cc]] * np.sqrt(self.ns[i]) / 64)
        # m characters on one shell produce m times the constant.
        for shell, m in [(1, first), (2, second)]:
            if not m:
                continue
            c.append(self.cnt[shell] @ a / 4096 == m * a[self.origin])
            for aa in range(4):
                for cc in range(4 - aa):
                    if aa + cc == 0 or aa > cc or self.diag[aa, cc] in bad:
                        continue
                    p = (self.ips[:, 0] == aa) & (self.ips[:, 1] == cc) & (t == shell)
                    z = self.w[p].toarray().sum(axis=0)
                    c.append((z / (self.ns[p][0] * m)) @ a == a[self.diag[aa, cc]])
        caps = [0, 2, 8 if first == 1 else 32, 671]
        for j in range(1, 4):
            for k in range(1, 4):
                c.append(self.e[k, j] @ a / (caps[j] * 4096) <= self.cnt[k] @ a / 4096)
        return a, c

    def solve(self, events, even=False):
        c = []
        runs = []
        for ev in events:
            a, d = self.event(*ev)
            runs.append(a)
            c.extend(d)
        x = sum(runs)
        # Couple to the same difference correlations throughout.
        by = {}
        for i, h in enumerate(self.h):
            if min(self.s[i], self.t[i]) == 0:
                continue
            t = self.idx[i]
            if h == 0:
                c.append(x[t] == 1)
            elif even and h % 2:
                c.append(x[t] == 0)
            else:
                by.setdefault(self.obs[i], {})[t] = self.scale[i]
        for key, z in by.items():
            ref = max(z, key=z.get)
            for e in z:
                if ref != e:
                    c.append(x[e] == (z[e] / z[ref]) * x[ref])
            c.append(x[ref] <= z[ref])
        print("constraints", len(c))
        prob = cp.Problem(cp.Minimize(x[self.origin]), c)
        v = prob.solve(solver="CLARABEL")
        print(
            "joint",
            events[:3],
            len(events),
            even,
            v,
            prob.status,
            "BW factor",
            4096 / (1 + 4096 * v),
        )
        for ev, a in zip(events, runs):
            if a.value is not None and a.value[self.origin] > 1e-6:
                m = (self.cnt @ a.value)[1:] / (4096 * a.value[self.origin])
                print(
                    "case",
                    ev,
                    round(a.value[self.origin], 6),
                    np.round(m, 3),
                    "charge",
                    round(m @ [116, 16, 1], 3),
                )
        return x.value


if __name__ == "__main__":
    J = Joint()
    for ev in [[(None,)], [(0,), (1,), (2,)]]:
        for even in [True, False]:
            J.solve(ev, even)
