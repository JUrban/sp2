"""S4-invariant distributions of four unit vectors and their marginals."""

from itertools import permutations
import numpy as np
from supports import Tri, smat, ix, off, g

grids = {
    147: [0.5, 0.25, 0.1375, 0.0, -0.25, -0.50, -0.75],
    157: [0.5, 0.25, 0.120, 0.0, -0.25, -0.50, -0.75],
    107: [0.5, 0.25, 0.125, 0.0, -0.25, -0.50, -0.75],
    117: [0.5, 0.25, 0.143, 0.0, -0.25, -0.50, -0.75],
    127: [0.5, 0.25, 0.1875, 0.0, -0.25, -0.50, -0.75],
    137: [0.5, 0.25, 0.125, 0.0, -0.25, -0.50, -0.751],
    176: [0.5, 0.245, 0.060, -0.143, -0.356, -0.605],
    186: [0.5, 0.246, 0.068, -0.151, -0.357, -0.599],
    196: [0.5, 0.235, 0.058, -0.168, -0.363, -0.594],
    57: [0.5, 0.233, 0.091, -0.097, -0.276, -0.432, -0.628],
    166: [0.5, 0.232584, 0.038933, -0.190380, -0.369652, -0.593227],
    47: [0.5, 0.232584, 0.038933, -0.190380, -0.369652, -0.593227, -0.746],
    146: [0.5, 0.217847, 0.008666, -0.202397, -0.398963, -0.615135],
    156: [0.5, 0.222226, 0.016914, -0.201267, -0.398700, -0.613550],
    136: [0.5, 0.213192, -0.004352, -0.202849, -0.402230, -0.622261],
    116: [0.5, 0.207831, -0.019115, -0.203195, -0.400988, -0.623645],
    126: [0.5, 0.212511, -0.006441, -0.202983, -0.402688, -0.623346],
    96: [0.5, 0.250910, 0.073018, -0.158565, -0.340182, -0.584180],
    106: [0.5, 0.249479, 0.080371, -0.155696, -0.350316, -0.585701],
    17: [0.5, 0.249479, 0.080371, -0.155696, -0.350316, -0.585701, -0.747],
    27: [0.5, 0.20588, -0.034995, -0.202614, -0.386608, -0.623692, -0.814],
    37: [0.5, 0.282, 0.134, -0.05, -0.228, -0.406, -0.621],
    66: [0.5, 0.247242, 0.076543, -0.158593, -0.358641, -0.592441],
    76: [0.5, 0.251290, 0.098657, -0.133304, -0.355313, -0.599559],
    86: [0.5, 0.25, 0.0625, -0.16, -0.36, -0.6],
    56: [0.5, 0.207977, -0.028086, -0.206231, -0.393403, -0.626385],
    36: [0.5, 0.205200, -0.037695, -0.201357, -0.383522, -0.622879],
    46: [0.5, 0.205880, -0.034995, -0.202614, -0.386608, -0.623692],
    5: [0.5, 0.204140, -0.057077, -0.310601, -0.586269],
    6: [0.5, 0.197401, -0.051552, -0.188546, -0.372546, -0.608310],
    16: [0.5, 0.217624, 0.114911, -0.113593, -0.355321, -0.603832],
    26: [0.5, 0.203256, -0.056469, -0.306003, -0.568818, -0.652018],
    7: [0.5, 0.220361, 0.155132, -0.090301, -0.194225, -0.381324, -0.617074],
    8: [0.5, 0.207469, 0.170567, -0.076581, -0.174022, -0.367978, -0.58833, -0.728332],
}
edges = ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3))
actions = np.array(
    [[edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges] for p in permutations(range(4))]
)


def tri_num(m):
    return m * (m + 1) // 2


def reduce(t, a, b, c, d, s):
    # project to perpendicular of the first edge
    g = 1 - t * t
    r = g - a * a - b * b + 2 * t * a * b
    v = g - c * c - d * d + 2 * t * c * d
    h = g * s - a * c - b * d + t * (a * d + b * c)
    return h / np.sqrt(np.maximum(r * v, 1e-60))


class Array:
    def __init__(self, t, d=18, e=12, threshold=0.995, cut=0.9999):
        t = np.array(t)
        self.t = t
        m = len(t)
        self.m = m
        self.tri = R = Tri(t, d, e, threshold)
        # enumerate labelled tetrahedra with valid three-faces
        I = np.full((m, m, m), -1, dtype=int)
        for i, j, k in permutations(range(3)):
            I[tuple(R.V[:, [i, j, k]].T)] = np.arange(len(R.V))
        cnt = np.bincount(I[I >= 0])
        self.I = I
        self.cnt = cnt
        v = np.indices((m,) * 6, dtype=np.int16).reshape(6, -1).T
        a, b, c, d, e, f = v.T
        v = v[(I[a, b, c] >= 0) & (I[a, d, e] >= 0) & (I[f, b, d] >= 0) & (I[f, c, e] >= 0)]
        # filter on all six projections
        norm = np.zeros(len(v))
        dot = t[v.T]
        for j in np.unique(actions[:, 0]):
            p = actions[actions[:, 0] == j][0]
            norm = np.maximum(norm, np.abs(reduce(*dot[p])))
        v = v[norm < cut]
        factor = m ** np.arange(5, -1, -1)
        canon = np.min([v @ factor[p] for p in actions], axis=0)
        code, loc, cnt4 = np.unique(canon, return_inverse=True, return_counts=True)
        self.rep = (code[:, None] // factor[None]) % m
        self.cnt4 = cnt4
        self.v = v
        self.loc = loc
        self.w = 1.0 / cnt4[loc]
        self.kt = len(R.V)
        self.kq = len(code)
        self.VT = I[tuple(v[:, :3].T)]
        self.L = smat(self.VT, loc, self.w, (self.kt, self.kq))
        assert np.allclose(self.L.sum(axis=0), 1.0)
        self.TQ = smat(np.arange(len(v)), loc, self.w, (len(v), len(code)))
        self.up = reduce(*t[v.T])

    def anchor(self, e):
        """Yield projected blocks for the two characters of the edge exchange.
        Matrices act on the total probabilities of triangle and tetrahedron types.
        """
        m = self.m
        R = self.tri
        v = self.v
        H = g(self.up, e, 14)
        for a in range(m):
            S = np.flatnonzero(v[:, 0] == a)
            i, j, k, l = v[S, 1:5].T
            for sign in (1, -1):
                J = self.I[a]
                x, y = np.nonzero(np.triu(J >= 0, k=int(sign < 0)))
                n = len(x)
                ids = J[x, y]
                rows = np.full_like(J, -1)
                rows[x, y] = rows[y, x] = np.arange(n)
                # diagonal term unchanged in the orthonormal symmetry bases
                D = smat(
                    ix(np.arange(n), np.arange(n)), ids, 1.0 / self.cnt[ids], (tri_num(n), self.kt)
                )
                u = rows[i, j]
                w = rows[k, l]
                active = (u >= 0) & (w >= 0)
                c = self.w[S] * off(i, j) * off(k, l) * off(u, w)
                if sign < 0:
                    c *= np.where((i > j) ^ (k > l), -1, 1)
                L = S[active]
                r = ix(u, w)[active]
                c = c[active]
                for h in range(e + 1):
                    A = smat(r, self.loc[L], c * H[h, L], (tri_num(n), self.kq))
                    A.eliminate_zeros()
                    yield (a, sign, h), n, D, A

    def marginal(self, q):
        t = self.L @ q
        return self.tri.lo @ t, t

    def summary(self):
        print(
            "sizes",
            self.m,
            self.kt,
            self.kq,
            "labelled",
            len(self.v),
            "max projection",
            max(abs(self.up)),
            flush=True,
        )
