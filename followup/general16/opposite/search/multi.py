"""Exploratory symmetric counts of cliques with a matching of prescribed diagonals."""

from fractions import Fraction as F
import numpy as np
from itertools import combinations_with_replacement
from functools import lru_cache
import sys, math, time, os
from scipy import sparse
from scipy.optimize import linprog


@lru_cache(None)
def state(k, edges=()):
    if not edges:
        if k == 0:
            return (None, 16)
        return F(2) + F(2, k), 17 - k
    R, d = state(k, edges[:-1])
    s = edges[-1]
    if R is None:
        return 4 - s / 4, 15
    if R * 4 < s:
        return F(-2), -1
    if R * 4 == s:
        if R == 2:
            return R, d - 1
        return F(-1), d - 2
    return R - (R - 2) ** 2 / (R - s / 4), d - 2


def possible(R, q):
    if R < 0:
        return 0
    if R < 1 or q <= 1:
        return 1 + int(R >= 1 and q == 1)
    if R < 2:
        return int(2 / (2 - R))
    if R == 2:
        return 2 * q
    return 100000


def poly(z, d, n):
    a, b = np.ones_like(z), z
    yield b
    for j in range(2, n + 1):
        a, b = b, ((2 * j + d - 4) * z * b - (j - 1) * a) / (j + d - 3)
        yield b


class LP:
    def __init__(self, dist, order, depth, degree=10, m0=0, cap=6999, fixed=False):
        self.depth = depth
        self.order = order
        self.degree = degree
        self.cap = cap
        self.sc = np.cumprod(
            [1.0, 1.0, 1.0, 480, 95, 36, 19, 12, 8, 6, 5, 4, 3, 2, 2, 1, 1, 1]
        )
        self.keys = {}
        self.info = []
        self.dist = tuple(s for s in dist if s > 4)
        self.fixed = fixed
        self.ineq = []
        self.bounds = []
        self.rr = []
        self.cc = []
        self.vv = []
        self.done = set()
        L = 0
        for r in range(order + 1):
            for E in combinations_with_replacement(self.dist, r):
                for k in range(depth - 2 * r + 1):
                    if k + 2 * r < 2:
                        continue
                    R, q = state(k, E)
                    if q < 0:
                        continue
                    self.keys[k, E] = L
                    self.info.append((k, E, R, q))
                    L += 1
        self.scale = np.array([self.sc[k + 2 * len(E)] for k, E, _, _ in self.info])
        self.ray = {}
        self.init(m0)

    def pair(self, k, E, s):
        if s == 4:
            return self.keys.get((k + 2, E))
        return self.keys.get((k, tuple(sorted(E + (s,)))))

    def add(self, I, C, kind=None):
        row = len(self.ineq)
        y = [(i, x * self.scale[i]) for i, x in zip(I, C) if i is not None and x != 0]
        if not y:
            return
        sc = max(abs(x) for i, x in y)
        self.ineq.append(kind)
        self.rr.extend([row] * len(y))
        self.cc.extend(i for i, _ in y)
        self.vv.extend(x / sc for _, x in y)

    def slope(self, x, m):
        m = int(max(1, m))
        z = x, m
        if z in self.done:
            return 0
        self.done.add(z)
        i, j, K = self.ray[x]
        self.add([i, j] + K, [-m * (m + 1), 2 * m] + [-1] * len(K), ("tangent", x, m))
        return 1

    def init(self, m0):
        for x, (k, E, R, q) in enumerate(self.info):
            m = k + 2 * len(E)
            if m >= self.depth:
                continue
            u = self.keys.get((k + 1, E))
            v = self.keys.get((k + 2, E))
            if u is None:
                continue
            maxi = possible(R, q)
            if maxi < 100000:
                self.add([u, x], [1, -maxi])
            if v is None or maxi <= 1:
                continue
            if len(E) == self.order:
                if maxi < 100000:
                    self.add([v, u], [1, 1 - maxi])
                continue
            if m0 and k == 0:
                continue
            if self.fixed and k == 0:
                continue
            G = [(self.pair(k, E, s), s) for s in (F(4),) + self.dist if s <= 4 * R]
            G = [(i, float(1 - s / (2 * R))) for i, s in G if i is not None]
            J = [i for i, _ in G]
            z = np.array([t for _, t in G])
            if maxi < 100000:
                self.add([u] + J, [1 - maxi] + [1] * len(J), ("upper", x))
            if k > 0 or len(E) > 1:
                self.ray[x] = (x, u, J)
                for a in [1, 2, 4, 8, 15, 30, 70, 130, 270, 510, 600]:
                    if a >= maxi:
                        break
                    self.slope(x, a)
                if self.fixed and k == 1 and len(E) == 0:
                    raise ValueError()
            for j, h in enumerate(poly(z, q, self.degree), 1):
                self.add([u] + J, [-1] + list(-h), ("harmonic", x, j))
        # angular moments for one centre (k=1) and declared contact cap.
        self.J = [self.pair(1, (), s) for s in (F(4),) + self.dist]
        self.J = [i for i in self.J if i is not None]
        c = self.keys[2, ()]
        z = np.array([1 - float(s) / 8 for s in (F(4),) + self.dist if s <= 16])
        for j, h in enumerate(poly(z, 16, self.degree), 1):
            self.add([c] + self.J, [-1] + list(-h), ("star", j))
        self.add([c] + self.J, [1 - self.cap] + [1] * len(self.J), ("cap",))
        self.fbase = c

    def solve(self, target="k", steps=10, detail=False):
        n = len(self.keys)
        obj = np.zeros(n)
        if target == "k":
            obj[self.J[0]] = -1
        else:
            obj[self.J] = -1
        obj *= self.scale / 480
        bounds = [(0, None)] * n
        bounds[self.fbase] = (1.0, 1.0)
        st = time.time()
        for it in range(steps):
            A = sparse.csr_matrix(
                (self.vv, (self.rr, self.cc)), shape=(len(self.ineq), n)
            )
            prob = linprog(
                obj,
                A,
                np.zeros(len(self.ineq)),
                bounds=bounds,
                method=os.getenv("LP", "highs-ds"),
            )
            if not prob.success:
                print("lp", prob.message, flush=True)
                return
            y = self.scale * prob.x
            add = 0
            for x, (i, j, K) in self.ray.items():
                if y[j] < 1.0e-10:
                    continue
                t = y[j] / max(1.0e-10, y[i])
                a = int(t)
                if a < 1:
                    continue
                e = (a + 1) * a * y[i] - 2 * a * y[j] + y[K].sum()
                if e < -1.0e-8 * y[j]:
                    add += self.slope(x, a)
                    if it == 0 or a >= 10:
                        for r in [a - 2, a - 1, a + 1, a + 2]:
                            self.slope(x, r)
            if detail or not add or it == steps - 1:
                print(
                    "K/R/m",
                    self.depth,
                    self.order,
                    len(self.dist),
                    "shape",
                    A.shape,
                    A.nnz,
                    "it",
                    it,
                    "adds",
                    add,
                    "k",
                    round(y[self.J[0]], 5),
                    "n",
                    round(y[self.J].sum() + 1, 5),
                    "t",
                    round(time.time() - st, 2),
                    flush=True,
                )
            if not add:
                break
        return y, prob


if __name__ == "__main__":
    grid = sys.argv[1]
    if grid == "bw":
        d = list(map(F, [6, 8, 10, 12, 16]))
    elif grid == "few":
        d = [
            F(str(s))
            for s in [
                4.1,
                4.71,
                5.4,
                6,
                6.52,
                7,
                7.5,
                8,
                8.5,
                9,
                9.6,
                10,
                11,
                12,
                13,
                14,
                15,
                16,
            ]
        ]
    else:
        d = [4 + F(i, int(grid)) for i in range(1, 12 * int(grid) + 1)]
    for arg in sys.argv[2:]:
        a = arg.split(",")
        k = int(a[0])
        r = int(a[1])
        deg = int(a[2]) if len(a) > 2 else 12
        t = LP(d, r, k, degree=deg, cap=int(os.getenv("CAP", 6999)))
        print("built", len(t.info), flush=True)
        ans = t.solve(target=os.getenv("TARGET", "k"), detail="DETAIL" in os.environ)
        if not ans:
            continue
        y, _ = ans
        if "SHOW" in os.environ:
            print("C", [(m, round(y[t.keys[m, ()]], 3)) for m in range(2, k + 1)])
            print(
                "A",
                [
                    (float(s), round(y[j], 3))
                    for s, j in zip([4] + d, t.J)
                    if y[j] > 1.0e-4
                ],
            )
