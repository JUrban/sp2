"""Freeze a local inequality and optimize the radial comparison."""

import sys, json
from pathlib import Path

here = Path(__file__).resolve().parent
local = here.parents[1] / "solo16"
sys.path.insert(0, str(local))
from even_probe import lag
from partner_search import peaks
from scipy.optimize import linprog
import numpy as np, os, time, warnings

warnings.filterwarnings("ignore", message="Unrecognized options detected")


def rows(d, t):
    v = lag(16, d, t)
    w = np.max(abs(v), axis=1)
    return v / w[:, None], w


def grid(d, a, n=4):
    return np.r_[
        np.linspace(np.sqrt(a), np.sqrt(4 * d + 110), n * d) ** 2,
        np.geomspace(4 * d + 110, min(2500, 12 * d + 500), 50)[1:],
    ]


def sig(d):
    return (-1.0) ** np.arange(d + 1)


class L:
    def __init__(self, d=103, finite=False, model=local / "universal/weighted9/fit.npz"):
        a = np.load(model)
        self.finite = finite
        self.multi = json.loads((here.parent / "volume/radius3.json").read_text())
        self.a = a
        self.cap = float(a["head"]) / (2 * 65535)
        self.d = d
        self.cut = 16 * (4 + 2 * float(a["eps"]))
        self.obj = np.r_[np.ones(d + 1), self.cap]
        self.eq = np.r_[sig(d), 0.0]
        self.T = float(a["T"])
        self.M = a["G"].reshape((2 * int(a["p"]) + 1, len(a["aux"]), len(a["aux"])))
        self.eps = float(os.getenv("TOL", "1e-10"))

    def diag(self, r):
        a = self.a
        x = (r - 1) / (self.T - 1)

        def V(k):
            return np.polynomial.chebyshev.chebvander(2 * x - 1, k - 1)

        v = V(len(a["aux"])) * (1 - x)[:, None]
        p = (
            v @ a["aux"]
            + 0.5 * np.sum(v * (v @ self.M[::2].sum(axis=0)), axis=1)
            + 0.5 * r * np.sum(v * (v @ self.M[1::2].sum(axis=0)), axis=1)
        )
        for i in range(int(a["count"])):
            b = "cap%d_" % i
            C = a[b + "C"]
            v = V(len(C))
            p += (
                (1 - x)
                * np.maximum(0, (1 - x * a[b + "f"])) ** int(a[b + "m"])
                * np.sum(v * (v @ C), axis=1)
            )
        if "gamma" in a:
            p += (
                round(1.0e15 * float(a["gamma"]))
                * 1.0e-15
                * 540**2
                * (1 - x)
                * np.maximum(0, 1 - ((r - 1) / 0.0045) ** 6)
            )
        return p

    def row(self, j, x):
        v, m = rows(self.d, x)
        if j == 3:
            old = -self.diag(x / 16) * np.exp(x * 0.5) / 65535
            return np.c_[v, -old / m]
        if j == 0:
            old = lag(16, len(self.a["z"]) - 1, x) @ self.a["z"]
            return np.c_[v, -old / m]
        if j == 1:
            return np.c_[v, np.zeros_like(x)]
        if self.finite:
            c = self.multi
            B = lag(16, len(c) - 1, 0.5 * x) @ c / sum(c)
            return np.c_[-v * sig(self.d) + (B**2 / m)[:, None] * sig(self.d), np.zeros_like(x)]
        return np.c_[-v * sig(self.d), np.zeros_like(x)]

    def grid(self, n=3):
        return [
            np.linspace(16 * self.T, self.cut, n * 25),
            grid(self.d, self.cut, n),
            grid(self.d, 0.00001 if self.finite else 0, n),
            np.linspace(16, 16 * self.T, n * 21),
        ]

    def solve(self, g):
        A = np.vstack([self.row(j, x) for j, x in enumerate(g)])
        sol = linprog(
            self.obj,
            A * 2000,
            np.full(len(A), -self.eps * 2000),
            self.eq[None, :],
            [1.0],
            bounds=[(None, None)] * (self.d + 1) + [(0, None)],
            method=os.getenv("ALG", "highs-ds"),
            options=dict(
                threads=1,
                primal_feasibility_tolerance=1.0e-9,
                dual_feasibility_tolerance=1.0e-9,
                ipm_optimality_tolerance=1.0e-11,
            ),
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        self.u = sol.x
        self.act = sol.ineqlin.marginals
        return sol.fun * 256 / 40320

    def separate(self):
        out = []
        for j, x in enumerate(self.grid(44)):

            def f(t):
                return self.row(j, t) @ self.u

            p, w = peaks(x, f)
            if j == 3 and "gamma" in self.a:
                close, residual = peaks(np.linspace(16, 16 * 1.0045, 601), f)
                p, w = np.r_[p, close], np.r_[w, residual]
            i = (p >= min(x)) & (p <= max(x))
            out.append((p[i], w[i]))
        return out

    def run(self):
        g = self.grid()
        t = time.time()
        for i in range(25):
            v = self.solve(g)
            sep = self.separate()
            vals = [w.max() for p, w in sep]
            print(
                i,
                round(time.time() - t, 1),
                v,
                round(self.u[-1], 8),
                *[float("%.3g" % x) for x in vals],
                flush=True,
            )
            if max(vals) < -self.eps * 0.1:
                break
            g = [np.unique(np.r_[x, p[w > -self.eps * 0.15]]) for x, (p, w) in zip(g, sep)]
        return [int(round(v * 10**22)) for v in self.u[:-1] / self.u[-1]]


if __name__ == "__main__":
    case = Path(os.environ["TARGET"]) if "TARGET" in os.environ else here
    model = local / "universal/weighted9/fit.npz" if case == here else case / "fit.npz"
    for finite, name in [(False, "z"), (True, "finite")]:
        t = L(d=int(os.getenv("DEG", "103")), finite=finite, model=model).run()
        target = case / (name + ".json")
        if target.is_file():
            print("Match with", name, t == json.loads(target.read_text()))
        if len(sys.argv) > 1:
            Path(sys.argv[1] + "-" + name + ".json").write_text(json.dumps(t, indent=2) + "\n")
