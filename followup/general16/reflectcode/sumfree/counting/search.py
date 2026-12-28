"""Numerical search on changing meshes. See verify_count.py for the proof."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "search"))
from importlib.util import spec_from_file_location, module_from_spec

spec = spec_from_file_location("mesh_solver", Path(sys.path[0]) / "more.py")
solver = module_from_spec(spec)
spec.loader.exec_module(solver)
Fit, lib = solver.Fit, solver.lib
from wcy import cp, os, np, fl, blkcvx, N, pi


class Search(Fit):
    two = bool(os.getenv("TOTAL"))

    def grid(self, n):
        g = super().grid(n)
        if self.two:
            g[11] = np.vstack([g[11], [[0.75, 0, 0], [0.75 - 1.0e-10, 0, 0]]])
        return g

    def solve(self, g):
        cons = [self.sig @ self.z == 1] + [m >> self.tp * np.eye(m.shape[0]) for m in self.M]
        cons.extend([self.rays(x) @ self.z <= -self.tr for x in g[-2:]])
        self.total = cp.Variable(nonneg=True) if self.two else cp.Constant(0.0)
        self.allow = cp.Variable(nonneg=True)
        self.ep = [0.2, 0.15, 0.25, 0.25, 2.0, 2.0, 2.0, 2.0, 2.0, 0.5, 4.0, 4.0, 0.25]
        self.ep = np.array(self.ep) * self.st
        for i, x in enumerate(g[:-2]):
            d = 10 if i in (2, 3) else 20 if i in (0, 1) else 1
            if i == 10 and self.l >= self.h / 4:
                cons.append(cp.Constant([0.0]) <= 1)
            else:
                cons.append(
                    d
                    * (
                        self.expr(x, i)
                        - (
                            self.total + self.allow * (x[:, 0] < 0.75 if self.two else 1)
                            if i in (10, 11)
                            else 0
                        )
                    )
                    <= -d * self.ep[i]
                )
        cost = (
            cp.sum(self.z)
            + self.G0 / (2 * N)
            + (self.allow * fl("LINES", 13) + self.total * fl("TOTAL", 156)) / N
        )
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=130,
            feastol=0.01,
            abstol=fl("AB", 1.0e-6),
            reltol=1.0e-6,
            refinement=1,
        )
        assert np.isfinite(result)
        self.val = 1 / result * (8 * pi / self.s) ** 8
        self.G = np.array(
            [
                m.value[-self.k - self.K :, -self.k - self.K :] * self.scale[i]
                for i, m in enumerate(self.M)
            ]
        )
        self.C = np.ascontiguousarray(np.r_[self.aux[0].value, self.aux[1].value])
        self.Z = np.ascontiguousarray(self.z.value)
        self.dual = [v.dual_value for v in cons[-13:]]
        for i, x in enumerate(g[:-2]):
            z = x[:24]
            if i == 10 and self.l >= self.h / 4:
                continue
            err = np.max(
                abs(
                    self.check(z, i)
                    + (
                        self.total.value + self.allow.value * (z[:, 0] < 0.75 if self.two else 1)
                        if i in (10, 11)
                        else 0
                    )
                    - self.expr(z, i).value
                )
            )
            assert err < 1.0e-7, (i, err)

    def check(self, m, i):
        y = np.empty(len(m))
        lib.scan(self.base, self.G, self.Z, self.C, i, len(m), np.ascontiguousarray(m), y)
        return y - (
            self.total.value + self.allow.value * (m[:, 0] < 0.75 if self.two else 1)
            if i in (10, 11)
            else 0
        )

    def save(self, name, g):
        np.savez(
            name,
            base=self.base,
            G=self.G,
            C=self.C,
            z=self.Z,
            g=self.G0.value,
            allow=self.allow.value,
            **({"total": self.total.value} if self.two else {}),
            val=self.val,
            **{f"grid{i}": v for i, v in enumerate(g)},
            **{f"dual{i}": v for i, v in enumerate(self.dual) if v is not None},
        )


if __name__ == "__main__":
    test = Search(0.25, 1.5, 6, 4, 6, 49, 20)
    if os.getenv("REPLAY"):
        A = np.load(os.getenv("REPLAY") + ".npz")
        g = [A[f"grid{i}"] for i in range(15)]
        test.solve(g)
        print(test.val)
        test.save(sys.argv[1], g)
    else:
        test.run(4, sys.argv[1])
