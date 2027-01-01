"""Small and low-rank SDP blocks. The last column is a common signed margin."""

import os
import time

import cvxopt as cv
import numpy as np
from scipy.linalg.lapack import dsytrf, dsytrs


class Cone:
    def __init__(self, n, label, penalty=1.0):
        self.n = n
        self.label = label
        self.penalty = penalty
        self.idx = np.triu_indices(n, 1)

    def decode(self, z):
        T = z[self.loc].reshape((self.n, self.n)).T.copy()
        T[self.idx] = T.T[self.idx]
        return T

    def write(self, z, T):
        z[self.loc] = T.ravel()

    def assign(self, k):
        self.loc = slice(k, k + self.n**2)
        return k + self.n**2

    def mv(self, x):
        M = -self.forward(x[:-1])
        M.flat[:: self.n + 1] += self.penalty * x[-1]
        return M

    def vm(self, T):
        return np.r_[-self.backward(T), self.penalty * np.trace(T)]

    def normal(self, K, U):
        self.schur(K[:-1, :-1], U)
        K[:, -1] += self.penalty * self.vm(U @ U)


class Dense(Cone):
    def __init__(self, label, A, penalty=1.0):
        super().__init__(A.shape[1], label, penalty)
        self.A = np.ascontiguousarray(A)
        self.V = self.A.reshape((len(A), -1))
        self.diag = np.einsum("ijk,ijk->i", A, A)

    def forward(self, x):
        return (x @ self.V).reshape((self.n, self.n))

    def backward(self, T):
        return self.V @ T.ravel()

    def schur(self, K, U):
        H = U @ self.A @ U
        K += self.V @ H.reshape(self.V.shape).T


class Rank(Cone):
    def __init__(self, label, V, coeff, penalty=1.0):
        super().__init__(V.shape[1], label, penalty)
        self.B = [np.ascontiguousarray(b) for b in V.transpose((2, 0, 1))]
        self.h = np.ascontiguousarray(coeff)
        G = V.swapaxes(1, 2) @ V
        self.diag = (self.h**2) * np.einsum("ijk,ijk->i", G, G)

    def forward(self, x):
        w = x * self.h
        return sum(B.T @ (w[:, None] * B) for B in self.B)

    def backward(self, T):
        return self.h * sum(np.einsum("ij,ij->i", B @ T, B) for B in self.B)

    def schur(self, K, U):
        # tr(F_i F_i' U F_j F_j' U) is the square of a Frobenius norm
        S = 0.0
        for a, B in enumerate(self.B):
            W = B @ U
            for b in range(a + 1):
                X = W @ self.B[b].T
                X *= X
                if b < a:
                    X += X.T
                S += X
        S *= self.h[:, None]
        S *= self.h[None, :]
        K += S


def matrix(x):
    return np.asarray(x).reshape(-1)


class Program:
    def __init__(self, blocks):
        self.blocks = blocks
        self.n = len(blocks[0].diag) + 1
        self.sizes = [c.n for c in blocks]
        offset = 0
        for c in blocks:
            offset = c.assign(offset)
        self.size = offset
        self.scale = np.r_[sum(c.diag for c in blocks) ** (-0.5), 1.0]
        self.a = self.scale.copy()
        self.a[-1] = 0.0
        self.rhs = 1.0
        self.it = 0
        self.start = time.perf_counter()
        self.elapsed = np.zeros(4)
        self.verbose = int(os.getenv("VERBOSE", "1"))

    def product(self, u, v, alpha=1.0, beta=0.0, trans="N"):
        t0 = time.perf_counter()
        x, y = matrix(u), matrix(v)
        y *= beta
        if trans == "N":
            w = x * self.scale * alpha
            for c in self.blocks:
                y[c.loc] += c.mv(w).ravel()
        else:
            y += alpha * self.scale * sum(c.vm(c.decode(x)) for c in self.blocks)
        self.elapsed[2] += time.perf_counter() - t0

    def normal(self, W):
        n = self.n
        self.it += 1
        R = [np.asarray(b) for b in W["rti"]]
        D = [u @ u.T for u in R]
        t0 = time.perf_counter()
        K = np.zeros((n + 1, n + 1), order="F")
        H = K[:n, :n]
        for c, U in zip(self.blocks, D):
            c.normal(H, U)
        H[-1] = H[:, -1]
        self.elapsed[0] += time.perf_counter() - t0
        t0 = time.perf_counter()
        h = np.maximum(H.diagonal(), 1.0e-50) ** (-0.5)
        K[n, :n] = self.a / self.scale
        post = np.r_[h, 1 / max(1.0e-40, np.linalg.norm(h * K[n, :n]))]
        K *= post[:, None]
        K *= post[None, :]
        if reg := float(os.getenv("REG", "0")):
            K[np.arange(n), np.arange(n)] += reg
        lu, piv, info = dsytrf(K, lower=1, lwork=128 * len(post), overwrite_a=1)
        if info:
            raise ArithmeticError("KKT factorization")
        self.elapsed[1] += time.perf_counter() - t0
        if self.verbose > 1:
            print(
                "time",
                self.it,
                round(time.perf_counter() - self.start, 2),
                self.elapsed.round(2),
                flush=True,
            )

        def solve(x, y, z):
            t0 = time.perf_counter()
            u, v, g = map(matrix, (x, y, z))
            T = [c.decode(g) for c in self.blocks]
            a = u / self.scale
            for c, M, U in zip(self.blocks, T, D):
                a += c.vm(U @ M @ U)
            b = np.r_[a, v] * post
            out, info = dsytrs(lu, piv, b[:, None], lower=1, overwrite_b=1)
            assert not info
            out = out.ravel() * post
            b = out[:-1]
            u[:] = b / self.scale
            v[0] = out[-1]
            for c, M, Q in zip(self.blocks, T, R):
                c.write(g, Q.T @ (c.mv(b) - M) @ Q)
            self.elapsed[3] += time.perf_counter() - t0

        return solve

    def solve(self):
        c = np.zeros(self.n)
        c[-1] = -1.0
        cv.solvers.options["show_progress"] = bool(self.verbose)
        cv.solvers.options["maxiters"] = int(os.getenv("MAXIT", "60"))
        cv.solvers.options["refinement"] = int(os.getenv("REFINE", "1"))
        tol = float(os.getenv("TOL", "1.e-7"))
        for k in ["abstol", "feastol", "reltol"]:
            cv.solvers.options[k] = tol
        res = cv.solvers.conelp(
            cv.matrix(c),
            self.product,
            cv.matrix(0.0, (self.size, 1)),
            {"l": 0, "s": self.sizes, "q": []},
            cv.matrix(self.a, (1, self.n)),
            cv.matrix([self.rhs]),
            kktsolver=self.normal,
        )
        print(
            "solution",
            res["status"],
            round(time.perf_counter() - self.start, 2),
            self.elapsed.round(2),
            res["iterations"],
            res["primal objective"],
            res["dual objective"],
            res["primal infeasibility"],
            res["dual infeasibility"],
            flush=True,
        )
        if res["x"] is not None:
            self.x = matrix(res["x"]) * self.scale
            self.dual = [c.decode(matrix(res["z"])) for c in self.blocks]
        return res


def regression():
    rng = np.random.default_rng(116)
    blocks = []
    n = 21
    for k in [1, 2, 3, 7]:
        V = rng.normal(size=(n, 9, k))
        h = rng.uniform(-1, 1, n)
        a = Rank("rank", V, h)
        b = Dense("dense", (V @ V.swapaxes(1, 2)) * h[:, None, None])
        x = rng.normal(size=n + 1)
        U = rng.normal(size=(9, 9))
        U = U @ U.T
        np.testing.assert_allclose(a.mv(x), b.mv(x), atol=1.0e-10)
        np.testing.assert_allclose(a.vm(U), b.vm(U), atol=1.0e-10)
        A = np.zeros((n + 1, n + 1))
        a.normal(A, U)
        B = np.zeros_like(A)
        b.normal(B, U)
        A[-1] = A[:, -1]
        np.testing.assert_allclose(A[:-1], B[:-1], atol=1.0e-9)
        np.testing.assert_allclose(A @ x, a.vm(U @ a.mv(x) @ U), atol=1.0e-9)
        blocks.append(Rank("norm", V, np.ones(n)))
    z = Program(blocks)
    z.verbose = 0
    res = z.solve()
    assert res["status"] == "optimal"
    M = sum(c.vm(u) for c, u in zip(z.blocks, z.dual))
    print(
        "minimum", min(np.linalg.eigvalsh(c.mv(-z.x))[0] for c in blocks), "spread", np.ptp(M[:-1])
    )
    assert min(np.linalg.eigvalsh(c.mv(-z.x))[0] for c in blocks) > -1.0e-5
    assert np.ptp(M[:-1]) < 1.0e-5 and abs(M[-1] - 1) < 1.0e-5
    print("implicit products and adjoints checked")


if __name__ == "__main__":
    regression()
