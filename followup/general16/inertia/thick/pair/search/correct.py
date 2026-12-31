"""Correct the weights by fitting quadrature projections at high precision."""

import math
import sys

import numpy as np
from precise import Matrix, b, block, coef, col, compute, diag, get, mat, support
from scipy.special import eval_jacobi


def generate(path, wgt="1e-6"):
    f, a, B = get(path)
    a[0] = (b(1), b(6800))
    D, K, ip, im, U, V, Xp, Xm = compute(a, B)
    P = D.nrows()
    n = ip.nrows()
    t = coef(P)
    Dn = block(D, 0, P, 0, n)
    z1, z2 = support(n)
    weights = [b(wgt) * u for x, u in a + B]
    weights[0] = b(0)
    mat1 = mat(P, len(weights), lambda i, j: t[i] * weights[j] * (a + B)[j][0] ** i)
    G = -Dn.transpose() * mat1
    Gp = mat(n, len(weights), lambda i, j: G[i, j] * (z2 if j < len(a) else z1))
    Gm = mat(n, len(weights), lambda i, j: G[i, j] * (-z2 if j < len(a) else z1))
    W = Matrix((ip * Gp).tolist() + (im * Gm).tolist())
    # use target determined by quadrature in simulation
    nval = np.arange(n)
    g = (
        np.sqrt((nval + 4) / 4)[:, None]
        * eval_jacobi(nval[:, None], 0, 7, 2 * f["x"] ** 2 - 1)
        * np.sqrt(f["w"])
    )
    g[65:] = 0
    T = np.r_[g @ (f["u"] + f["v"]), g @ (f["u"] - f["v"])]
    X = Matrix(Xp.tolist() + Xm.tolist())
    delta = col(T.tolist()) - X
    # solve
    R = W.transpose() * W + diag(len(weights))
    adjust = R.solve(W.transpose() * delta)
    inc = adjust.entries()
    print("scaled correction max", float(max(abs(x) for x in inc)))
    resid = (W * adjust - delta).entries()
    print(
        "residual maximum",
        float(max(abs(x) for x in resid)),
        "by band",
        [(i, float(max(abs(x) for x in resid[i : i + 10]))) for i in range(0, n * 2, 10)],
    )
    print("corrections", [float(k) for k in inc[:35]])
    d = a + B
    updates = [(x, (u + w * k).mid()) for (x, u), w, k in zip(d, weights, inc)]
    return updates[: len(a)], updates[len(a) :]


def external(U, k, B, base, vr, n=100, x=np.linspace(1.0, 4.7, 3001)):
    from scipy.special import jv

    # U is Jacobi coefficients already scaled to norm
    y = np.arange(n)
    c = math.pi * math.sqrt(38) * 2
    p = c * x[:, None]
    F = (np.sqrt((y + 4) / 4) * (-1.0) ** y) * jv(8 + 2 * y, p) * math.factorial(8) * (2 / p) ** 8
    aa = np.array([float(w) for z, w in B])
    q = np.array([float(z) ** 0.5 for z, w in B])
    arg = p * q
    s0 = jv(7, arg) * math.factorial(7) * (2 / arg) ** 7 @ aa
    s1 = F @ U * vr
    s2 = s1 + s0 + base
    print(
        k,
        "min",
        s2.min() / base,
        x[s2.argmin()],
        "max",
        s2.max() / base,
        "norm of U",
        np.linalg.norm(U),
    )
    print(k, s2[:5] / base, s2.max(), s0[:5], s1[:5])


def check(a, B):
    D, K, ip, im, U, V, Xp, Xm = compute(a, B)
    V1 = np.array([float(x) for x in ((Xp - Xm) / 2).entries()])
    U1 = np.array([float(x) for x in ((Xp + Xm) / 2).entries()])
    v, w = support(100)
    external(U1, "spec", a, 1, float(v))
    external(V1, "phy", B, 0.09484, float(w))


def output(name, a, B):
    s = []
    for row in [a, B]:
        s.append(str(len(row)))
        for x, u in row:
            s.append(
                "%d %d"
                % (
                    int((x * 760000000 + b(".5")).floor().unique_fmpz()),
                    int((u * b(10) ** 50 + b(".5")).floor().unique_fmpz()),
                )
            )
    open(name, "w").write("\n".join(s) + "\n")


if __name__ == "__main__":
    a, B = generate(sys.argv[1] if len(sys.argv) > 1 else "seed")
    check(a, B)
    output("candidate.txt", a, B)
