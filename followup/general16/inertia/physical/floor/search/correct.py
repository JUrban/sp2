"""Recover the exact integer lists from seed.npz with the pinned numerical stack."""

from pathlib import Path
import sys
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / "thick/pair/search"))
from scipy.special import eval_jacobi
from precise import *

scale = 760000000


def get(path):
    f = np.load(path + ".npz")

    def make(x, w):
        return [
            (b(int(round(y * y * scale))) / scale, b(str(u))) for y, u in zip(x, w) if u > 1.0e-6
        ]

    return f, make(f["za"], f["A"]), make(f["t"], f["B"])


def generate(path, wgt="1e-6"):
    f, a, B = get(path)
    density = b(str(float(f["rho"])))
    D, K, ip, im, U, V, Xp, Xm = compute(a, B, density=density)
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


def output(seed, a, B):
    s = [str(float(np.load(seed + ".npz")["rho"]))]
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
    return "\n".join(s) + "\n"


if __name__ == "__main__":
    seed = str(here / "seed")
    z = output(seed, *generate(seed))
    assert z == (here.parent / "source.txt").read_text()
    print("MATCH")
