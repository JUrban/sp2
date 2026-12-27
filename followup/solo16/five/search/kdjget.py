"""Translate the sampled real solution to a common integer scale."""

from kdj5 import *
from pathlib import Path
import math


def export(path, sg, du, den=20):
    data = np.load(path)
    r = int(data["dims"][1])
    m = Adj(int(data["n"]), int(data["N"]), r, int(data["p"]), int(data["w"]), 5)
    z = data["z"].copy()
    S = 10**den

    def a(x):
        return round(float(x) * S)

    def row(x):
        return list(map(a, x))

    q = a(z[m.Q])
    rho = a(z[-1] + 1.0e-7)
    lam = a(z[m.R] + du + (m.N - 2) * sg)
    z[m.nk] += du
    z[m.tail0 - 1] += du
    u = row(z[m.nk : m.tail0])
    v = row(z[m.tail0 : m.Q])
    A = row(m.z @ z[m.nu : -1])
    b = row(z[m.s0 : m.nk])
    M = []
    k = 0
    for i in m.dims:
        V = z[k : k + i * i].reshape(i, i)
        k += i * i
        M.append([row(q) for q in 0.5 * (V + V.T)])
    return dict(n0=m.n, n1=m.N, r=r, z=A, M=M, b=b, u=u, v=v, rho=rho, q=q, lam=lam)


if __name__ == "__main__":
    data = [export(sys.argv[1], 2.7e-10, 1.5e-7), export(sys.argv[2], 1.0e-9, 1.6e-6)]
    Path(sys.argv[3]).write_text(json.dumps(data, indent=2) + "\n")
