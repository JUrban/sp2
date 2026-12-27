"""Export finite-precision coefficients as integer certificates."""

from pathlib import Path
import numpy as np
import sys, json
from fractions import Fraction


def export(path, sg, du, dr=1.0e-7, den=20):
    d = np.load(path)
    S = 10**den

    def a(x):
        return round(float(x) * S)

    def row(x):
        return [a(i) for i in x]

    n = int(d["n"])
    N = int(d["N"])
    r = int(d["dims"][1])
    p = int(d["p"])
    w = int(d["w"])
    z = d["z"].copy()
    M = []
    k = 0
    for i in d["dims"]:
        V = z[k : k + i * i].reshape(i, i)
        k += i * i
        M.append([row(q) for q in 0.5 * (V + V.T)])
    b = row(z[k : k + 3])
    k += 3
    z[k] += du
    z[k + p] += du
    u = row(z[k : k + p + 1])
    k += p + 1
    v = row(z[k : k + w + 1])
    k += w + 1
    q = a(z[k])
    lam = a(z[k + 1] + du + (N - 2) * sg)
    xi = a(z[k + 2])
    k += 3
    rho = a(z[-1] + dr)
    A = row(d["zz"] @ z[k:-1])
    return dict(n0=n, n1=N, r=r, z=A, M=M, b=b, u=u, v=v, rho=rho, q=q, lam=lam, xi=xi)


def write(aa, bb, out, small=(1.1e-10, 1.0e-7, 1.0e-7), large=(1.1e-9, 1.0e-6, 1.0e-7)):
    g = float(np.load(aa)["g"])
    assert g == float(np.load(bb)["g"])
    beta = Fraction(str(g)) - 4
    data = dict(
        beta=[beta.numerator, beta.denominator], records=[export(aa, *small), export(bb, *large)]
    )
    Path(out).write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    write(*sys.argv[1:4], *[list(map(float, x.split(","))) for x in sys.argv[4:]])
