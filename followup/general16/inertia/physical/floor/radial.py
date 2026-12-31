"""Integrate the squared constant harmonic exactly up to explicit series remainders."""

from positive import read, rho, folder
import sys
import json
from flint import arb_mat as Mat

sys.path.insert(0, str(folder.parent / "lens"))
import common
from common import *

first = json.loads((folder.parent / "genuine/gram.json").read_text())
second = json.loads((folder.parent / "joint/kernels.json").read_text())["R"]
models = [first, second]
S = Q("3.67")
m = 66


def moments(n, k, factor):
    # All arguments x=s/S. For k=0 there is no exponential.
    x = ball(k)
    j = 7 + n
    if not k:
        v = [R(1) / (i + 8) for i in range(n)]
    else:
        K = 500
        assert x > 0 and x / (j + 1) < R(".1") and x / (j + K + 1) < R(".05")
        # integral of t^(n+6) exp(-k t) dt on [0,1].
        # series e^-k times 1/j * (1+k/(j+1)+...).
        h = R(1) / j
        z = h
        for i in range(1, K):
            h *= x / (j + i)
            z += h
        e = (-x).exp()
        v = [(z + R(0, h)) * e]
        for i in range(n - 1, 0, -1):
            v.append((x * v[-1] + e) / (i + 7))
        v.reverse()
    z = ball((1 - factor) * 8 * S**8) * volume()
    return [z * t for t in v]


def matrix_weight(a, b, k, atoms, factor):
    v = moments(a + b - 1, k, factor)
    for s, u in atoms:
        t = ball(u) * (-k * ball(s / S)).exp()
        v = [w + t * ball(s / S) ** i for i, w in enumerate(v)]
    return Mat([v[i : i + b] for i in range(a)])


def gaussian(L):
    a, P = kernel("R")
    A = ball(S) * a
    d = P.degree()
    G = sum(abs(c) * (4 * A) ** i for i, c in enumerate(P.coeffs()))
    n = 2 * L - d
    rem = 2 * G * (2 * A) ** n / factorial(n)
    assert 4 * A < n and rem < R("1e-20")
    H = P
    # ell_j is the weight of the angular moment of degree j.
    ell = R(1)
    n = L + d
    u = [[R(0) for i in range(n)] for j in range(n)]
    T = [A**l for l in range(d + 1)]
    for j in range(2 * L):
        if j % 2 == 0:
            b = j // 2
            for l, h in enumerate(H.coeffs()):
                c = ell * T[l] * h
                for i in range(l // 2 + 1):
                    u[b + i][b + l - i] += c * comb(l, i)
            ell *= (2 * A) ** 2 * (j + 1) / (j + 16)
        H = (H - H.derivative()) * (R(1) / (j + 1))
    for i in range(n):
        for j in range(i):
            u[i][j] = u[j][i]
    return A, Mat(u), rem


def core():
    z = R.pi() ** 2 * ball(S)
    c = [t * z**i for i, t in enumerate(bessel(m).coeffs())]
    assert z < 37 and 2 * 5040 * 37**m * 10**86 < factorial(m) * factorial(m + 7)
    return c


def trace(A, B):
    assert A.nrows() == B.ncols() and A.ncols() == B.nrows()
    return sum(A[i, j] * B[j, i] for i in range(A.nrows()) for j in range(A.ncols()))


def compute(i, atoms, factor):
    ctx.prec = 1270
    common.raw["R"] = models[i]
    p = common.profile()
    Q0 = 4 * p**2
    c = core()
    M = [ball(r) * moment(Q0, j) for j in range(2 * m)]
    D = Mat([[c[a] * c[b] * M[a + b] for b in range(m)] for a in range(m)])
    A, C, err = gaussian([240, 275][i])
    n = C.nrows()
    print("model", i, "size", n, "error", float(err), flush=True)
    U = matrix_weight(n, n, 2 * A, atoms, factor)
    V = matrix_weight(n, m, A, atoms, factor)
    W = matrix_weight(m, m, 0, atoms, factor)
    X, Y = C * U, D * W
    t0 = trace(X, X)
    t1 = trace(C * V, D * V.transpose())
    t2 = trace(Y, Y)
    print("square", t0.str(10), t1.str(10), t2.str(10), flush=True)
    assert err < R("1e-30")
    assert W[0, 0] < 760
    assert M[0] < 10**7
    # Uniform approximation error times mass divided by r is below 1e-24.
    gain = field("R")(0) * ball(rho / r)
    bare = t0.sqrt() / ball(r) + R("1e-24") - gain
    G = ball(Q(".0007"))
    gap = gain - (t0 - 2 * G * t1 + G**2 * t2).sqrt() / ball(r) - R("1e-24")
    print("excess before penalty", bare.str(10), "gap after", gap.str(10))
    assert bare < 980 and gap > 735


def data():
    _, B, r0 = read()
    factor = rho / r0
    return [(x * Q("9.5"), u * factor) for x, u in B], factor


if __name__ == "__main__":
    assert __debug__
    all_atoms, factor = data()
    atoms = [(s, u) for s, u in all_atoms if s < S]
    assert len(atoms) == 2
    for i in list(map(int, sys.argv[1:])) or range(2):
        compute(i, atoms, factor)
    print("PASS")
