import math

from flint import arb as b
from flint import arb_mat as Matrix
from flint import ctx

ctx.prec = 420


def mat(n, m, fn):
    return Matrix([[fn(i, j) for j in range(m)] for i in range(n)])


def diag(n):
    return mat(n, n, lambda i, j: int(i == j))


def col(values):
    return Matrix([[v] for v in values])


def block(A, r, n, c, m):
    return mat(n, m, lambda i, j: A[i + r, j + c])


def coef(n):
    c = b.pi() ** 2 * 38
    values = [b(1)]
    for i in range(1, n):
        values.append(-values[-1] * c / (i * (i + 7)))
    return values


def Dmat(n, m):
    s = [(b(j + 4) / 4).sqrt() for j in range(m)]
    rows = []
    for i in range(n):
        a = b(8) / (8 + i)
        g = [a]
        for j in range(min(m - 1, i)):
            a = a * (i - j) / (i + j + 9)
            g.append(a * s[j + 1])
        rows.append(g + [0] * (m - len(g)))
    return Matrix(rows)


def support(n):
    u = (b.pi() ** 8 / math.factorial(8)).sqrt()
    return u * 256, u * b("9.5") ** 4


def prodrows(C, c):
    return mat(C.nrows(), C.ncols(), lambda i, j: C[i, j] * c[i])


def compute(a, B, P=180, n=100, *, density=b(".09484")):
    # a,B lists of normalized squared radii and weights
    v, w = support(n)
    T = coef(P)
    D = Dmat(P, P)
    M = block(D, 0, n, 0, n)
    K = M.transpose() * prodrows(M, T) * (v * w)
    Lp = diag(n) + K
    Lm = diag(n) - K
    invp = Lp.inv()
    invm = Lm.inv()
    print(
        "inverses",
        float(max(abs(x) for x in invp.entries())),
        float(max(abs(x) for x in invm.entries())),
    )

    def vector(a, base):
        z = [b(0)] * P
        z[0] = base
        for x, g in a:
            r = b(g)
            for i in range(P):
                z[i] += r
                r = r * x
        return -(D.transpose() * prodrows(col(z), T))

    U = vector(B, density) * v
    V = vector(a, b(1)) * w
    Xp = invp * block(U + V, 0, n, 0, 1)
    Xm = invm * block(U - V, 0, n, 0, 1)
    return D, K, invp, invm, U, V, Xp, Xm


def get(path):
    import numpy as np
    from shells import Q

    f = np.load(path + ".npz")
    a = [((b(200 + i) / 200) ** 2, b(str(u))) for i, u in enumerate(f["A"]) if u > 0]
    B = [
        ((b(str(Q[i])) / b("9.5") if i < 12 else (b(189 + i) / 200) ** 2), b(str(u)))
        for i, u in enumerate(f["B"])
        if u > 0
    ]
    return f, a, B
