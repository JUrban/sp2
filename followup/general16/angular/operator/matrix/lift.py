from math import comb
from itertools import permutations
import numpy as np
from scipy import sparse
import cvxpy as cp, os


def reduce(X, Y, U, triangles, quads):
    forms = [(1, 1, 1)]
    dots = [1.0]
    pairs = [(0, 0)]
    vals = [(0, 0)]
    for (a, b, c), i in triangles.items():
        if a == b == 4:
            t = 1 - c / 8
            dots.append(t)
            pairs.append((len(dots) - 1, i + 1))
            for e in ((1, t, t), (t, 1, t), (t, t, 1)):
                forms.append(e)
                vals.append((len(forms) - 1, i + 1))
    for (a, b, c, d, e, f), i in quads.items():
        for around, other in [
            ((a, b, c), (d, e, f)),
            ((a, d, e), (b, c, f)),
            ((b, d, f), (a, c, e)),
            ((c, e, f), (a, b, d)),
        ]:
            if max(around) == 4:
                for p in set(permutations(other)):
                    forms.append(tuple(1 - v / 8.0 for v in p))
                    vals.append((len(forms) - 1, i + 1 + len(triangles)))
                break
    w = cp.hstack([X[0], Y, U])
    vals = np.array(vals)
    pairs = np.array(pairs)
    # compress to active variables
    used, ip = np.unique(vals[:, 1], return_inverse=True)
    F = sparse.csr_matrix(
        (np.ones(len(ip)), (np.arange(len(ip)), ip.ravel())), shape=(len(ip), len(used))
    )
    wanted, ix = np.unique(pairs[:, 1], return_inverse=True)
    D = sparse.csr_matrix(
        (np.ones(len(ix)), (np.arange(len(ix)), ix.ravel())), shape=(len(ix), len(wanted))
    )
    return np.array(dots), np.array(forms), D, F, w[wanted], w[used]


def gegen(q, d, n=16):
    x, y = np.ones_like(q), q
    a = [x, y]
    for j in range(1, d):
        x, y = y, ((2 * j + n - 2) * q * y - j * x) / (j + n - 2)
        a.append(y)
    return np.column_stack(a)


def dim(k):
    return comb(k + 15, k) - (comb(13 + k, k - 2) if k >= 2 else 0)


def add(X, Y, U, triangles, quads, C):
    t, F, D, L, v, w = reduce(X, Y, U, triangles, quads)

    def rect(A, Z, n, d):
        a = A.reshape(len(A), -1)
        return cp.reshape((Z.T @ a).T @ n, (d, d), order="C")

    r = int(os.getenv("FILL", 5))
    order = max(12, r, 9)
    z = gegen(t, order)
    a, b, c = [gegen(row, order) for row in F.T]
    nsz = np.r_[
        1,
        548 / 41,
        3213 / 41,
        1702880 / 5863,
        30532 / 41,
        8272800 / 5863,
        80940 / 41,
        1070688 / 533,
        56430 / 41,
        248292 / 533,
    ]
    want = len(nsz)
    n = 6999
    # crude and exact upper bounds on first moments
    p = ((D.T @ z).T @ v) / 4320
    q = ((L.T @ a).T @ w) / (4320 * n)
    eps = float(os.getenv("OPG", "1.e-6"))
    C.extend([p >= eps, p >= q + eps, q >= eps])
    for h in range(r + 1):
        col = z[:, h]
        d = dim(h)
        # use c for t_ij, a,b for t_ik,t_jk
        b1 = a[:, :want, None] * b[:, None, :want] * c[:, h, None, None]
        if h < want:
            e = np.eye(want)[h]
            b1 -= (
                (a[:, h, None] * a[:, :want])[:, :, None] * e[None, None, :]
                + e[None, :, None] * (b[:, h, None] * b[:, :want])[:, None, :]
            ) / d
            b1 += (e[None, :, None] * e[None, None, :]) / (d * d)
        b1 = (b1 + b1.transpose(0, 2, 1)) * 0.5
        a1 = z[:, :want] * z[:, h, None]
        if h < want:
            a1[:, h] -= 1 / d
        if h == 0:
            b1 = b1[:, 1:, 1:]
            a1 = a1[:, 1:]
        f = nsz[int(h == 0) :]
        if h == 1:
            i = 1
            V = (D.T @ a1[:, i]) @ v
            T = (L.T @ b1[:, i, i]) @ w
        M = rect(b1, L, w, len(f)) / 4320
        T2 = ((D.T @ a1).T @ v) / 4320
        # The centred terms on the RHS are unweighted squared norms.
        add = cp.multiply(np.sqrt(f[:, None] * f[None, :]) / 16728, M)
        E = cp.diag(T2) - add
        diag = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])[: len(f)]
        if h != 0:
            diag[0] = 1 / np.sqrt(6999 / d + 1)
        C.append(cp.multiply(np.outer(diag, diag), E) >> eps * np.eye(len(f)))
        j = int(h != 0)
        C.append(T2[j] - M[j, j] / 776 >= eps)
    return V, T
