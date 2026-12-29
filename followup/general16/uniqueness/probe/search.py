"""Optional numerical fitting. Requires modules for ../cyclic/discover.py.
The checks in replay.py do not depend on these estimates.
"""

from pathlib import Path
import numpy as np
from math import factorial, pi, sqrt, comb
from scipy.special import roots_genlaguerre, roots_legendre, roots_jacobi, jv
from scipy.linalg import eigvalsh
from itertools import permutations, combinations_with_replacement
import sys
import cvxpy as cp

parent = Path(__file__).resolve().parents[1] / "cyclic"
sys.path.insert(0, str(parent))
import discover as kirk


def load():
    s = (parent / "data.txt").read_text().splitlines()
    d = int(s[0]) / 1e12
    a = np.array(s[1].split(), dtype=int) / 25
    m = np.array(s[2].split(), dtype=int) / 1e6
    w = np.zeros((7, 7, 7))
    for ids, item in zip(
        combinations_with_replacement(range(7), 3), map(int, " ".join(s[3:]).split())
    ):
        for i in permutations(ids):
            w[i] = item / 1e10
    return d, a, m, w


d, a, m, w = load()
R = 3.2
V = pi**8 / factorial(8)
S = 16 * V
rho = d / S
kirk.rho = rho


def omega(z, D):
    h = D // 2 - 1
    return factorial(h) * (2 / z) ** h * jv(h, z)


def four(k):
    return 1 - omega(k * R, 18) * rho * V * R**16 + omega(k[..., None] * a, 16) @ m


def lag(x, n):
    y = np.empty((x.size, n))
    x = x.reshape(-1)
    y[:, 0] = 1 / sqrt(factorial(7))
    y[:, 1] = y[:, 0] * (8 - x) / sqrt(8.0)
    for i in range(2, n):
        y[:, i] = ((2 * i + 6 - x) * y[:, i - 1] - sqrt((i - 1) * (i + 6)) * y[:, i - 2]) / sqrt(
            i * (i + 7)
        )
    return y


def quads(a, b, N):
    x, w = roots_legendre(N)
    return (a + b) / 2 + (b - a) * x / 2, (b - a) * w / 2


def Ggrid(s, F, N):
    return lag(s * F, N) * np.exp(-0.5 * F * s.flatten()[:, None]) * sqrt(2 * F**8 / d)


def pair(F, N, l=260):
    z, u = roots_genlaguerre(l, 7)
    q = lag(z, N) * (-1) ** np.arange(N)
    return (q.T * (u * four(np.sqrt(z * F)))) @ q


def build(F=8, N=24, L=50, K=110, nang=88, end=9):
    # G(r)=Laguerre exp(-Fr^2/2). Normalize to integral of square 1/rho.
    t, c = roots_jacobi(nang, 6.5, 6.5)
    c /= c.sum()
    pol = np.array(
        [
            kirk.zp(t, j) * sqrt(comb(j + 15, 15) - (comb(j + 13, 15) if j >= 2 else 0))
            for j in range(L + 1)
        ]
    )
    Q = pol * c
    x, h = quads(R, end, K)
    r = np.r_[a, x]
    u = np.r_[m, h * d * x**15]
    rt = np.sqrt(u)
    lmap, parts = kirk.angularK((a, m, R), r, r, L, allQ=True)
    lmap[:, :7, :7] += (w * parts[:, :7, :7, :]).sum(axis=3)
    lmap = lmap * np.outer(rt, rt) + np.eye(len(r))
    # center plus interior ghost for mean
    y, q = quads(0, R, K)
    ghost = d * q * y**15
    a0 = np.r_[r, y]

    def Palm(z):
        b = a0[:, None] ** 2 + z**2 + 2 * z * a0[:, None] * t
        g = Ggrid(b, F, N).reshape(len(a0), nang, N)
        coeff = (Q[:1] @ g).squeeze()
        center = Ggrid(np.array([z * z]), F, N)[0]
        mean = center + m @ coeff[:7] - ghost @ coeff[len(r) :]
        A = np.outer(np.r_[1, mean], np.r_[1, mean])
        H = Q @ g[: len(r)]
        # projection in each degree
        H = H.transpose((1, 0, 2)) * rt[None, :, None]
        T = H.transpose((0, 2, 1)) @ (lmap @ H)
        A[1:, 1:] += T.sum(axis=0)
        return A

    B = np.eye(N + 1)
    B[1:, 1:] = pair(F, N)
    return B, Palm


def kernels(K=130, L=24, end=12):
    x, h = quads(R, end, K)
    r = np.r_[a, x]
    u = np.r_[m, h * d * x**15]
    rt = np.sqrt(u)
    lmap, parts = kirk.angularK((a, m, R), r, r, L, allQ=True)
    lmap[:, :7, :7] += (w * parts[:, :7, :7, :]).sum(axis=3)
    lmap = lmap * np.outer(rt, rt) + np.eye(len(r))
    return r, lmap, rt


def hz(k):
    return omega(sqrt(2) * k, 20)


def ker(k, dr):
    # covariance measure for counts divided by sqrt(m)
    A = kernels(5, 0)[1][0, :7, :7]
    z = (A * np.sqrt(m)) @ omega(np.outer(a, k), 16)
    for i, b in enumerate(a):
        u = np.r_[R, b + a, R + b]
        r, wt = map(np.concatenate, zip(*(quads(l, h, dr) for l, h in zip(u, u[1:]) if h > l)))
        U = kirk.angularK((a, m, R), np.array([b]), r, 0)[0, 0]
        z[i] += ((sqrt(m[i]) * d) * wt * r**15 * U) @ omega(np.outer(r, k), 16)
    return z


def easy(k, H=16):
    t = (H / V) ** (1 / 16)
    x, b = quads(0.0001, 1, 160)
    z = np.outer(k * t, x)
    v = np.exp(-z * z / 32) + np.minimum(0.004, 645120 / z**7)
    return v @ (b * S * t**16 * x**15)


def prep(L, N, F0, broad):
    t = 7
    H, Q = kirk.angularK((a, m, R), a, a, L, allQ=True)
    H = H * np.sqrt(np.outer(m, m)) + np.eye(t)
    Q = Q * np.sqrt(np.outer(m, m))[..., None]
    D = kirk.shifted((a, m, R), L, shift=0, n=120, end=11)
    C = list(combinations_with_replacement(range(t), 3))
    keys = {c: i for i, c in enumerate(C)}
    index = np.array(
        [[[keys[tuple(sorted([i, j, k]))] for k in range(t)] for j in range(t)] for i in range(t)]
    )
    amp = np.full(len(C), 1.0)
    np.maximum.at(amp, index.ravel(), Q[0].ravel())
    # shell mark test
    k, wq = quads(0.0001, 35, 170) if broad else quads(0.0001, 12, 100)
    U = omega(np.outer(a, k), 16) * np.sqrt(m[:, None])
    Qk = ker(k, 16) - kernels(5, 0)[1][0, :7, :7] @ U
    T = np.pi**8 / (factorial(7) * (2 * pi) ** 16) * 2 * k**15 * wq
    if broad:
        T = T * easy(k) / four(k)
    else:
        T = T * (V * 256 / 9) * hz(k) ** 2 / four(k)
    W = (np.vstack([U, Qk]) * T) @ np.vstack([U, Qk]).T
    # shell sensitivity of full test
    K = 118
    na = 72
    L0 = 44
    B, Palm = build(F0, N, L0, K, na, 14)
    x, v = quads(0, sqrt(2), 30)
    v *= d * x**15 * (1 - x**2 / 2)
    M = sum(t * Palm(u) for t, u in zip(v, x))
    t, c = roots_jacobi(na, 6.5, 6.5)
    c /= c.sum()
    pol = np.array(
        [
            kirk.zp(t, j) * sqrt(comb(j + 15, 15) - (comb(j + 13, 15) if j >= 2 else 0))
            for j in range(L + 1)
        ]
    )
    ps = pol * c
    Z = np.zeros((N, N, len(amp)))
    for u, wt in zip(x, v):
        b = a[:, None] ** 2 + u**2 + 2 * u * a[:, None] * t
        g = Ggrid(b, F0, N).reshape(7, na, N)
        J = (ps @ g).transpose(1, 0, 2) * np.sqrt(m[None, :, None])
        Z += wt * np.einsum(
            "lip,lijz,ljq->pqz",
            J,
            np.einsum("lijk,ijkz->lijz", Q, np.eye(len(amp))[index]),
            J,
            optimize=True,
        )
    W0 = np.array([w[c] for c in C])
    M[1:, 1:] -= Z @ W0
    return H, Q, D, index, amp, U, Qk, W, B, M, Z


def optimize(broad, L=14, N=15, F0=1.5, cap=2, lim=25):
    factor = 2 if broad else 1
    H, Q, D, index, amp, U, Qk, W, B, M, Z = prep(L, N, F0, broad)
    t = 7
    v = cp.Variable(len(amp))
    u = cp.Variable()
    c = [v >= -amp, v <= np.minimum(amp * 1000, lim)]
    F = v[index.ravel()]
    for l in range(L + 1):
        U1 = cp.sum(
            cp.reshape(cp.multiply((Q[l] / amp[index]).ravel(), F), (t * t, t), order="C"), axis=1
        )
        A = H[l] + cp.reshape(U1, (t, t), order="C")
        c.append(A - D[l] >> u * np.eye(t))
        if l == 0 and cap >= 1:
            Q0 = np.linalg.cholesky(W * factor)
            I = cp.vstack([A, np.eye(t)])
            c.append(cp.bmat([[A, I.T @ Q0], [Q0.T @ I, np.eye(14)]]) >> u * np.eye(21))
    if cap >= 2:
        M1 = cp.reshape(cp.reshape(Z / amp, (N * N, len(amp)), order="C") @ v, (N, N), order="C")
        c.append(B[1:, 1:] - M[1:, 1:] - M1 >> u * np.eye(N))
    prob = cp.Problem(cp.Maximize(u), c)
    print("solving", L, N, F0, cap, lim, flush=True)
    try:
        prob.solve(solver="CLARABEL")
    except cp.error.SolverError as e:
        print(e)
        return
    if v.value is None:
        print(prob.status)
        return
    w0 = (v.value / amp)[index]
    eig = np.linalg.eigvalsh(H - D + np.sum(Q * w0, axis=3))
    A = H[0] + np.sum(Q[0] * w0, axis=2)
    J = np.vstack([A, np.eye(t)])
    M0 = M.copy()
    M0[1:, 1:] += Z @ (v.value / amp)
    ratio = eigvalsh(M0, B)[-1]
    ar = np.linalg.eigvalsh(J.T @ W @ J - A)
    print(
        "slack",
        round(float(u.value), 6),
        "min",
        round(eig.min(), 6),
        "max corr",
        round(w0.max(), 6),
        "shell surplus",
        ar[-1],
        "full ratio",
        ratio,
        flush=True,
    )
    return w0


if __name__ == "__main__":
    w[:] = optimize(False)
    proposed = optimize(True)
    lines = (parent / "data.txt").read_text().splitlines()[:3]
    lines += [
        " ".join(str(round(t * 10**10)) for t in proposed[i, j, j:])
        for i in range(7)
        for j in range(i, 7)
    ]
    data = "\n".join(lines) + "\n"
    Path("proposed.txt").write_text(data)
    print("Same as check input", data == Path(__file__).with_name("adjusted.txt").read_text())
