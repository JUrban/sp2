"""Make a certificate for the equality case of the lattice kissing bound."""

from kd_pol import *


def symm(T, M):
    M = M.copy()
    i = 0
    for m in T.dims:
        A = M[:, i : i + m * m].reshape(-1, m, m)
        A[:] = 0.5 * (A + A.transpose(0, 2, 1))
        i += m * m
    return M


def rows(T):
    p = grid(2, 0.5)
    L = [symm(T, T.orbit(p))]
    for n, i in [(1, 3), (2, 1), (2, 2), (3, 1), (4, 1), (6, 2)]:
        v = p[n]
        h = 2.0**-9
        s = T.orbit(v[None, :] + h * np.arange(-4, 5)[:, None] * np.eye(4)[i])
        w = np.array([3, -32, 168, -672, 0, 672, -168, 32, -3]) / (840 * h)
        L.append(symm(T, (w @ s)[None, :]))
    A = np.vstack(L)
    u, d, v = np.linalg.svd(A, full_matrices=False)
    print("equalities singular values", d)
    return v[d > 1.0e-9]


def h(x):
    return (x * (x * x - 0.25)) ** 2


def margin(p):
    t, a, b, c = p.T
    z = h(a) + h(b) + h(c)
    z = np.where((t == 1), h(a) + h(b) + h(a + b), z)
    z = np.where(t == 2, h(a) + h(a - 1), z)
    return z


def tighten(T, reg=1.0e-8, k=10, N=36, name="sharp.npz", steps=75):
    R = rows(T)
    X = [cp.Variable((m, m), symmetric=True) for m in T.dims]
    y = cp.Variable(T.h)
    t = cp.Variable()
    Z = cp.hstack([cp.reshape(F, (m * m,), order="C") for m, F in zip(T.dims, X)] + [y])
    cons = [F >> reg * np.eye(m) for F, m in zip(X, T.dims)] + [y >= reg]
    cons.append(sum(cp.trace(M) for M in X) + cp.sum(y) == 1)
    cons.append((T.q * T.norm) @ Z >= reg)
    cons.append(R @ Z == 0)
    base = grid(k)
    eqpts = grid(2, 0.5)
    rng = np.random.default_rng(42)
    test = []
    for j in [0, 1, 2]:
        pts = eqpts[eqpts[:, 0] == j]
        delta = rng.standard_normal((len(pts), 50, 4))
        delta[:, :, 0] = 0
        delta[:, :, 4 - j :] = 0
        test.extend((pts[:, None, :] + 0.002 * delta).reshape(-1, 4))
    cur = np.vstack([base, test])
    A = T.orbit(cur)
    for it in range(steps):
        w = margin(cur)
        take = w > 1.0e-11
        # rescale by the margin after removing the component of each row in the equality space
        P = symm(T, A[take])
        P -= P @ R.T @ R
        B = P / w[take, None]
        prob = cp.Problem(cp.Maximize(t), cons + [(B * 1.0e3) @ Z <= -t])
        prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-9,
            tol_gap_rel=1.0e-9,
            tol_feas=1.0e-10,
            max_iter=500,
        )
        if Z.value is None:
            print(prob.status)
            break
        z = Z.value
        value = float(t.value) * 0.001
        print(
            it,
            prob.status,
            "npts",
            len(cur),
            "t",
            value,
            "q",
            round(T.q @ (z * T.norm), 5),
            "res",
            max(abs(R @ z)),
            flush=True,
        )
        if value <= 0:
            break
        ev = Eval(T, z)

        def sep(p):
            return ev(p) + value * 0.88 * margin(p)

        out = []
        for j, V in enumerate(simplexes()[:-1]):
            if j in (1, 2):
                V[:, -1] *= -1
            out.extend(climb(sep, V, j, N))
        x = np.vstack(out)
        s = sep(x)
        print("max", s.max(), "at", x[np.argmax(s)], flush=True)
        np.savez(name, z=z, n=T.n, r=T.r, exact=1, v=cur, x=x, a=s, t=value)
        if s.max() <= 1.0e-12:
            break
        h0 = x[s > 1e-12]
        cur = np.vstack([cur, h0])
        A = np.vstack([A, T.orbit(h0)])
    return z


if __name__ == "__main__":
    r, k, N = map(int, sys.argv[1:4])
    tighten(Kernel(r, 2160), k=k, N=N, name=sys.argv[4])
