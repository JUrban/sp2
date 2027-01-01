"""Numerical primal moments. Scale density relative to Barnes-Wall."""

from cells import np, sys, membership
import cvxpy as cp
import os


def matrices(path):
    f = np.load(path)
    V = f["V"]
    names = f["names"]
    n = (V * V).sum(1) // 4
    L = membership(V)
    # compare spectra of random combinations to skip duplicate tests
    rng = np.random.default_rng(16)
    u = rng.normal(size=len(n))
    keep = {}
    for k in f.files:
        if k in ["V", "names"] or k.startswith("Q"):
            continue
        A = f[k]
        eig = np.linalg.eigvalsh(np.einsum("ijk,i->jk", A, u))
        key = tuple(np.round(eig, 6))
        if key in keep:
            continue
        keep[key] = (k, A)
    return V, names, n, L, dict(keep.values())


def run(path, which, arg):
    V, names, n, L, T = matrices(path)
    assert [int((n == i).sum()) for i in (0, 2, 3, 4, 5)] == [1, 1, 1, 2, 1]
    h = np.array([i == 4 and (1 if ok else 120) or 0 for i, ok in zip(n, L)])
    rho = cp.Variable()
    c = cp.Variable(len(n))
    if os.getenv("LIST"):
        T = {k: A for k, A in T.items() if k[:2] in os.environ["LIST"]}
    F = [c[n == 0] == 1, c[n == 2] == 0, c[n == 3] == 0, c >= 0, c <= 1]
    if arg < 0:
        F.append(c[n == 5] == 0)
    if arg != -2:
        F.append(h @ c + 512 * max(arg, 0) * cp.sum(c[n == 5]) <= 1)
    if which != "max":
        F.append(rho == 1)
        if any(k in T for k in ("d0_0", "h0_0", "a0_0")):
            f = np.load(path[3:])
            k = next(k for k in ["h0", "d0", "a0"] if k in f)
            A = f[k]
            w = np.array([512, 16, 1] + [0] * (len(A) - 3))
            eq = np.einsum("ijk,j->ik", A, w) / np.diag(A[:, :, 0])[:, None]
            F.append(eq @ c == 512)
            if "GRAD" in os.environ:
                D = np.array([0, 2, 3, 4, 4, 5][: len(A)])
                B = np.array([0, 12, 1, 0, 0, 0][: len(A)])
                uv = (D[:, None, None] + D[None, :, None] - n) * 0.5
                q = np.einsum("ijk,j,ijk->ik", A, B, uv) / np.diag(A[:, :, 0])[:, None]
                F.append(q[1:] @ c == 0)
        if which == "n4":
            obj = -h @ c
        elif which == "n7":
            obj = cp.sum(c[n == 7])
        elif which == "period":
            # the doubled Barnes-Wall contacts
            S = [
                i
                for i, v in enumerate(V)
                if n[i] == 16 and np.all(v % 2 == 0) and membership(v[None, :] // 2)[0]
            ]
            assert len(S) == 1
            obj = 1 - c[S[0]]
        elif which == "other":
            F.append(h @ c == 1)
            obj = cp.sum(c[n == 7])
        else:
            raise ValueError(which)
    else:
        obj = rho
    for k, A in T.items():
        m = A.shape[1]
        Q = A.reshape(len(n), -1)
        W = cp.reshape(Q.T @ (c - rho / 256), (m, m), order="C")
        F += [W >> 0]
    p = cp.Problem(cp.Maximize(obj), F)
    z = p.solve(
        solver="CLARABEL",
        tol_gap_abs=1.0e-8,
        tol_gap_rel=1.0e-8,
        tol_feas=1.0e-8,
        max_iter=150,
        verbose=False,
    )
    print("result", len(T), which, arg, p.status, z, flush=True)
    if c.value is not None:
        print(
            " ".join(
                t + "=" + str(round(x, 8))
                for t, x in zip(names, c.value)
                if abs(x) > 1.0e-8 and int(t.split("/")[0]) <= 9
            )
        )
        np.savez("primal" + which + str(arg), r=rho.value, c=c.value, V=V, names=names)


if __name__ == "__main__":
    path = sys.argv[1]
    for arg in sys.argv[2:]:
        a, b = arg.split(":")
        run(path, a, float(b))
