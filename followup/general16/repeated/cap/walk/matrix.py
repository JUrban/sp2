"""Spectral matrix measures of the eight product relations on a saturated component."""

from angles import *
import cvxpy as cp
from scipy.linalg import null_space


def form(step=1, N=8, full=0):
    t = states(full)
    m = len(t)
    z = points(step, full)
    Z = zonal(t)
    type, K = profiles(full)
    c = []
    X = []
    v = cp.Variable(len(type), nonneg=True)
    ONE = np.ones((1, m))

    def total(thing):
        return sum(thing)

    D = np.eye(m)[type]
    E = D.T @ v
    # total top row is the normalized distribution of t over all ordered pairs
    moments = [np.eye(m), D.T @ (cp.multiply(v[:, None], K)), K.T @ cp.multiply(v[:, None], K)]
    moments[0] = cp.diag(E)
    c += [cp.sum(v) == 1, E[-1] >= 1 / 5600, E[-1] <= 1 / 300, moments[1] == moments[1].T]
    for a in z:
        rows = [np.eye(m)[0] - a * np.eye(m)[-1]]
        if a != 8:
            rows.append(np.ones(m))
        if a != -6:
            rows.append(t)
        U = null_space(np.array(rows))
        mat = cp.Variable((U.shape[1], U.shape[1]), PSD=True)
        X.append(U @ mat @ U.T)
    for i, tar in enumerate(moments):
        M = sum(x * (a**i) for x, a in zip(X, z))
        c.append(M == tar)
    W = cp.vstack([x[-1, :] for x in X])
    c += [W @ Z[2:].T >= 0]
    V = list(loops(z, N))
    for k, H in enumerate(V[3:], 3):
        q = H @ W
        c.append(q >= 0)
        if k == 3:
            c.append(q[(t > 0)] == 0)
    if os.getenv("FLOW"):
        # Q_k(A) nonnegative, so its counts of angles followed by an incident
        # edge admit a mixture of the same profiles on each angle.
        for k, H in enumerate(V):
            if k <= 1:
                continue
            f = cp.Variable(len(type), nonneg=True)
            c += [D.T @ f == H @ W, K.T @ f == (z * H) @ W]
    c.append(Z[2:] @ E >= 0)
    if a := os.getenv("FIX"):
        size = float(a)
        c += [E[-1] * size == 1.0, W[-1] * size == E]
    # top row from top measure, plus tr P_Y comparison
    if os.getenv("LB"):
        c.append(E[-1] <= 1 / float(os.getenv("LB")))
    return c, W, z, t, v, E


def run(step=1, N=8, full=0):
    c, W, z, t, v, E = form(step, N, full)
    for sense in (1, -1):
        p = cp.Problem(cp.Minimize(sense * 1000 * E[-1]), c)
        try:
            p.solve(
                solver="CLARABEL", max_threads=1, max_iter=150, verbose=bool(os.getenv("VERBOSE"))
            )
        except cp.SolverError as e:
            print(e, flush=True)
            continue
        print("case", step, N, full, p.status, p.value, flush=True)
        if v.value is None:
            continue
        a = W.value / E[-1].value
        print(
            "n",
            E[-1].value ** (-1),
            "counts",
            (E.value / E[-1].value).round(3),
            "rank(-6)",
            a[z == -6, -1] / E[-1].value,
            flush=True,
        )
        for k, H in enumerate(loops(z, 6)):
            print(k, np.round(H @ a, 4), flush=True)
        print("residual", max(abs(np.asarray(cc.violation())).max() for cc in c), flush=True)
        if path := os.getenv("SAVE"):
            np.savez(path + str(sense), v=v.value, t=t, z=z, w=a)
        if os.getenv("FIX"):
            break


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
