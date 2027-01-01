"""Exchange method on H x H frequencies. Positive f at short displacements only."""

from itertools import combinations_with_replacement
from scipy.optimize import linprog
import numpy as np


def polynomials(X, Q):
    # -> list indexed by (a,b), a steps of size one, b steps of size two,
    # or (j,-1), j steps of size 3/2 and the rest of size 1/2.
    s = {(0, 0): np.ones(len(X))}
    z = {(0, -1): np.prod(np.sqrt(2 + X), axis=1)}
    for t in X.T:
        for (i, j), v in list(s.items()):
            if i + 4 * j + 1 <= Q:
                s[i + 1, j] = s.get((i + 1, j), 0) + t * v
            if i + 4 * j + 4 <= Q:
                s[i, j + 1] = s.get((i, j + 1), 0) + (t * t - 2) * v
        for (i, _), v in list(z.items()):
            if 2 * i + 4 <= Q:
                z[i + 1, -1] = z.get((i + 1, -1), 0) + (t - 1) * v
    s.update(z)
    d = {k: (k[0] + 4 * k[1] if k[1] >= 0 else 2 + 2 * k[0]) for k in s}
    W = sorted(s, key=lambda k: (d[k], k[1]))
    G = np.stack([s[k] for k in W], axis=1)
    H = G.copy()
    H[:, [i for i, k in enumerate(W) if k[1] == -1]] *= -1
    return np.concatenate([G, H]), np.array([d[k] for k in W]), W


def grid(n):
    v = np.linspace(2, -2, n + 1)
    return np.array(list(combinations_with_replacement(v, 8)))


def run(n, Q=7):
    G, d, W = polynomials(grid(n), Q)
    F = G[np.unique(G.round(9), axis=0, return_index=True)[1]]
    F = np.vstack([G[0], F])
    print("grid", n, len(F), len(W), flush=True)
    i, j = np.triu_indices(len(W))
    a, b = i[d[i] + d[j] <= Q], j[d[i] + d[j] <= Q]
    D = d[a] + d[b]
    V = F[0, a] * F[0, b]
    U = np.sqrt(V)

    def apr(p, q):
        return (F[p[:, None], a] * F[q[:, None], b] + F[p[:, None], b] * F[q[:, None], a]) / 2 / U

    M = np.zeros((len(W), len(W)))
    initial = polynomials(grid(2), Q)[0]
    L = {tuple(x.round(6)): i for i, x in enumerate(F)}
    ids = np.array([L[tuple(x.round(6))] for x in initial])
    p, q = np.triu_indices(len(ids))
    A = apr(ids[p], ids[q])
    for step in range(50):
        c = linprog(
            -U,
            -A,
            np.zeros(len(A)),
            bounds=[(1, 1) if i == 0 else (None, None if i < 4 else 0) for i in D],
        )
        if not c.success:
            print(c.message)
            return
        M[a, b] = c.x / U
        M = (M + M.T) / 2
        score = F @ M @ F.T
        print(step, len(A), -c.fun, (64 / -c.fun), np.min(score), flush=True)
        M.fill(0)
        if score.min() > -1e-7:
            break
        worst = np.argpartition(score.ravel(), 159)[:160]
        p, q = np.unravel_index(worst, score.shape)
        good = score[p, q] < -1e-7
        A = np.concatenate([A, apr(p[good], q[good])])
    for m, r, s in zip(c.x / U, a, b):
        if abs(m) > 1e-10:
            print(W[r], W[s], round(m / (1 + int(r != s)), 10))


if __name__ == "__main__":
    for n in (4, 6):
        run(n)
