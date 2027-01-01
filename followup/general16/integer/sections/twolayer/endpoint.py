"""Continuous endpoint tests. t=2 cos, z=cos half angle. B vanishes at the two last corners."""

import numpy as np
from scipy.optimize import linprog
from tor import polynomials


def samples(k=17):
    # Orbits with equal floating entries
    return np.array(
        [
            [2] * a + [s] * i + [-2] * (8 - a - i)
            for a in range(9)
            for i in range(9 - a)
            for s in (np.linspace(2, -2, k + 1)[1:k] if i > 0 else [0])
        ]
    )


def select(Q, extended):
    G, d, W = polynomials(samples(1), Q)
    i, j = np.triu_indices(len(W))
    a, b = i[d[i] + d[j] <= Q], j[d[i] + d[j] <= Q]
    if not extended:
        I = (
            [((0, 0), k) for k in [(0, 0), (1, 0), (2, 0), (3, 0), (1, 1), (2, 1)]]
            + [((1, 0), k) for k in [(1, 0), (2, 0), (1, 1), (2, 1), (0, 2)]]
            + [((2, 0), k) for k in [(3, 0), (0, 2)]]
            + [((1, 1), (1, 1))]
            + [((0, -1), k) for k in [(0, 0), (1, 0), (3, 0), (1, 1)]]
        )
        J = {tuple(sorted((W.index(i), W.index(j)))) for i, j in I}
        mask = np.array([(r, s) in J for r, s in zip(a, b)])
        a, b = a[mask], b[mask]
    return a, b, d, W


def sharp(Q=10, n=20, extended=False, custom=None):
    a, b, d, W = select(Q, extended)

    # First factor with exactly one zero moving to first order in z.
    def ap(X, Y):
        return X[:, a] * Y[:, b] + X[:, b] * Y[:, a]

    def norm(X, Y):
        return ap(X, Y) / 2 / V

    X = samples(1)
    G = polynomials(X, Q)[0]
    V = np.sqrt(G[8, a] * G[8, b])
    C = norm(G[[8]], G[[8]])
    # derivative at frequency 7 pluses, 1 minus
    deriv = G[8].copy() * 0
    for i, (r, s) in enumerate(W):
        if s == -1:
            deriv[i] = 256 * np.polyval(
                (np.poly1d([1, 1]) ** 7 * np.poly1d([-3, 1])).c[-1 - r : -r or None], 1
            )
    E = norm(deriv[None, :], G[[1]])
    E = np.vstack([E, C, np.eye(len(a))[0]])
    h = [0, 64, 1]
    F = polynomials(samples(n), Q)[0] if custom is None else custom(W)
    F = F[np.unique(F.round(8), axis=0, return_index=True)[1]]
    print("grid", n, len(F), len(W), len(a), flush=True)
    M = np.zeros((len(W), len(W)))
    p, q = np.triu_indices(len(G))
    A = norm(G[p], G[q])
    for step in range(100):
        D = d[a] + d[b]
        c = linprog(
            np.zeros(len(a)),
            -A,
            np.zeros(len(A)),
            E,
            h,
            method="highs-ipm",
            options={"time_limit": 15},
            bounds=[(None, None if i < 4 else 0) for i in D],
        )
        if not c.success:
            print(c.message)
            return
        M.fill(0)
        M[a, b] = c.x / V
        M = (M + M.T) / 2
        score = F @ M @ F.T
        worst = np.unravel_index(score.argmin(), score.shape)
        print(step, len(A), score.min(), worst, flush=True)
        if score.min() > -1e-8:
            break
        worst = np.argpartition(score.ravel(), 79)[:80]
        p, q = np.unravel_index(worst, score.shape)
        good = score[p, q] < -1e-8
        A = np.concatenate([A, norm(F[p[good]], F[q[good]])])
    for m, r, s in zip(c.x / V, a, b):
        if abs(m) > 1e-10:
            print(W[r], W[s], round(m / (1 + int(r != s)), 10))
    return W, M


if __name__ == "__main__":
    for e in [False, True]:
        sharp(10, 36, e)
