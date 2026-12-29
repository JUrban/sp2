import numpy as np
from scipy.optimize import linprog

for k, z in np.load("fourG.npz").items():
    globals()[k] = z
a0, a2, a3, aC, a5, aX = sel
print("check", s[aC], s[aX], L.sum(), s[L].sum())


def solve(alpha):
    L = len(s)
    B = [(None, 0)] * L
    B[a0] = (None, None)
    B[a3] = B[a2] = (None, None)
    B[aC] = (0, None)
    B[aX] = (None, None)
    B[a5] = (None, None)
    # x= physical coefficient * shell size
    E = np.eye(L)
    u = E[aX] * s[aC] / s[aX] - E[aC]
    v = E[a5] * s[aC] / s[a5] - E[aC] * alpha
    A = np.vstack([-F / s * 256, u, v])
    z = linprog(
        -np.ones(L),
        A,
        np.zeros(len(A)),
        [(E[a0] + E[aC])],
        [1.0],
        bounds=B,
        options=dict(
            threads=1, primal_feasibility_tolerance=1.0e-9, dual_feasibility_tolerance=1.0e-9
        ),
    )
    print("alpha", alpha, -z.fun)
    q = z.x
    print(
        [
            (int(i), int(norm[i]), int(Lmask[i]), round(float(q[i]), 6))
            for i in np.flatnonzero(abs(q) > 1.0e-8)
        ]
    )
    print(
        [
            (int(i), round(float(-z.ineqlin.marginals[i]), 5))
            for i in np.flatnonzero(z.ineqlin.marginals < -1.0e-8)
        ]
    )
    return z


Lmask = L.copy()
for alpha in [0, 0.02, 1 / 16]:
    z = solve(alpha)
