from pathlib import Path

src = Path(__file__).resolve().parents[2] / "edge" / "sample.py"


def insert(X, Y, U, triangles, quads, C):
    import numpy as np
    from itertools import permutations
    import os

    def g(t, u, v):
        return t * u * v - (t * t + u * u + v * v) / 24.0 + 1.0 / 256

    def h(t, u, v):
        return (t * t + u * u + v * v) / 3.0 - 1.0 / 16

    def formula(t, u, v):
        return np.array([g(t, u, v), h(t, u, v)])

    n = X[0]
    B = np.zeros((3, len(triangles)))
    D = np.zeros((2, len(quads)))
    for (i, j, k), l in triangles.items():
        if i == j == 4:
            t = 1 - k / 8.0
            B[:, l] = np.r_[formula(1, t, t) * 3, t * t - 1 / 16.0]
    for key, i in quads.items():
        a, b, c, d, e, f = key
        for around, other in [
            ((a, b, c), (d, e, f)),
            ((a, d, e), (b, c, f)),
            ((b, d, f), (a, c, e)),
            ((c, e, f), (a, b, d)),
        ]:
            if max(around) == 4:
                D[:, i] = len(set(permutations(other))) * formula(*[1 - t / 8.0 for t in other])
                break
    V = (15 / 16) * n + B[2] @ Y
    u = np.array([225 / 256, 15 / 16]) * n + B[:2] @ Y + D @ U
    cap = float(os.getenv("CAP", "776"))
    if cap:
        C.append((V - u[0] / cap) / 4320 >= 0.000004)
        C.append((V - u[1] / 6999) / 4320 >= 0.000004)
        C.append((u[0] / cap) / 4320 >= 0.000004)
    return V, u


s = src.read_text().replace(
    "    if beta == -1:", "    Vop,Uop=insert(X,Y,U,triangles,quads,C)\n    if beta == -1:"
)
exec(compile(s, str(src), "exec"), dict(__name__="__main__", __file__=str(src), insert=insert))
