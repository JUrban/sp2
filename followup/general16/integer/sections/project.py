from one import single
import numpy as np
from triangle import gegen
from scipy.optimize import linprog


def test(F, q, paired=False, even=False):
    g = gegen(8, np.arange(-2, 3) / 2.0, 4)
    d = np.array(q)
    F = np.array(F, dtype=float)
    F /= F[0].copy()
    a, b = np.indices((10, 5))
    ok = (d[a] + 4 - b >= 4) | ((a == 0) & (b == 4))
    if even:
        ok &= (d[a] + 4 - b) % 2 == 0
    a, b = a[ok], b[ok]
    mat = (F[:, None, a] * g[None, :, b]).reshape(-1, len(a))
    eq = [(a == 0) & (b == 4)]
    if paired:
        eq.append((a == 0) & (b == 0))
    c = linprog(
        -np.ones(len(a)), -mat, np.zeros(len(mat)), np.stack(eq).astype(float), np.ones(len(eq))
    )
    print("paired", paired, "even", even, "count", -c.fun, "factor", -c.fun / 4096)
    if paired:
        u = np.zeros_like(ok, dtype=float)
        u[ok] = c.x
        print(np.round(u, 3))
    return c


if __name__ == "__main__":
    F, q = single()
    for pa in [True, False]:
        for ev in [True, False]:
            test(F, q, pa, ev)
