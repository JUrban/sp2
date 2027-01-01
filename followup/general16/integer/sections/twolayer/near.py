from one import single
import numpy as np
from itertools import combinations_with_replacement
from scipy.optimize import linprog


def cubic(k=4, half=True):
    types = np.array(list(combinations_with_replacement(range(k // 2 + 1), 8)))
    t = 2 * np.cos(2 * np.pi * types / k)
    t1 = t.sum(axis=1)
    t2 = (t**2).sum(axis=1)
    t3 = (t**3).sum(axis=1)
    C = np.column_stack(
        [np.ones(len(t)), t1, (t1 * t1 - t2) / 2, (t1**3 - 3 * t1 * t2 + 2 * t3) / 6]
    )
    z = np.prod(2 * np.cos(np.pi * types / k), axis=1)
    if half:
        return np.vstack([np.column_stack([C, s * z]) for s in (1, -1)]), np.array([0, 1, 2, 3, 2])
    return C, np.arange(4)


def test(A, B, volume):
    F, d = A
    G, e = B
    i, j = np.where(d[:, None] + e <= 3)
    print(len(F), len(G), len(i))
    L = (F[:, None, i] * G[None, :, j]).reshape(-1, len(i))
    L[abs(L) < 1e-8] = 0
    c = linprog(-L[0], -L, [0] * len(L), bounds=[(1, 1)] + [(None, None)] * (len(i) - 1))
    print("denom", -c.fun, "target", volume, "ratio", -volume / c.fun)
    if not c.success:
        print(c.message)
        return
    print(list(zip(i.tolist(), j.tolist())), c.x.round(7))
    print((L @ c.x).min())
    return c


if __name__ == "__main__":
    F, t = single()
    E = (np.array(F)[:, [0, 1, 4, 3]], np.arange(4))
    for k in (4, 8, 16):
        A = cubic(k)
        test(A, E, 512)
        if k < 9:
            test(A, A, 64)
