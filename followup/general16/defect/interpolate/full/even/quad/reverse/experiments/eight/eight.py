from eight_sdp import pol
import numpy as np
from itertools import combinations_with_replacement
from scipy.optimize import linprog


def stars(Z, log=False):
    S = []
    for t in Z:
        K = []
        for y in combinations_with_replacement(Z, 8):
            if abs(sum(y) + 6 * t) > 1e-10 or np.dot(y, y) > 8 + 4 * t * t + 1e-9:
                continue
            if t == 4 and not all(j == -3 for j in y):
                continue
            if t == -3:
                if list(y) != [2] * 7 + [4]:
                    continue
            elif max(y) >= 4:
                continue
            if max(y) >= 4 and y.count(4) > 1:
                continue
            ids = [i for i in range(len(Z)) for j in range(8) if y[j] == Z[i]]
            K.append(np.bincount(ids, minlength=len(Z)))
        if log:
            print("t", t, "k", len(K), *K[:6])
        S.extend([(t, k) for k in K])
    return S


def test(step=2, log=False):
    Z = np.array(
        [-3.0] + [i / step for i in range(-2 * step, step + 1) if i <= -step or i >= 0] + [2, 4.0]
    )
    S = stars(Z, log)
    T = np.array([t for t, k in S])
    K = np.array([k for t, k in S])
    E = [1.0 * (T == 4)]
    rhs = [1]
    for i, a in enumerate(Z):
        for j, b in enumerate(Z[:i]):
            E.append(K[:, j] * (T == a) - K[:, i] * (T == b))
            rhs.append(0)
    D = [pol(16, T / 4, i) for i in range(1, 37)]
    # For two vertices z,x and Y=neighbors of x, sum conditional positive kernels.
    # If t in K and product -3 then Y cap fixed relative to local z.
    r = linprog(-np.ones(len(T)), -np.array(D), np.zeros(len(D)), np.array(E), rhs)
    print(
        step,
        len(Z),
        len(S),
        r.success,
        r.message
        if r.x is None
        else (-r.fun, np.round(np.bincount(np.searchsorted(Z, T), weights=r.x), 3)),
    )
    if log and r.x is not None:
        for t, k, x in zip(T, K, r.x):
            if x > 0.001:
                print(t, k, round(x, 3))
    return Z, S


if __name__ == "__main__":
    for i in [1, 2, 3, 4]:
        test(i, i == 2)
