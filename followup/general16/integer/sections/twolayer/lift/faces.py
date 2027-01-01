"""Evaluate a candidate on corner strata, including zeros and derivatives."""

from sample import axis
import sys, numpy as np, os
from tor import polynomials


def load(path):
    v = np.load(path)
    X = v["X"]
    L, q, C, I = axis(X)
    i, j = np.triu_indices(54)
    s = np.argsort(q[i] + q[j], kind="stable")[: len(v["multipliers"])]
    a, b = i[s], j[s]
    M = np.zeros((54, 54))
    M[a, b] = -16 * v["multipliers"]
    return 0.5 * (M + M.T), C


def stratum(x, v, n, k=1):
    return [1.0] * int(8 - n - k * (v == 1)) + ([x] * k) + [0.0] * int(n - k * (v == 0))


def allcorners():
    # ordered 00+, 1,...,8,00-
    X = np.array([[2] * (8 - n) + [-2] * n for n in range(9)])
    return axis(X)[0]


def display(M, C):
    V = allcorners()
    for i, j in zip(*np.where(abs(np.triu(M)) > 1.0e-9)):
        print(C[i], C[j], round(M[i, j] * (1 + (i != j)), 7))
    print(np.round(V @ M @ V.T, 4))
    x = 1.0e-3
    for v in [0, 1]:
        T = []
        L = []
        for i in range(10):
            n = i % 9
            sgn = 1 if i != 9 else -1
            if (v == 0 and n == 0) or (v == 1 and n == 8):
                T.append(V[i])
                L.append(V[i])
                continue
            u = stratum(x if v == 0 else np.sqrt(1 - x * x), v, n)
            F = polynomials(4 * np.array([[1.0] * 8, u]) ** 2 - 2, 32)[0]
            y = F[1 if sgn == 1 else 3] / F[0]
            T.append(y)
            L.append(0.5 * (F[1] + F[3]) / F[0] if v == 0 else y)
        A = (np.array(L) - V) @ M @ V.T / x**2
        B = (np.array(T) - L) @ M @ V.T / x
        if v == 0:
            print("first", np.round(B[1], 5))
        print(v, "second")
        for i in range(10):
            J = np.where(abs(V[i] @ M @ V.T) < 1.0e-7)[0]
            if np.any(abs(A[i, J]) > 1.0e-7):
                print(i, J, np.round(A[i, J], 5))


if __name__ == "__main__":
    display(*load(sys.argv[1]))
