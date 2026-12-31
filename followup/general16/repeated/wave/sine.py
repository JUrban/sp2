from scipy.optimize import linprog
import numpy as np
from sys import argv


def perm(N, chi=0):
    i = np.arange(1, N, 2)
    y = np.array([pow(int(x), -1, N) for x in i])
    z = np.where((i + 1) % 8 <= 2, 1, -1) if chi else np.ones(len(i))
    return i, y, z


def dual(h, chi=0):
    N = len(h)
    i, y, z = perm(N, chi)
    c = np.fft.fft(h)
    f = 0 * c
    f[y] = c[i] * z
    return np.fft.ifft(f).real


def matrix(N, chi):
    # row operator on odd anti-periodic functions, input positions 1..N/4
    d = N // 4
    a = np.arange(1, d + 1)
    i, y, z = perm(N, chi)
    m = np.sin(2 * np.pi / N * np.outer(a, i)) * z
    u = np.sin(2 * np.pi / N * np.outer(y, a)) * 4 / N
    u[:, -1] *= 0.5
    return m @ u


def check(l, chi, allflag=True):
    N = 1 << l
    d = N // 4
    h = np.r_[0, np.ones(2 * d - 1), 0, -np.ones(2 * d - 1)]
    v = dual(h, chi)
    if not allflag:
        return v
    m = matrix(N, chi)
    diff = abs(m @ np.ones(d) - v[1 : d + 1]).max()
    assert diff < 1e-8, diff
    A = np.r_[m, -m]
    R = linprog(np.r_[np.zeros(d), 1], np.c_[A, -np.ones(2 * d)], np.zeros(2 * d), bounds=(1, None))
    x = R.x[:-1]
    print(
        l, chi, abs(v).max(), R.fun, np.max(x), np.sum(x > 1.00001), abs(v[1::2]).max(), flush=True
    )
    return x


if __name__ == "__main__":
    for l in range(3, int(argv[1])):
        for c in range(2):
            check(l, c, l < 11) if l < 11 else print(l, c, abs(check(l, c, False)).max())
