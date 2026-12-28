"""Evaluate the 24-dimensional magic function from arXiv:1603.06518 and the three theta averages."""

import numpy as np
from math import pi
from functools import lru_cache


def sigma(k, n):
    return sum(i**k for i in range(1, n + 1) if n % i == 0) if n > 0 else 0


def e8(n):
    return 240 * sigma(3, n) if n else 1


def series(n=60):
    # q=e^(-pi t), shift by four exponents after dividing out the polar term
    def mult(*args):
        r = args[0]
        for a in args[1:]:
            r = np.convolve(r, a)[:n]
        return r

    def ep(k):
        a = np.zeros(n, object)
        a[0] = 1
        for j in range(1, n // 2):
            a[2 * j] = {2: -24, 4: 240, 6: -504}[k] * sigma(k - 1, j)
        return a

    E2, E4, E6 = map(ep, (2, 4, 6))
    E62 = mult(E6, E6)
    E43 = mult(E4, E4, E4)
    l1 = 48 * mult(E6, E4, E4)
    l2 = -49 * E43 + 25 * E62
    denom = np.zeros(n, object)
    denom[0] = 1
    for j in range(2, n, 2):
        for k in range(48):
            for i in range(j, n):
                denom[i] += denom[i - j]
    phi = mult(denom, 25 * mult(E43, E4) - 49 * mult(E62, E4) + mult(l1, E2) + mult(l2, E2, E2))
    t1 = mult(denom, -6 * l1 - 12 * mult(l2, E2))
    t2 = mult(denom, 36 * l2)
    a = np.zeros(n, object)
    c = np.zeros(n, object)
    c[0] = 1
    for i in range(1, n):
        if i * i < n:
            c[i * i] = 2 * (-1) ** i
        if i * (i - 1) < n:
            a[i * (i - 1)] = 1
    a = np.r_[0, 16 * mult(a, a, a, a)[:-1]]
    c = mult(c, c, c, c)

    def psi(b, d):
        return mult(denom, b, b, b, b, b, 7 * mult(d, d) + 7 * mult(b, d) + 2 * mult(b, b))

    pI = psi(c, a)
    pS = -psi(a, c)
    assert list(phi[0:7]) == [0] * 6 + [-3657830400]
    assert list(pI[:7]) == [2, 0, -464, 0, 172128, -3670016, 47238464]
    assert list(pS[:7]) == [0] * 5 + [-7340032, 0]
    assert list(t1[:5]) == [0, 0, 725760, 0, 113218560]
    assert list(t2[:5]) == [-864, 0, -2218752, 0, -223140096]
    return np.asarray([phi, t1, t2, pI, pS], float)


def build(q=180, n=60, fourier=False):
    from scipy.special import roots_legendre

    phi, t1, t2, pI, pS = series(n)
    sign = 1 if fourier else -1
    A = (t2 + 432 * sign * pI) / (28304640 * pi)
    B = t1 / 28304640
    C = pi * phi / 28304640
    D = C - sign * pS / (65520 * pi)
    x, w = roots_legendre(q)
    x = (1 + x) * 0.5
    k = np.arange(n) - 4
    h = (x**10 * 0.5 * w) * (np.exp(-np.pi / x[:, None] * k[5:]) @ D[5:])
    use_tail = np.arange(4, n)

    # remove polar terms s=4,2 and handle by sinc
    def f(s):
        vals = np.asarray(s, float)
        sh = vals.shape
        y = np.where(vals == 0, 1, vals).reshape(-1, 1)
        low = np.exp(-pi * y * x) @ h
        z = pi * (y + k[use_tail])
        r = 1 / z
        high = np.sum(
            np.exp(-z)
            * r
            * (A[use_tail] + B[use_tail] * (1 + r) + C[use_tail] * (1 + 2 * r + 2 * r * r)),
            axis=1,
        )
        a = y[:, 0]
        sn = np.sin(pi * a * 0.5)
        sn = np.where((a % 2) == 0, 0, sn)
        total = (low + high) * sn**2
        for j in [0, 2]:
            if A[j] == B[j] == 0:
                continue
            u = a + k[j]
            z = pi * u
            total += 0.25 * np.sinc(0.5 * u) ** 2 * np.exp(-z) * ((A[j] + B[j]) * z + B[j])
        total = np.where(vals.reshape(-1) == 0, 1, total)
        total = np.where((a >= 4) & ((a % 2) == 0), 0, total)
        return total.reshape(sh)

    return f


def layer(f, s, H=100):
    h = np.arange(H)
    p = np.asarray(s, float)
    j = [e8(int(k)) for k in h]
    n = np.array([e8(int(k // 4)) if k % 4 == 0 else 0 for k in h])
    b = (h % 2) * j
    c = np.array(j) - n - b
    fc = f(p[..., None] * 0.5 + h)
    return np.stack((fc @ n, (fc @ b) / 120, (fc @ c) / 135), axis=-1)


def kernel(f, s, H=100):
    s = np.asarray(s, float)
    A = layer(f, s, H=H)
    k = A @ np.array([1.0, 120.0, 135.0]) / 256
    v = np.where(
        s == 0,
        A[..., 0],
        np.where(s < 6, A[..., 2], np.where(s < 8, A[..., 1:].max(axis=-1), A.max(axis=-1))),
    )
    return k, v - k, -v


if __name__ == "__main__":
    f = build()
    print("Physical F", f(np.arange(1, 13.5, 0.5)))
    print("Fourier F", build(fourier=True)(np.arange(1, 13.5, 0.5)))
    s = np.r_[0.0, np.arange(4, 17.1, 0.5)]
    a = layer(f, s)
    k, W, g = kernel(f, s)
    for i, y in enumerate(s):
        print("%.2f" % y, " ".join("%12.6g" % v for v in [*a[i], k[i], W[i], g[i]]))
