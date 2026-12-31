"""Independent numerical audit by Gaussian quadrature, no proof step uses this."""

import numpy as np
from scipy.special import jv, roots_jacobi
import radial

V = np.pi**8 / 40320
r = float(radial.r)


def laguerre(model, x):
    n, d, v = model
    x = x * (np.pi**2 * d / n)
    a = np.exp(-x)
    b = a * (1 - x / 4)
    h = a * float(v[0]) + b * float(v[1])
    for i, c in enumerate(v[2:], 1):
        a, b = b, ((2 * i + 8 - 2 * x) * b - i * a) / (i + 8)
        h += float(c) * b
    return h


def omega(s):
    z = np.pi * np.sqrt(s)
    return 5040 * jv(7, 2 * z) / z**7


def nodes(t, n=48):
    x, w = roots_jacobi(n, 0, 7)
    return (x + 1) * (t / 2), w * (V * t**8 / 32)


def product(model, s, w, n=196):
    u, v = roots_jacobi(n, 6.5, 6.5)
    v /= sum(v)
    i, j = np.tril_indices(len(s))
    z = s[i, None] + s[j, None] - 2 * np.sqrt(s[i, None] * s[j, None]) * u
    out = np.zeros((len(w), len(w)))
    out[i, j] = laguerre(model, z) @ v
    out[j, i] = out[i, j]
    return np.sqrt(np.outer(w, w)) * out


def test(S=3.67, n=44):
    data, t = radial.data()
    s, w = nodes(S, n)
    for x, mass in data:
        if float(x) < S:
            s = np.r_[s, float(x)]
            w = np.r_[w, float(mass) / float(1 - t)]
    w *= float(1 - t)
    y, v = nodes(1)
    p = 7384 * omega(y * float(radial.q))
    u = omega(np.outer(s, y)) * np.sqrt(w)[:, None]
    D = r * ((u * (4 * v * p**2)) @ u.T)
    g = 0.0007
    a = g * r * r * (v @ (4 * p**4))
    c = g * r * (u @ (4 * v * p**3))
    print("band", S, "mass", w.sum(), "profile", a, 2 * np.linalg.norm(c))
    for j, f in enumerate(radial.models):
        b = sum(map(float, f[2])) * float(radial.rho) / r
        E = product(f, s, w)
        gap = b - np.linalg.norm(E - g * D) / r
        excess = np.linalg.norm(E) / r - b
        print(j, "excess", excess, "gap", gap)
        if S == 3.67:
            assert abs(a - 1149058.626) < 0.1 and 2 * np.linalg.norm(c) < 89000
            assert abs(gap - [746.9996700, 736.7047882][j]) < 0.001
            assert abs(excess - [969.0121364, 976.1878571][j]) < 0.001
        Z = b * np.eye(len(w)) - (E - g * D) / r
        z = np.linalg.eigvalsh(Z)
        minimizer = np.linalg.solve(Z, c)
        print("min eigen", z[0], "residual", a - c @ minimizer, "norm", np.linalg.norm(minimizer))


if __name__ == "__main__":
    test()
