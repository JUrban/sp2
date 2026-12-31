import numpy as np
from pathlib import Path
import math, os
from scipy.special import roots_legendre
from fractions import Fraction

G = Path(os.environ["G"]) if "G" in os.environ else Path(__file__).resolve().parents[2]
vol = np.pi**8 / math.factorial(8)


def radial(nodes, degree):
    a, b = np.ones(len(nodes)), 1 - nodes / 8
    scale = np.maximum(a, abs(b))
    for j in range(1, degree):
        a, b = b, ((2 * j + 8 - nodes) * b - j * a) / (j + 8)
        scale = np.maximum(scale, abs(b))
    return scale


def various(d):
    A = np.load(G / d / "fit.npz")
    t = A["X"]
    h = float(A["sigma"])
    Y = 1 + (float(A["T"]) - 1) * A["Y"]
    U = (
        A["dY"]
        * 65535
        / np.sqrt(np.maximum(1, 65535 * np.exp(-h * Y / 2) * radial(h * Y, len(A["z"]) - 1)))
    )
    mask = (t > 0) & (t <= 620)
    r = t[mask]
    m = A["dX"][mask] * np.exp(r / 2) / radial(r, len(A["z"]) - 1)
    N = 65535
    T = float(A["T"])
    ray, mass = r, m
    x, y, z = A["x1"].T
    r, s = 1 + (T - 1) * x, 1 + (T - 1) * y
    t = T + (1 - z) * (r + s + 2 * np.sqrt(r * s) - T)
    D = t / 2 - 1
    eps = float(A["eps"])
    b = float(A["neck"])
    v = np.maximum.reduce([D, np.zeros_like(D), np.minimum(1 / 30, 6 * (D + 0.0252))])
    for q in (30, 26, 22, 18, 16):
        v = np.maximum(v, np.minimum(1 / 16, (2 * q - 30 + 23.3 * D / b) / (q * q)))
    for n in range(1, 16):
        p = 1 / (n + 1)
        v = np.maximum(v, np.minimum(1 / n, p + p / eps * (D - p)))
    for a in [0.33, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5]:
        v = np.maximum(v, ((1 / 15 + a * a) - (1 - D) * ((1 - 2 * a) / 15 + a * a)) / (1 + a) ** 2)
    width = b + (eps - b) * np.clip((abs(D) - 0.026) / 0.024, 0, 1)
    w = v.clip(0, 1) * (1 - (r + s - 2) / width).clip(0)
    W = 2 * N * 100 * w * A["dx1"]
    return 4 * np.r_[Y, t, ray / h], np.r_[U, W, mass], float(A["val"]) / vol


def continuum(starts, b, ends, k):
    cut = np.unique(np.r_[starts, ends])
    x, w = roots_legendre(k)
    W = np.diff(cut)[:, None] * 0.5
    s = cut[:-1, None] + W * (1 + x)
    d = b[np.searchsorted(starts, s) - 1]
    return s.ravel(), (d * W * w * 8 * s**7).ravel()


def measures(name, limit=120, k=6):
    K = G / "uniqueness"
    E = np.arange(12, limit + 1, 3)
    if name == "cyclic":
        f = (K / "cyclic/data.txt").read_text().splitlines()
        rho = float(f[0]) / 1e12 / (16 * vol)
        a = np.array(f[1].split(), float) / 25
        b = np.array(f[2].split(), float) / 1e6
        s, m = continuum(np.array([0.0, (16 / 5) ** 2]), np.array([0.0, vol * rho]), E, k)
        return np.r_[a * a, s], np.r_[b, m], rho
    elif name == "all":
        f = (K / "allradii/levels.txt").read_text().splitlines()
        p = float(Fraction(f[0]))
        x, y = np.loadtxt(f[1:]).T
        s, m = continuum((x / 40) ** 2, y / 1e16, E, k)
        return np.r_[4.0, (13 / 5) ** 2, s], np.r_[8250 * p, 270000 * p, m], y[-1] / 1e16 / vol
    elif name == "bw":
        mul = np.zeros(limit // 2 + 1)
        for i in range(1, len(mul)):
            mul[i::i] += i**7
        eta = np.zeros_like(mul)
        eta[1] = 1.0
        for u in (1, 2):
            for i in range(u, len(eta), u):
                for _ in range(8):
                    eta[i:] -= eta[:-i]
        c = mul.copy()
        c[::2] += 16 * mul[: len(c[::2])]
        return 2 * np.arange(2, len(mul)), np.round((480 / 17) * (c - eta))[2:], 1 / 16
    return various(name)


def values(name):
    x, m, rho = measures(name)
    print(name, len(x), rho, "x16", rho * 16)
    for a in [0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75]:
        p = a**8 / rho
        w = p * np.exp(-np.pi * a * x) * m
        q = p + w.sum()
        v = w @ x * (np.pi * a / 8)
        print("%4.2f p=%.6f  theta: %.9f  moment: %.9f" % (a, p, q, v))


if __name__ == "__main__":
    for name in ["bw", "cyclic", "all", "tapered", "tier"]:
        values(name)
