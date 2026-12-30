"""Numerical accounting of the reverse kernel on two witnesses and a finite fit."""

from pathlib import Path
from math import pi, factorial
from fractions import Fraction
from kernel import Kernel, np, C
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parents[2]
V = pi**8 / factorial(8)


def radial(nodes, degree):
    a, b = np.ones(len(nodes)), 1 - nodes / 8
    scale = np.maximum(a, abs(b))
    for j in range(1, degree):
        a, b = b, ((2 * j + 8 - nodes) * b - j * a) / (j + 8)
        scale = np.maximum(scale, abs(b))
    return scale


def flat():
    """Recover weights multiplying evaluation of each physical radial polynomial."""
    A = np.load(ROOT / "flat/fit.npz")
    d = len(A["z"]) - 1
    N = 65535
    T = float(A["T"])
    h = float(A["sigma"])
    Y = 1 + (T - 1) * A["Y"]
    U = A["dY"] * N / np.sqrt(np.maximum(1, N * np.exp(-h * Y / 2) * radial(h * Y, d)))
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
    idx = (A["X"] > 0) & (A["X"] <= 550)
    X = A["X"][idx]
    M = A["dX"][idx] * np.exp(X * 0.5) / radial(X, d)
    return 4 * np.r_[Y, t, X / h], np.r_[U, W, M], float(A["val"]) / V


def continuum(starts, b, ends, k):
    cut = np.unique(np.r_[starts, ends])
    x, w = roots_legendre(k)
    W = np.diff(cut)[:, None] * 0.5
    s = cut[:-1, None] + W * (1 + x)
    d = b[np.searchsorted(starts, s) - 1]
    return s.ravel(), (d * W * w * 8 * s**7).ravel()


def measures(ends, k):
    K = ROOT / "uniqueness"
    f = (K / "allradii/levels.txt").read_text().splitlines()
    p = float(Fraction(f[0]))
    x, y = np.loadtxt(f[1:]).T
    s, m = continuum((x / 40) ** 2, y / 1e16, ends, k)
    yield "allradii", np.r_[4.0, (13 / 5) ** 2, s], np.r_[8250 * p, 270000 * p, m], y[-1] / 1e16 / V
    f = (K / "cyclic/data.txt").read_text().splitlines()
    rho = float(f[0]) / 1e12 / (16 * V)
    a = np.array(f[1].split(), float) / 25
    b = np.array(f[2].split(), float) / 1e6
    s, m = continuum(np.array([0.0, (16 / 5) ** 2]), np.array([0.0, V * rho]), ends, k)
    yield "cyclic", np.r_[a**2, s], np.r_[b, m], rho
    s, m = continuum(np.array([0.0]), np.array([V / 16]), ends, k)
    yield "reference", s, m, 1 / 16
    yield "flat", *flat()


def account(k):
    E = np.r_[4.0, 4.02, 4.1, 4.5, 5.0, 6.0:101.0:2.0]
    kernel = Kernel(k)
    for name, s, w, rho in measures(E, k):
        test = (s >= 4 - 1e-10) & (s < E[-1])
        s = s[test]
        w = w[test]
        f, g = kernel(s)
        print("%s k=%s rho=%.10f ratio=%.8f" % (name, k, rho, 16 * rho))
        print("  s range        mass       f       G          G+")
        bins = [(4, 4)] + list(zip(E[:11], E[1:12])) + [(E[11], E[-1])]
        for a, b in bins:
            u = (s == 4) if a == b else (s > 4) & (s >= a) & (s < b)
            print(
                "%5.2f-%5.2f %11.5g %9.5f %11.4f %11.4f"
                % (a, b, w[u].sum(), w[u] @ f[u], w[u] @ g[u], w[u] @ g[u].clip(0))
            )
        print(
            "total f %.8f G %.6f G_first %.6f abs_tail %.6f"
            % (w @ f, w @ g, w[s < 6] @ g[s < 6], w[s >= 6] @ abs(g[s >= 6]))
        )
        print(
            "required f %.8f G %.6f   estimated G slack %.6f"
            % (rho * 16 - 1, 4320 + C * (rho * 16 - 1), w @ g - 4320 - C * (rho * 16 - 1))
        )
        for c in [C, 5100, 5250, 5500, 5800, 6100, 6300, 6600, 7000, 8000]:
            h = g + (c - C) * f
            print(
                "c %6.1f K %.3f soft %.3f positive tail %.3f excess %.3f"
                % (
                    c,
                    w @ h,
                    w[s < 6] @ h[s < 6].clip(0),
                    w[s >= 6] @ h[s >= 6].clip(0),
                    w @ h - 4320 - c * (rho * 16 - 1),
                )
            )


if __name__ == "__main__":
    for k in (18, 30):
        account(k)
