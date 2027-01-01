import os, sys, math, itertools
import numpy as np
from scipy.special import betainc
from pathlib import Path

p = (
    Path(__file__).resolve().parents[2]
    if (Path(__file__).resolve().parents[2] / "tier").exists()
    else Path(sys.argv[1])
)
import runpy

_reader = runpy.run_path(str(p / "tier" / "profile.py"))
extract, scale = _reader["extract"], _reader["scale"]
V = np.pi**8 / math.factorial(8)
theta, gauss = np.polynomial.legendre.leggauss(24)


def model(path):
    u, M = extract(path)
    D = 4 + u
    data = np.load(path)
    N = 65535
    T = float(data["T"])
    a, b, c = data["x0"].T
    G = 4 + 4 * (T - 1) * (1 - np.array([a, a * b, a * b * c]))
    ok = a * b > 1e-10
    count = N * 100 * data["dx0"][ok] / (a[ok] ** 2 * b[ok]) ** int(data["h"])
    G = G[:, ok]
    x, y, z = data["x1"].T
    r, s = 1 + (T - 1) * x, 1 + (T - 1) * y
    lo = -2 * np.sqrt(r * s)
    d = r + s - lo - z * (r + s - T - lo)
    ok = (1 - x) * (1 - y) > 1e-10
    count = np.r_[
        count, N * 100 * data["dx1"][ok] / ((1 - x[ok]) * (1 - y[ok])) ** int(data["h"])
    ]
    G = np.c_[G, 4 * np.array([r, s, d])[:, ok]]
    mask = (data["X"] > 0) & (data["X"] < 45.0)
    t = data["X"][mask]
    M = np.r_[M, data["dX"][mask] * np.exp(t / 2) / scale(t, len(data["z"]) - 1)]
    D = np.r_[D, t / float(data["sigma"]) * 4]
    eps = float(data["eps"])
    neck = float(data["neck"])
    delta = 0.5 * d - 1.0
    v = np.maximum.reduce(
        [np.zeros_like(delta), delta, np.minimum(1 / 30, 6 * (delta + 0.0252))]
    )
    for n in (30, 26, 22, 18, 16):
        v = np.maximum(
            v, np.minimum(1 / 16, (2 * n - 30.0 + 23.3 * delta / neck) / (n * n))
        )
    for n in range(1, 16):
        p0 = 1 / (n + 1)
        v = np.maximum(v, np.minimum(1 / n, p0 + p0 / eps * (delta - p0)))
    for b0 in [0.33, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5]:
        av = ((1 / 15 + b0**2) - (1 - delta) * ((1 - 2 * b0) / 15 + b0**2)) / (
            1 + b0
        ) ** 2
        v = np.maximum(v, av)
    width = neck + (eps - neck) * np.clip((abs(delta) - 0.026) / 0.024, 0, 1)
    price = np.clip(v, 0, 1) * np.maximum(0, 1 - (r + s - 2) / width)
    M = np.r_[M, 2 * N * 100 * data["dx1"] * price]
    D = np.r_[D, 4 * d]
    ok = (G.max(axis=0) < 17) & (count > 1e-2)
    return D, M, G[:, ok], count[ok]


def pair(D, r):
    return betainc(8.5, 0.5, np.maximum(0, 1 - D / (4 * r * r)))


def triple(G, r):
    v = np.zeros(G.shape[1])
    for i in range(3):
        a, b, c = np.roll(G, i, axis=0)
        t = np.sqrt(a) / (2 * r)
        l = np.arcsin(np.clip((b + c - a) / (2 * np.sqrt(b * c)), -1, 1))
        u = np.arccos(np.minimum(t, 1))
        L = np.maximum(l, -u)
        d = np.maximum(u - L, 0) / 2
        m = L[:, None] + (theta[None, :] + 1) * d[:, None]
        v += d / np.pi * (np.maximum(0, 1 - (t[:, None] / np.cos(m)) ** 2) ** 8 @ gauss)
    return v


if __name__ == "__main__":
    D, M, G, H = model(p / "tapered" / "fit.npz")
    print(
        "masses",
        [
            (round(float(d), 5), round(float(m)))
            for d, m in zip(D, M)
            if d > 6.44 and d < 9 and m > 500
        ],
    )
    for title, m, d, g, h, rho in [
        ("taper", M, D, G, H, 0.02232764 / V),
        (
            "BW",
            np.array([4320, 61440, 522720]),
            np.array([4, 6, 8]),
            np.array([[4], [4], [4]]),
            np.array([4320 * 280 / 6]),
            1 / 16,
        ),
    ]:
        print(title)
        for r in np.r_[
            np.arange(1.2, 1.411, 0.01),
            [np.sqrt(2 - 2 / k) - 1e-7 for k in range(4, 13)],
        ]:
            f = V * r**16
            a = f * rho
            b = a * 0.5 * (m @ pair(d, r))
            c = a * (h @ triple(g, r))
            k = math.floor(2 / (2 - r * r))
            print(
                "%.4f %2d %.5f %.5f %.5f u %.5f %.5f minK %.2f"
                % (
                    r,
                    k,
                    a,
                    b,
                    c,
                    (a - b + 3 * c / k) / rho,
                    (a - b + c) / rho,
                    3 * c / (1 - a + b),
                )
            )
