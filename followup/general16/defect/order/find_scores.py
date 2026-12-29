"""Optional search for the height thresholds. The cap checks are independent of this fit."""

from pathlib import Path
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import betainc, beta


def tail(z, d=14):
    return 0.5 - 0.5 * np.sign(z) * betainc(0.5, (d - 1) / 2, np.clip(z * z, 0, 1))


def den(z, d=15):
    return np.maximum(0, (1 - z * z)) ** ((d - 3) / 2) / beta(0.5, (d - 1) / 2)


def iprob(U, B, rho, m=52):
    x, w = leggauss(m)
    k = U[..., None] + (1 - U[..., None]) * (x + 1) * 0.5
    rho = np.clip(rho, -1, 1)
    r = (B[..., None] - rho * k) / np.sqrt(np.maximum(1e-12, (1 - rho * rho) * (1 - k * k)))
    return np.sum(den(k) * tail(r) * w * 0.5 * (1 - U[..., None]), axis=-1)


def rho1(s, c, b=None):
    b = b if b is not None else c
    return (s - c * b / 4) / np.sqrt((4 - c * c / 4) * (4 - b * b / 4))


def rho2(s, c, b=None):
    b = b if b is not None else c
    return (-b + c * s / 4) / np.sqrt((4 - c * c / 4) * (4 - s * s / 4))


def gen(c=1.8, p=105, H=200):
    t = (np.arange(10, H - 15) + 0.5) / H
    h = t * 2
    S = np.array([2.0, 1.0, 0.0, -1.0, -c])
    u = np.linspace(0.39, 0.91, 131)
    pb = tail(u, 15)
    rb = np.array([rho1(s, c) for s in S])
    rd = np.array([rho2(s, c, c) for s in S[:2]])
    B = np.array([iprob(u, u, r) for r in rb])

    def axes(s):
        return h / np.sqrt(4 - h * h) * np.sqrt((4 - s) / (4 + s))

    D = np.array([iprob(u[:, None], axes(s), r, m=23) for s, r in zip(S[:2], rd)])
    w = np.array([p, 180, 145, 30, 6])
    L = (D * w[:2, None, None]).sum(axis=0)
    E2 = w @ B
    K = np.arange(1, 36)[:, None, None]
    cost = (2 * (pb[:, None] - L) - E2[:, None] / K) / (K + 1)

    ix = cost.max(axis=0).argmax(axis=0)
    k = cost.max(axis=1).argmax(axis=0) + 1

    return np.c_[np.rint(u[ix] * 1000), k].astype(int).tolist()


if __name__ == "__main__":
    # Use two estimates for the number of partners at product two.
    # This is only a way of proposing thresholds for the rigorous tests.
    data = [gen(p=p) for p in (80, 115)]
    print(
        "Both score tables reproduced",
        data == json.loads(Path(__file__).with_name("scores.json").read_text()),
    )
