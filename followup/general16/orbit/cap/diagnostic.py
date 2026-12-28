"""Floating-point experiment. The dual values are numerical, not packing statistics."""

from pathlib import Path
import numpy as np
from patterns import bands

root = Path(__file__).resolve().parents[2]
N = 65535


def lag(d, s):
    A = [np.ones(len(s)), 1 - s / 8]
    for j in range(1, d):
        A.append(((2 * j + 8 - s) * A[-1] - j * A[-2]) / (j + 8))
    return np.stack(A, axis=-1)


def mask(a):
    return (a >= 1.99984) & (a <= 2.0018)


def outside(a):
    return ~np.logical_or.reduce([(a >= float(l)) & (a <= float(r)) for l, r in bands])


def shares(f, d, u):
    # Only use on [1.99984,2.0018], where the width equals neck.
    assert mask(d).all()
    D = 0.5 * d - 1
    e = float(f["eps"])
    b = float(f["neck"])
    v = D.copy()
    for r in (30, 26, 22, 18, 16):
        v = np.maximum(v, np.minimum(1 / 16, (2 * r - 30.14 + 21.9 * D / b) / (r * r)))
    for i in range(1, 16):
        p0 = 1 / (i + 1)
        v = np.maximum(v, np.minimum(1 / i, p0 + p0 / e * (D - p0)))
    for q in [0.33, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5]:
        av = ((1 / 15 + q * q) - (1 - D) * ((1 - 2 * q) / 15 + q * q)) / (1 + q) ** 2
        v = np.maximum(v, av)
    return np.clip(v, 0, 1) * np.maximum(0, 1 - u / b)


def run(name):
    f = np.load(root / name / "fit.npz")
    T = float(f["T"])
    degree = len(f["z"]) - 1
    assert T == 1.61 and int(f["h"]) == 1 and float(f["sigma"]) == 16
    r = 1 + (T - 1) * f["Y"]
    scal = (
        np.maximum(1, np.max(abs(N * np.exp(-8 * r[:, None]) * lag(degree, 16 * r)), axis=1))
        ** -0.5
    )
    R = 1.00004
    n = N * (scal * f["dY"])[r <= R].sum()
    x, y, z = f["x0"].T
    S = np.array([1 + (1 - t) * (T - 1) for t in [x, x * y, x * y * z]])
    small = np.divide(100 * N * f["dx0"], x * x * y, out=np.zeros_like(x), where=x * x * y != 0)
    x, y, z = f["x1"].T
    u = 1 + x * (T - 1)
    v = 1 + y * (T - 1)
    d = (u + v + 2 * np.sqrt(u * v)) * (1 - z) + T * z
    w = (1 - x) * (1 - y)
    big = np.divide(100 * N * f["dx1"], w, out=np.zeros_like(x), where=w != 0)
    c = (u <= R) & (v <= R)
    pairs = big[c].sum()
    h = big[c & outside(d)].sum()
    for i in range(3):
        q = (S[(i + 1) % 3] <= R) & (S[(i + 2) % 3] <= R)
        pairs += small[q].sum()
        h += small[q & outside(S[i])].sum()
    m = mask(d)
    charge = 200 * N * f["dx1"][m] * shares(f, d[m], (u + v - 2)[m])
    a = f["X"]
    ray = a[mask(a / 16)]
    standalone = 0
    if len(ray):
        standalone = (
            f["dX"][mask(a / 16)] * np.exp(ray / 2) / np.max(abs(lag(degree, ray)), axis=1)
        ).sum()
    n2 = standalone + charge.sum()
    incidences = 2 * big[c & m].sum()
    moment = 2 * pairs + (1 - 2 * 7300) * n + 7300**2
    print(name)
    print("n %.3f, H %.3f, second moment about 7300 %.3f" % (n, h, moment))
    print("Endpoints %.3f, incidences %.3f" % (n2, incidences))
    print("Required b >= %.3f and b <= %.3f" % (incidences - 29 * n2, h + moment / 100))
    assert incidences - 29 * n2 > h + moment / 100


if __name__ == "__main__":
    for name in ("trace", "overlap"):
        run(name)
