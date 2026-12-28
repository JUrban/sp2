"""Floating-point experiment. The dual values are numerical, not packing statistics."""

from pathlib import Path
import numpy as np
from scalar import bands as initial, wide

root = Path(__file__).resolve().parents[1]
N = 65535


def lag(d, s):
    A = [np.ones(len(s)), 1 - s / 8]
    for j in range(1, d):
        A.append(((2 * j + 8 - s) * A[-1] - j * A[-2]) / (j + 8))
    return np.stack(A, axis=-1)


def mask(a):
    return (a >= 2.1249975) & (a <= 2.1251)


def outside(a):
    return ~np.logical_or.reduce([(a >= l / 10000) & (a <= r / 10000) for l, r in bands])


def shares(f, d, u):
    # Only use near 2.125. The width is eps, and the trace terms give 1/16.
    assert mask(d).all()
    D = 0.5 * d - 1
    e = float(f["eps"])
    assert e == 0.025 and float(f["neck"]) == 0.016
    v = np.maximum(1 / 16, D)
    for i in range(1, 16):
        p0 = 1 / (i + 1)
        v = np.maximum(v, np.minimum(1 / i, p0 + p0 / e * (D - p0)))
    for q in [0.33, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5]:
        av = ((1 / 15 + q * q) - (1 - D) * ((1 - 2 * q) / 15 + q * q)) / (1 + q) ** 2
        v = np.maximum(v, av)
    return np.clip(v, 0, 1) * np.maximum(0, 1 - u / e)


def run(name):
    f = np.load(root / name / "fit.npz")
    T = float(f["T"])
    degree = len(f["z"]) - 1
    assert T == 1.61 and int(f["h"]) == 1 and float(f["sigma"]) == 16
    R = 1.0001
    J = 1.0008
    x, y, z = f["x0"].T
    S = np.array([1 + (1 - t) * (T - 1) for t in [x, x * y, x * y * z]])
    small = np.divide(100 * N * f["dx0"], x * x * y, out=np.zeros_like(x), where=x * x * y != 0)
    x, y, z = f["x1"].T
    u = 1 + x * (T - 1)
    v = 1 + y * (T - 1)
    d = (u + v + 2 * np.sqrt(u * v)) * (1 - z) + T * z
    w = (1 - x) * (1 - y)
    big = np.divide(100 * N * f["dx1"], w, out=np.zeros_like(x), where=w != 0)
    h = big[(u <= J) & (v <= J) & outside(d)].sum()
    triangles = 0.0
    for i in range(3):
        a, b = S[(i + 1) % 3], S[(i + 2) % 3]
        triangles += small[(a <= R) & (b <= R) & (S[i] <= J)].sum()
        h += small[(a <= J) & (b <= J) & outside(S[i])].sum()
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
    incidences = 2 * big[m] @ np.maximum(0, 1 - (u + v - 2)[m] / 0.00008)
    lb = incidences - 15 * n2
    ub = (triangles + np.sqrt(triangles**2 + 2 * triangles * 1478120 * h)) / 240
    print(name)
    print("Short triangles %.3f, H %.3f" % (triangles, h))
    print("Endpoints %.3f, weighted incidences %.3f" % (n2, incidences))
    print("Required B >= %.3f and B <= %.3f" % (lb, ub))
    if len(bands) == 10:
        assert lb > ub
    print("Max coefficient for exclusion %.2f" % ((240 * lb * (120 * lb / triangles - 1)) / h))


if __name__ == "__main__":
    for bands in (initial, wide):
        print(len(bands), "bands")
        for name in ("trace", "overlap", "flat"):
            run(name)
