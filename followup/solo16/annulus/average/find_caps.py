import numpy as np, os, sys
from pathlib import Path
import json

home = Path(__file__).resolve().parents[1]
C = np.array(json.loads((home / "wide/lines.json").read_text())["rows"]) / 1.0e12


def q(a, u):
    t = (np.asarray(a) - 10) * 16
    i = np.minimum(95, t.astype(int))
    z = u * u / 64
    w = np.moveaxis(C[i], -1, 0) * (1 + i - t) + np.moveaxis(C[i + 1], -1, 0) * (t - i)
    return np.polynomial.polynomial.polyval(z, w, tensor=False)


def gang(t, k):
    z = [np.ones_like(t), t]
    for j in range(1, k):
        z.append(((2 * j + 14) * t * z[-1] - j * z[-2]) / (j + 14))
    return np.stack(z, axis=-1)


import cvxpy as cp
import json


def fixed(a, n=3600, side=False):
    if a == 6:
        C = json.load(open(home / "segments/caps.json"))[0]
    else:
        C = json.load(open(home / "paired/count.json"))
    C = np.asarray(C) / 1e4
    m = C.sum()
    h = (a + 4 - 10) / 2
    t = np.r_[np.linspace(-1 if side else -np.sqrt(4 * a), h, n + 1), np.arange(h + 1, a / 2 + 1)]
    s = a + 4 - 2 * t
    val = np.zeros_like(t)
    ok = (s >= 10) & (s <= 16)
    val[ok] = np.maximum(q(s[ok], s[ok] + 4 - a), 0)
    K = gang(t / np.sqrt(4 * a), len(C) - 1)
    K *= np.sqrt(C)
    x = cp.Variable(len(C))
    T = val.max()
    p = cp.Problem(cp.Minimize(x[0] + cp.norm(x)), [K @ x >= val / T])
    p.solve(solver="CLARABEL", max_threads=1)
    raw = x.value * np.sqrt(C)
    raw[1::2] /= np.sqrt(4 * a)
    raw *= T / (0.005 if a == 6 else 0.00029)
    raw[0] += 0.004
    print(a, "bound before extra margin", p.value * m / 2 * T / 2160, flush=True)
    return np.rint(raw * 10**7).astype(int).tolist()


if __name__ == "__main__":
    Path("caps.json").write_text(json.dumps([fixed(6), fixed(8)]) + "\n")
