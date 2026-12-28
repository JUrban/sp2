from pathlib import Path
import numpy as np
import sys, os, time
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "radial"))
from search import L, rows


class Solve(L):
    def __init__(self, d=103, raw=False):
        super().__init__(d=d, model=Path(__file__).resolve().parents[2] / "flat" / "fit.npz")
        self.raw = raw
        if raw:
            self.obj[-1] = 1.0

    def row(self, j, x):
        return super().row(1 if self.raw and j != 2 else j, x)


def build(d=103, raw=False):
    model = Solve(d, raw)
    g = model.grid()
    for i in range(25):
        v = model.solve(g)
        sep = model.separate()
        vals = [w.max() for p, w in sep]
        print(i, round(v, 12), model.u[-1], np.round(vals, 9), flush=True)
        if max(vals) < -model.eps * 0.1:
            break
        g = [np.unique(np.r_[x, p[w > -model.eps * 0.15]]) for x, (p, w) in zip(g, sep)]
    groups = np.split(-model.act * 2000, np.cumsum([len(x) for x in g])[:-1])
    rad = []
    logw = []
    for j, (xx, yy) in enumerate(zip(g, groups)):
        x = xx[yy > 0]
        if j == 2:
            continue
        w = yy[yy > 0] / rows(d, x)[1]
        rad.extend(x / 4)
        logw.extend(np.log(w) + x / 2)
    order = np.argsort(rad)
    return np.array(rad)[order], np.array(logw)[order], v * 40320 / np.pi**8


def spectrum(a, b, r, w):
    vals = w - np.pi * a * r
    e = np.exp(vals)
    return 1 + np.exp(-1j * np.pi * b[:, None] * r) @ e


def show(z):
    r, w, rho = z
    ids = 0
    print("density", rho, "atoms", len(r), "sum of first shells")
    while ids < len(r):
        j = ids
        while j < len(r) and r[j] < r[ids] + 0.0007:
            j += 1
        e = logsumexp(w[ids:j])
        print(f"{r[ids]:7.3f} {np.exp(e):13.5g} q={np.exp(e) / (r[ids] ** 7):.4g}")
        ids = j
        if r[j - 1] > 160:
            break
    b = np.arange(0.0, 2.001, 0.001)
    for a in [0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.12, 0.15, 0.18, 0.2, 0.3, 0.4]:
        s = spectrum(a, b, r, w)
        ratio = np.abs(s) / s[0].real
        k = np.where(
            (b > 0.08) & (b < 1.0) & (ratio > np.roll(ratio, 1)) & (ratio > np.roll(ratio, -1))
        )[0]
        k = k[np.argsort(-ratio[k])[:4]]
        print(
            f"a={a:.3f} scaled {s[0].real * a**8 / rho:.6f}",
            list(zip(b[k].round(4).tolist(), ratio[k].round(5).tolist())),
            flush=True,
        )


if __name__ == "__main__":
    d = int(sys.argv[1])
    raw = int(sys.argv[2])
    z = build(d, raw)
    np.savez(f"s{d}-{raw}", r=z[0], w=z[1], rho=z[2])
    show(z)
