"""Inspect consistency of the sampled pair and triple masses on squared base intervals."""

from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tier"))
from profile import extract
from triangle_profile import weights


def check(path):
    u, M = extract(path)
    z = np.load(path)
    a, b, c = z["x0"].T
    X = 4 * (float(z["T"]) - 1) * (1 - np.array([a, a * b, a * b * c]))
    r = np.max(X, axis=0) < 2
    X = X[:, r]
    C = 13107000 * z["dx0"][r] / (a[r] ** 2 * b[r]) ** int(z["h"])
    p, _, q = weights(4 + X)
    leg = lambda f: np.roll(f, 1, axis=0) * np.roll(f, 2, axis=0)
    full = p * leg(q) * C
    total = weights(4 + u)[0] @ M
    discount = np.maximum((X.sum(axis=0) - X) / 2 - 0.78 * X / 4, 0)
    print(path)
    print(
        "base [4+x,4+y), pair mass, share of mean, discounted .4, .6, unweighted two short legs, through 4.2"
    )
    cuts = [0.0, 0.002, 0.01, 0.05, 0.115, 0.14, 0.16, 0.2, 0.3, 0.5, 0.68, 0.8, 1.0, 1.5, 2.0]
    for x, y in zip(cuts, cuts[1:]):
        here = (X >= x) & (X < y)
        sec = np.where(here, C, 0.0)
        print(
            "%6.3f %6.3f %10.3f %9.3f"
            % (x, y, M[(u >= x) & (u < y)].sum(), full[here].sum() / total),
            *[
                f"{t:11.2f}"
                for t in [(sec * np.maximum(1.0 - discount / h, 0) ** 2).sum() for h in [0.4, 0.6]]
                + [sec.sum(), (sec * leg(X < 0.2)).sum()]
            ],
        )
    j = full.sum(axis=0).argsort()[::-1]
    print("Largest weights in mean per base by triangles with max squared edge above 4.1")
    for i in j[X[:, j].max(axis=0) > 0.1][:9]:
        print(*["%.6f" % (4 + y) for y in X[:, i]], "mean %.5f" % (full[:, i].sum() / total))


if __name__ == "__main__":
    check("fit.npz")
