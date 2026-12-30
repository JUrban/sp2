"""Numerical comparisons with the pair and triangle multipliers of the bound."""

from pathlib import Path
import json
import sys
import numpy as np

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "tier"))
from profile import extract


def compare(folder):
    path = root / folder / "fit.npz"
    u, M = extract(path)
    data = np.load(path)
    a, b, c = data["x0"].T
    G = 4 * (float(data["T"]) - 1) * (1 - np.array([a, a * b, a * b * c]))
    r = np.max(G, axis=0) < 2
    G = G[:, r]
    count = 2 * 65535 * 100 * data["dx0"][r] / (a[r] ** 2 * b[r]) ** int(data["h"])
    for h, w, N, k0, K, row in json.loads(Path(__file__).with_name("bands.json").read_text()):
        if not N or N == 4320:
            continue
        X = M[u <= h / 1000].sum()
        T = (
            (np.roll(G, 1, axis=0) <= h / 1000)
            & (np.roll(G, 2, axis=0) <= h / 1000)
            & (G <= w / 1000)
        ).astype(float) @ count
        print("%4d %4d %9.3f %10.3f %7s %+9.3f" % (h, w, X, T.sum() / X, K, T.sum() / X - float(K)))


if __name__ == "__main__":
    for name in ["flat", "tier"]:
        print(name)
        print("legs edge  pair    triangles/pair  ceiling   excess")
        compare(name)
