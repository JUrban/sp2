"""Read the sampled multipliers on all-short triangles. Numerical diagnostic only."""

from pathlib import Path
import numpy as np
from profile import extract


def weights(d):
    x = (d - 4) * 0.5
    L = np.maximum(1 - x, 0)
    return L**4, (L + L**3) / 2, L * (1 - x * (1.06 - x * (0.64 - x * 0.36)))


def evaluate(path):
    u, M = extract(path)
    D = 4 + u
    data = np.load(path)
    mask = D < 6
    D = D[mask]
    M = M[mask]
    N = 65535
    T = float(data["T"])
    a, b, c = data["x0"].T
    G = 4 + 4 * (T - 1) * (1 - np.array([a, a * b, a * b * c]))
    r = np.max(G, axis=0) < 6
    G = G[:, r]
    count = 2 * N * 100 * data["dx0"][r] / (a[r] ** 2 * b[r]) ** int(data["h"])
    indicator = G == 4
    pd, _, _ = weights(D)
    p, q, v = weights(G)
    print("Pair mass %.4f, p mass %.4f, exact mass %.4f" % (M.sum(), M @ pd, M[D == 4].sum()))
    for label, P, Q in [
        ("contact", indicator.astype(float), indicator.astype(float)),
        ("old", p, q),
        ("new", p, v),
    ]:
        divisor = M[D == 4].sum() if label == "contact" else M @ pd
        parts = P * np.roll(Q, 1, axis=0) * np.roll(Q, 2, axis=0) * count
        num = parts.sum()
        print(
            label,
            "numerator %.3f, per base %.6f, excess %.3f"
            % (num, num / divisor, num - 280 * divisor),
        )
        print(
            "  by longest edge",
            *[
                round(float(x), 3)
                for x in np.histogram(
                    G.max(axis=0),
                    bins=[4.0, 4.000000000001, 4.01, 4.10, 5.0, 6.0],
                    weights=parts.sum(axis=0) / divisor,
                )[0]
            ],
        )
    # Test the 570 inequality on one interval of base squared lengths.
    inside = lambda x: (x >= 4.002) & (x < 4.003)
    bases = M[inside(D)].sum()
    v = (np.roll(G, 1, axis=0) + np.roll(G, 2, axis=0) - 8) / 2
    ramp = np.maximum(0, 1 - np.maximum(v - 0.78 * (G / 4 - 1), 0) / 0.4) ** 2
    cost = (inside(G) * ramp * count).sum()
    if bases > 1:
        print(
            "  [4.002,4.003) base mass %.4f, partial cost %.3f, per base %.3f"
            % (bases, cost, cost / bases)
        )
    for i in np.argsort(count)[::-1][:6]:
        print("  squares", *[f"{j:.9f}" for j in G[:, i]], "twice mass %.6f" % count[i])


if __name__ == "__main__":
    for d in ("flat", "tier"):
        print(d)
        evaluate(Path(__file__).resolve().parents[1] / d / "fit.npz")
