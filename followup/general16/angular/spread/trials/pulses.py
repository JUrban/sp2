import numpy as np
from itertools import permutations


def load():
    a = np.load("mass.npz")
    return (
        int(a["size"]),
        np.vstack([a["x"][:, idx] for idx in permutations(range(3))]).T,
        np.tile(a["p"] / 6, 6),
    )


def scan():
    n, (t, u, v), w = load()
    h = np.array([0.5, 0.20, -0.0625, -0.210, -0.405, -0.625])
    print("scale center count min.cost@4/step ratio")
    for r in [16, 32, 64, 96]:
        a = np.maximum(0, 1 - np.abs(r * (t[None] - h[:, None])))
        b = np.maximum(0, 1 - np.abs(r * (u[None] - h[:, None])))
        e = (a @ w) * (n - 1)
        c = a * b * w * (n - 1) * (n - 2)
        j = c.sum(0) > 0
        D = (1 - v[j]) * 2
        P = c[:, j] / e[:, None]
        # minimize sin^2/pi^2 over offsets analytically
        K = np.arange(1.0, 12.001, 0.005)
        out = []
        for k in np.array_split(K, 20):
            z = np.exp((2j * np.pi) * D[:, None] * k)
            out.append((P.sum(1, keepdims=True) - np.abs(P @ z)) / (2 * np.pi**2))
        val = np.hstack(out)
        for i, pos in enumerate(h):
            m = val[i].argmin()
            print(
                "%3d %7.4f %8.2f %8.3f @ %6.3f %8.2f"
                % (r, pos, e[i], val[i, m], K[m], 4 * val[i, m])
            )
    print("Costs for the small cluster")
    for r in [32, 48, 64, 96, 128]:
        a = np.maximum(0, 1 - np.abs(r * (t + 0.625)))
        b = np.maximum(0, 1 - np.abs(r * (u + 0.625)))
        e = (a @ w) * (n - 1)
        c = a * b * w * (n - 1) * (n - 2)
        cost = c @ np.minimum(64 * (0.5 - v) ** 2, 64 * (0.205 - v) ** 2)
        print("%3d    %9.4f %10.4f %10.4f" % (r, e, cost, 0.62 * (e - 59)))


if __name__ == "__main__":
    scan()
