"""Sampled short-distance multipliers before and after the five prices. Diagnostic only."""

from pathlib import Path
import numpy as np


def scale(t, degree):
    a, b = np.ones_like(t), 1 - t / 8
    v = np.maximum(1, abs(b))
    for j in range(1, degree):
        a, b = b, ((2 * j + 8 - t) * b - j * a) / (j + 8)
        v = np.maximum(v, abs(b))
    return v


def extract(path):
    data = np.load(path)
    N = 65535
    u = data["Y"] * (4 * (float(data["T"]) - 1))
    t = float(data["sigma"]) * (1 + u / 4)
    h = np.sqrt(np.maximum(1, N * np.exp(-t / 2) * scale(t, len(data["z"]) - 1)))
    mass = data["dY"] * N / h
    assert np.min(mass) >= 0
    return u, mass


def counts(u):
    ends = 4 * (16384 / np.array([16370, 16357, 16345, 16335])) ** 2 - 4
    lab = np.searchsorted(ends, u)
    step = np.array([1.0, 0.985, 0.971, 0.958, 0.0])[lab]
    return np.column_stack(
        [
            u == 0,
            u <= 0.002,
            u <= 0.01,
            u <= 0.04,
            step * (lab < 3),
            step,
            u <= 0.0241,
            u <= 0.1,
            u < 2.0,
        ]
    )


if __name__ == "__main__":
    top = Path(__file__).resolve().parents[1]
    for folder in ["flat", "tier"]:
        u, m = extract(top / folder / "fit.npz")
        print(folder, "sampled multipliers")
        for i in np.argsort(u):
            if m[i] >= 1 and u[i] < 0.1:
                print(f"{u[i]:.12f}", f"{m[i]:.5f}")
        a = m @ counts(u)
        print("At 4, indicators, groups, through 4.0241, 4.1 and below 6")
        print(*[f"{v:.4f}" for v in a])
        print("Above targets", *[f"{v:.4f}" for v in a[:6] - [6999, 7031, 7161, 7670, 7220, 7244]])
