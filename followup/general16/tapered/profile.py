"""Numerical comparison of the sampled problems, with no role in verification."""

from pathlib import Path
import sys
import numpy as np

top = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(top / "tier"))
from triangle_profile import evaluate, extract

if __name__ == "__main__":
    for d in ["tier", "tapered"]:
        path = top / d / "fit.npz"
        u, M = extract(path)
        print(d, "masses over one below 6")
        for j in np.argsort(u):
            if M[j] > 1 and u[j] < 2:
                print(f"{4 + u[j]:.12f}", f"{M[j]:.6f}")
        print("At 4, then three tapered counts")
        print(
            f"{M[u == 0].sum():.4f}",
            *[
                f"{v:.4f}"
                for v in M @ np.maximum(0.0, 1 - u[:, None] / np.array([0.125, 0.15, 0.2]))
            ],
        )
        evaluate(path)
