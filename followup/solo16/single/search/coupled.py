"""Use the cyclic optimizer with an extra quadratic in total line weight."""

import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "rounding" / "search"))
from find import Cyc, run


class Coupled(Cyc):
    def one(self, r):
        w = self.ramp(r)
        return self.price * (
            w * w * 2159 / 3072 * self.a0 - 600 * w + 18015.0 * w * (r - 1) + 1.5 * w * (w - 4320)
        )

    def two(self, r, s, a):
        t = 2 * (r + s - a)
        y = t * t / (r * s)
        err = 2 * np.sin(np.pi * t) ** 2
        err += self.a0 * (y * (y - 1) * (y - 4) / 4096 - 1 / 3072)
        return 2 * self.price * (err + 1.5) * self.ramp(r) * self.ramp(s)

    def solve(self, g):
        value = super().solve(g)
        if value is not None:
            # Search reports the bound before completing the square ($+60000$).
            return value + 1.5 * (2160**2) + 600 * 2160


if __name__ == "__main__":
    run(Coupled(0.29, 6, 5, 45, 3, 1, 2), 13, "trial.npz")
