"""Approximate diffraction of the tapered numerical solution. Not a certificate."""

from pathlib import Path
import math
import sys
import numpy as np

g = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(g / "fock/projective"))
from data import radial, vol, measures


def samples():
    f = np.load(g / "tapered/fit.npz")
    s = float(f["sigma"])
    t = -f["X"]
    mask = (t > 0) & (t < 320)
    t = t[mask]
    # The physical Gaussian was exp(-s r^2/8), with r a distance in the packing.
    u = t * (s / (16 * np.pi**2))
    m = (s / (8 * np.pi)) ** 8 * f["dX"][mask] * np.exp(t / 2)
    m /= radial(t, len(f["z"]) - 1)
    rho = float(f["val"]) / vol
    return u[::-1], m[::-1] / rho, rho


def main():
    u, m, rho = samples()
    x, w, p = measures("tapered")
    assert rho == p
    print("number density", "%.10f" % rho)
    print("t  two evaluations of the Gaussian sum")
    for t in (0.25, 0.5, 0.8, 1, 1.5, 2):
        real = 1 + np.exp(-np.pi * x / t) @ w
        spectral = t**8 * rho * (1 + np.exp(-np.pi * u * t) @ m)
        print("%4.2f  %14.9f   %14.9f" % (t, real, spectral))

    print("peak   squared radius     mass    rms width     main nodes")
    for j, (a, b) in enumerate(zip([1.85, 2.85, 3.85, 4.85, 6, 7.6], [2.85, 3.85, 4.85, 6, 7.6, 9.0])):
        mask = (u >= a) & (u < b)
        mass = m[mask].sum()
        r = (u[mask] @ m[mask]) / mass
        sd = math.sqrt((u[mask] - r)**2 @ m[mask] / mass)
        print("%d   %.8f  %13.3f    %.6f" % (j + 1, r, mass, sd), end="")
        for i in np.flatnonzero(mask & (m > 0.001 * mass)):
            print("  %.7f(%.1f%%)" % (u[i], 100*m[i]/mass), end="")
        print()


if __name__ == "__main__":
    main()
