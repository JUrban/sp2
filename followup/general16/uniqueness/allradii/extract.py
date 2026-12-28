"""Turn two floating-point solutions into rational candidate data. Not used in verification."""

from fractions import Fraction as Q
import numpy as np
from pathlib import Path
import sys


def extract(directory):
    a = np.load(directory / "angles.npz")
    with open("angles.txt", "w") as f:
        for i in range(3):
            mass, t = a[f"v{i}"], a[f"t{i}"]
            prob = np.rint(mass / sum(mass) * 10**15).astype("i8")
            prob[np.argmax(prob)] += 10**15 - sum(prob)
            for x, p in zip(t, prob):
                print(i, Q(float(x)).limit_denominator(10000), p, file=f)
    r = np.load(directory / "test6.npz")
    p = Q(round(float(r["p"]) * 10**14), 10**14)
    vol = Q("0.235330630358893204")
    with open("levels.txt", "w") as f:
        print(p, file=f)
        for x, y in zip(r["r"], np.cumsum(r["beta"])):
            i = round(x * 40)
            upper = vol * Q(17, 160) * (1 if i >= 184 else 1 - p)
            b = min(max(0, round(float(y) * float(vol) * 10**18)), int(upper * 10**18))
            print(i, b, file=f)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
