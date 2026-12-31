"""Convert the proposed floating data to a fixed rational problem.

This file is not needed to verify the result. The sample is computed
from the older relaxation, whose numerical solution is only approximate.
"""

from fractions import Fraction as Q
import json
from math import comb, sqrt
from pathlib import Path
import sys
import numpy as np

source = Path(__file__).resolve().parents[1] / "search"
sys.path.insert(0, str(source.parent.parent))
from spectrum import samples


def group(rate, coef, normalized=True):
    return [
        rate.numerator,
        rate.denominator,
        [str(float(x) * (sqrt(comb(j + 7, j)) if normalized else 1)) for j, x in enumerate(coef)],
    ]


def prepare():
    gram = np.load(source / "cap95t17.5_1.npz")
    clip = np.load(source / "stack12000.npz")
    sides = np.load(source / "clips36_900.npz")
    data = {
        "R": group(Q(410 * 4, 35**2), gram["pol"]),
        "E": group(Q(138 * 25, 38**2), clip["c"], False),
        "upper": group(Q(16, 5), sides["hi"]),
        "lower": group(Q(16, 5), sides["lo"]),
    }
    Path("kernels.json").write_text(json.dumps(data, indent=2) + "\n")
    x, m, rho = samples()
    assert len(x) == len(m) == 716 and max(x) < 32.4185
    with open("model.txt", "w") as f:
        for s, w in zip(x, m):
            print(str(float(s)), str(float(w)), file=f)
    print("sampled number density", rho, "atoms", len(x))


if __name__ == "__main__":
    prepare()
