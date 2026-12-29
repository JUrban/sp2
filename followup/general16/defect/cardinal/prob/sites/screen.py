"""Numerical comparison with the full three-point witness. No proof input."""

from pathlib import Path
import sys
import itertools
from math import factorial, pi

import numpy as np
from scipy.special import beta, betainc

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from card import C, f, panels


def sample(n, R):
    lines = (here.parents[3] / "uniqueness/cyclic/data.txt").read_text().splitlines()
    surface = 2 * pi**8 / factorial(7)
    d = float(lines[0]) / 1e12
    rho = d / surface
    r = np.array(list(map(int, lines[1].split()))) / 25
    m = np.array(list(map(int, lines[2].split()))) / 1e6
    v = np.array(list(map(int, " ".join(lines[3:]).split()))) / 1e10
    x, h = panels(np.linspace(3.2, R, 5), n)
    a, u = np.r_[r, x], np.r_[m, h * d * x**15]
    # The normalized angular integral on a pair of shells, minus 1.
    s = np.add.outer(a * a, a * a)
    p = np.outer(a, a)
    cap = np.clip((s - 3.2**2) / (2 * p), -1, 1)
    K = -betainc(7.5, 7.5, (1 - cap) / 2)
    corr = np.zeros((7, 7, 7))
    for value, idx in zip(v, itertools.combinations_with_replacement(range(7), 3), strict=True):
        for t in itertools.permutations(idx):
            corr[t] = value
    for j in range(7):
        t = np.clip((s - r[j] ** 2) / (2 * p), -1, 1)
        w = m[j] * (1 - t * t) ** 6.5 / (d * r[j] ** 14 * p * beta(0.5, 7.5))
        w[:7, :7] *= 1 + corr[:, :, j]
        K += w
    K = np.diag(u) + K * np.outer(u, u)
    weight = -C(a * a)
    mean = u @ weight
    var = weight @ K @ weight
    B = (2 / pi) * (u @ f(a * a))
    price = 4 / 3 * (mean**2 + var)
    available = 16 * B - 16 + 1 / rho
    print(
        "Endpoints",
        n,
        R,
        "mean %.10g variance %.9g B %.10g price %.9g available %.10g"
        % (mean, var, B, price, available),
    )


if __name__ == "__main__":
    for n, R in [(60, 10), (80, 16), (96, 24)]:
        sample(n, R)
