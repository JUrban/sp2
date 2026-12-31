"""Exact test on both formal distributions, using Python's standard library."""

from fractions import Fraction as Q
import json
from itertools import permutations
from pathlib import Path


def check():
    a, b, t = Q(4997, 10000), Q(29, 100), -Q(2497, 10000)
    p = (a * a - 2 * a * b * t + b * b) / (1 - t * t)
    assert p >= Q(19, 44)
    assert (Q(1, 2) - p) / (1 - p) <= Q(3, 25)
    # h,h' in the proof. Only their products are used.
    H, D, B = 18 * a * a / (1 + t), (a + b) ** 2 / (2 * (1 + t)), 3 * a * (a + b) / (1 + t)
    assert H < 6 and D < 1 and B > Q(3, 2)
    assert (B - Q(3, 2)) ** 2 > (6 - H) * (1 - D)
    # F = (u-3/25)(u+2/5)^2, coefficients in the monomial basis.
    f = [-Q(12, 625), Q(8, 125), Q(17, 25), Q(1)]
    f0 = f[0] + f[2] / 15
    assert min(f[1:]) > 0 and f0 > 0 and sum(f) == 66 * f0
    print("Band inequalities and cubic pass.")
    return a, b, t


def compare(path, a, b, t):
    data = json.loads(path.read_text())
    N, C = data["size"], data["base"]
    assert data["radius"] == [4, 1]
    T = list(map(lambda x: Q(x, C), data["cos"]))
    assert max(T) == Q(1, 2)
    base = both = probe = 0
    for i, j, k, mass in data["orbits"]:
        assert type(mass) is int and mass > 0
        for r, s, q in permutations((i, j, k)):
            if abs(T[r] + Q(1, 4)) > Q(3, 10000):
                continue
            base += mass
            if T[s] >= a:
                if T[q] >= a:
                    both += mass * (N - 2)
                elif T[q] >= b:
                    probe += mass * (N - 2)
    assert base > 0
    m, n = Q(both, base), Q(probe, base)
    assert 0 < 3 - m and n > 66 * (3 - m)
    print(N, "(common, probe, excess)", m, n, n - 66 * (3 - m))
    print("ratio", int(100 * n / (66 * (3 - m))), "percent or more")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    a, b, t = check()
    for name in ("full", "fail"):
        compare(Path(__file__).parent.parent / "atoms" / "planes" / (name + ".json"), a, b, t)
