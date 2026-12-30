"""Integer bounds on common neighbors, with the original ramps, at mixed radii."""

from fractions import Fraction as R
from pathlib import Path
import runpy


def times_x(a, n):
    # x P_i for the normalized zonal polynomials in dimension n.
    b = [R(0)] * (len(a) + 1)
    for i, t in enumerate(a):
        b[i + 1] += t * (n + i - 2) / (n + 2 * i - 2)
        if i:
            b[i - 1] += t * i / (n + 2 * i - 2)
    return b


def expansion(offsets):
    a = [R(1)]
    for p in offsets:
        b = times_x(a, 14)
        for i, t in enumerate(a):
            b[i] += t * p
        a = b
    return a


def cap(e, i, qmin):
    if e not in (16, 64, 256) or not -30 <= i <= 22 or not R(2, 3) <= qmin <= 1:
        raise ValueError("outside the common-neighbor test")
    b = R(i + 1, 64)
    c = 1 - R(1, e)
    P = c**2 / (2 + 2 * b)
    D = (1 - c) ** 2 / (2 - 2 * b)
    M = R(1, 2) - P + D
    L = qmin - P - D
    if M < 0:
        if b >= 0 or P >= 1:
            raise ValueError("invalid obtuse case")
        return min(15, int(1 - (1 - P) / M)), 2
    if L <= 0 or 10 * M > 3 * L:
        raise ValueError("outside the projection lemma")
    q = M / L
    p = (1 + q) / (1 + 14 * q)
    candidates = [[-q, p, p]]
    if q > R(1, 8):
        r = 1 / (16 * q)
        candidates.append([-q, r, r, 1])
    good = []
    for offsets in candidates:
        a = expansion(offsets)
        if a[0] > 0 and min(a) >= 0:
            good.append((int(sum(a) / a[0]), len(offsets)))
    return min(good)


def compare():
    old = runpy.run_path(
        str(Path(__file__).resolve().parents[1] / "record/kr/upper_bounds/common.py")
    )
    for d in (0, 10, 24, 40, 50, 55):
        qmin = R(4000, 4000 + d)
        better = 0
        counts = [0] * 5
        largest = 0
        for e in (16, 64, 256):
            for i in range(-30, 23):
                k, w = cap(e, i, qmin)
                ceiling = old["capacity"](e, i, 16, 6998)
                if not 0 <= k <= ceiling:
                    raise ValueError((d, e, i, k, ceiling))
                largest = max(largest, k)
                counts[w] += 1
                better += k < ceiling
        print(
            "width",
            d,
            "qmin",
            qmin,
            "improved",
            better,
            "obtuse cubic quartic",
            counts[2:],
            "max",
            largest,
        )


if __name__ == "__main__":
    compare()
