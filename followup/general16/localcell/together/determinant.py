"""Sixteen shared sites rule out a position which passes every distance-gap test."""

from fractions import Fraction
from operator import xor
from functools import reduce
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(A, d):
    assert len(A) == 16 and len(d) == 16
    B = []
    for a in A:
        assert len(a) == 16 and all(type(x) is int for x in a)
        # a is twice a site of the first lattice
        h = a[0] % 2
        assert all(t % 2 == h for t in a)
        bits = [i for i, t in enumerate(a) if (t - h) % 4]
        assert len(bits) % 2 == 0 and reduce(xor, bits, 0) == 0
        assert sum(t * t for t in a) in (16, 24)
        v = [Fraction(x - y, 2) for x, y in zip(a, d)]
        assert sum(t * t for t in v) in (4, 6)
        B.append(v)
    # Row reduction on the vectors relative to the second center
    det = 1
    for i in range(16):
        j = next(j for j in range(i, 16) if B[j][i])
        if i != j:
            B[i], B[j] = B[j], B[i]
            det = -det
        det *= B[i][i]
        for j in range(i + 1, 16):
            B[j] = [x - B[j][i] / B[i][i] * y for x, y in zip(B[j], B[i])]
    print("determinant", det)
    assert 0 < abs(det) < 16


if __name__ == "__main__":
    d = [4, -3] + [0, 1] * 7
    check(json.loads(Path(__file__).with_name("points.json").read_text()), d)
