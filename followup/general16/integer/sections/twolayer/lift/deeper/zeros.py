"""Enumerate the zeros on the torus quotient singled out by the two squares."""

from fractions import Fraction
from math import comb
from verify import verify
from period import main as reserve
import lzma, json, sys


def evaluate(i, d):
    if i < 10:
        k = i % 9
        if d[0] % 2:
            return int(i == 0) - int(i == 9)
        a = sum(r % 4 == 2 for r in d)
        return Fraction(
            sum((-1) ** j * comb(a, j) * comb(8 - a, k - j) for j in range(k + 1)), comb(8, k)
        )
    if d[0] % 2:
        return Fraction((21 - 2 * i) * (-1) ** sum(r % 8 in (3, 5) for r in d), 16)
    if any(v % 4 for v in d):
        return 0
    return (-1) ** (sum(d) // 4)


def score(C):
    k = C[((0,) * 8,) * 2]
    U = []
    for i in range(12):
        for j in range(i, 12):
            S = sum(
                t * (evaluate(i, a) * evaluate(j, b) + evaluate(i, b) * evaluate(j, a))
                for (a, b), t in C.items()
                if t
            )
            assert S >= 0
            if S == 0:
                U.append((i, j))
            if 0 < S < k // 10:
                print("small positive", i, j, float(S / (2 * k)))
    print("zeros", len(U))
    print(U)
    return U


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    with lzma.open(sys.argv[1] if len(sys.argv) > 1 else "sharp.json.xz", "rt") as f:
        data = json.load(f)
    C = verify(data)
    reserve(data, C[((0,) * 8,) * 2])
    score(C)
