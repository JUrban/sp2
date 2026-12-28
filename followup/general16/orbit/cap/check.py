"""Exact proof. Standard Python 3, with assertions enabled."""

from fractions import Fraction
from pathlib import Path
import json, sys
from patterns import all_patterns
from matrices import labels, kernel, diag


def weights(file):
    slots = labels()
    W = {}
    for h, R in json.loads(file.read_text()):
        h = tuple(h)
        L = slots.pop(h)
        assert len(R) == len(L)
        for row in R:
            assert len(row) == len(L)
            assert all(type(x) is int for x in row)
        for i, p in enumerate(L):
            for j, q in enumerate(L):
                W[h, p, q] = sum(r[i] * r[j] for r in R)
    assert not slots
    return W


def main(file):
    pat = all_patterns()
    W = weights(file)

    def value(row):
        return sum(W[h, p, q] * v for (h, p, q), v in kernel(*row).items())

    A = list(map(value, diag))
    B = list(map(value, pat))
    b = -max(B)
    print("Maximum diagonal", max(A))
    print("Maximum off diagonal", -b)
    assert b > 0 and max(A) < 99 * b
    print("Bound", Fraction(max(A) + b, b))
    print("PASS at most 99 extra points")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if sys.argv[1:] else Path(__file__).with_name("points.json"))
