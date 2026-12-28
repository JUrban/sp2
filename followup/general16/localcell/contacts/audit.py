"""Independent check of the displayed minor and the common contacts around a vacancy."""

import itertools
from functools import reduce
from operator import xor
from pathlib import Path
from collections import Counter
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def bareiss(matrix):
    a = [list(row) for row in matrix]
    sign = d = 1
    for i in range(len(a) - 1):
        for j in range(i, len(a)):
            if a[j][i]:
                if j != i:
                    a[j], a[i] = a[i], a[j]
                    sign = -sign
                break
        assert a[i][i]
        for j in range(i + 1, len(a)):
            for k in range(i + 1, len(a)):
                n = a[j][k] * a[i][i] - a[j][i] * a[i][k]
                assert n % d == 0
                a[j][k] = n // d
        d = a[i][i]
    return a[-1][-1] * sign


def compatible(mask):
    return not len(mask) % 2 and not reduce(xor, mask, 0)


def generate():
    # Twice the model contacts in the second coordinate frame.
    for i in range(16):
        for s in (-4, 4):
            yield tuple(s if j == i else 0 for j in range(16))
    for mask in itertools.combinations(range(16), 4):
        if compatible(mask):
            for signs in itertools.product((-2, 2), repeat=4):
                w = [0] * 16
                for i, s in zip(mask, signs):
                    w[i] = s
                yield tuple(w)
    for w in itertools.product((-1, 1), repeat=16):
        if compatible([i for i, t in enumerate(w) if t < 0]):
            yield w


def audit():
    path = Path(__file__).parent
    t = (path / "contacts.tex").read_text().split(r"\begin{array}")[1].split(r"\end{array}")[0]
    rows = [[int(v) for v in x.rstrip("\\").split("&")] for x in t.strip().splitlines()[1:]]
    assert rows == json.loads((path / "shared.json").read_text())
    assert bareiss(rows) == -32 * 2**16
    V = set(generate())
    assert len(V) == 4320 and set(map(tuple, rows)) <= V
    assert all(3 * x[0] - x[1] + sum(x[2:8]) == 8 for x in rows)
    print("Printed minor and 4320-vector model passed")
    # Use the first frame with the vacancy at zero and the first replacement sqrt(2)e_0.
    # All second replacements are v/(2 sqrt(2)). A contact y/sqrt(2) at the vacancy
    # touches both iff y_0=1 and y.v=4. Enumerate just the hyperplane contacts.
    M = []
    for a in range(1, 16):
        h = [i for i in range(16) if (a & i).bit_count() % 2 == 0]
        for t in itertools.product((-1, 1), repeat=7):
            if (1 + sum(t)) % 4 == 0:
                M.append(tuple(zip(h, (1,) + t)))
    assert len(M) == 960
    common = Counter()
    for v in V:
        if v[0] <= 0:
            n = sum(sum(v[i] * s for i, s in y) == 4 for y in M)
            assert bool(n) == (v[0] != -4)
            common[(v[0], n)] += 1
    print("Twice product, shared hyperplane contacts, frequency")
    for (a, n), k in sorted(common.items()):
        print(a, n, k)
    assert sum(common.values()) == 3015


if __name__ == "__main__":
    audit()
