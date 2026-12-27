"""Exact rational proof of the three upper bounds on shell sizes."""

import json
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P
from math import comb

X = P([0, 1])
M = [P([1]), X]
for j in range(1, 24):
    M.append(((2 * j + 14) * X * M[-1] - j * M[-2]) / (j + 14))


def sign(f, a, b):
    # Positive Bernstein coefficients suffice. Bisect if necessary.
    g = f(a + (b - a) * X)
    k = g.degree()
    r = [sum(g[j] * Q(comb(i, j), comb(k, j)) for j in range(i + 1)) for i in range(k + 1)]

    def test(r, d):
        assert min(r[0], r[-1]) > 0 and d < 50
        if min(r) > 0:
            return 1
        L = []
        R = []
        while r:
            L.append(r[0])
            R.append(r[-1])
            r = [(u + v) / 2 for u, v in zip(r, r[1:])]
        return test(L, d + 1) + test(R[::-1], d + 1)

    return test(r, 0)


def run():
    data = json.loads(Path(__file__).with_name("caps.json").read_text())
    for s, target in [(6, 120000), (8, 1200000), (10, 6500000)]:
        row = data[str(s)]
        assert len(row) <= len(M) and row[0] == 10000 and min(row) >= 0
        assert sum(row) < target * row[0]
        f = sum(r * h for r, h in zip(row, M))
        assert f(1) == sum(row)
        assert all(f(1 - Q(j, s)) < 0 for j in range(2, 6))
        boxes = sign(-f, -1, 1 - Q(6, s))
        print("Squared length", s, "bound", Q(sum(row), row[0]), "subintervals", boxes)


if __name__ == "__main__":
    run()
