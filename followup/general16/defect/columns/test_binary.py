"""Direct rational tests for the finite contact kernels."""

import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations_with_replacement

UNIT = 10**12
D = [4080, 8700, 3120, 6170]
F = [
    [7880000, 710000, 90500, 3400],
    [3750000, 234000, 29600, 1130],
    [10000000, 1060000, 139000, 5300],
    [5350000, 380000, 48000, 1800],
]


def positive(M):
    assert [list(c) for c in zip(*M)] == M
    n = len(M)
    X = M
    for _ in range(n):
        p = X[0][0]
        assert p > 0
        row = X[0][1:]
        X = [
            [b - a * c / p for b, c in zip(line[1:], row, strict=True)]
            for a, line in zip(row, X[1:], strict=True)
        ]


def vector(v):
    assert all(type(u) == int for u in v)
    return [Q(u, UNIT) for u in v]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def moment(x):
    g = x * (x * x - 1) * (x * x - 4)
    return [Q(3, 4) * (x + Q(283, 100)) * g, Q(3, 4) * x * g, Q(3, 172) * (x + 3) * (x + 40) * g]


def harmonic(x, y, d, n):
    a = [Q(1), x]
    for j in range(1, n):
        a.append(((2 * j + d - 2) * x * a[j] - j * y * a[j - 1]) / (j + d - 2))
    return a[: n + 1]


def mark(x, y, s, th):
    if x == y == Q(3, 2):
        i = min(3, int(s + 2))
        return dot(th, [Q(f[i], 10**9) for f in F])
    if min(x, y) == Q(3, 2) and max(x, y) in (Q(5, 2), Q(7, 2)):
        return Q(1, 10**8) * sum(th)
    return Q(0)


def test(row):
    R, W, high, mode, B = row["range"]
    assert 1 <= R <= W <= 4320 and mode == 3 and high in (0, 1)
    theta, h, a, b = map(vector, (row["theta"], row["h"], row["a"], row["balance"]))
    assert len(theta) == 4 and len(a) == 8 and min(theta + h + a) >= 0
    assert len(h) == 3 and sum(h) > 0
    M = [[vector(r) for r in X] for X in row["M"]]
    assert len(M) == 6
    T = [Q(x, 2) for x in (-4, -2, 0, 2, 3, 4, 5, 6, 7)][: 8 + high]
    assert len(b) == len(T)
    for j, X in enumerate(M):
        assert len(X) == len(T) + (j == 0)
        positive(X)

    def K(i, j, s):
        x, y = T[i], T[j]
        p = -Q(2, 5) * (s + x * y / 4)
        q = Q(4, 25) * (4 - x * x / 4) * (4 - y * y / 4)
        return dot([X[i + (l == 0)][j + (l == 0)] for l, X in enumerate(M)], harmonic(p, q, 15, 5))

    def C(i, j, k):
        return K(i, j, T[k]) + mark(T[i], T[j], T[k], theta) + b[i]

    count = 0
    for i, j, k in combinations_with_replacement(range(len(T)), 3):
        x, y, z = T[i], T[j], T[k]
        if 64 < 4 * (x * x + y * y + z * z) + 2 * x * y * z:
            continue
        count += 1
        assert C(i, j, k) + C(j, k, i) + C(k, i, j) <= 0, (R, W, i, j, k)

    H = Q(125, 128) * max(Q(4170, 4) - Q(135, 256) * W, 0) ** 2 if high else Q(0)
    if B == 8:
        assert 4170 - W >= 3082
    elif B == 10:
        assert 4170 - W >= 1595
    else:
        assert B == 16
    value = []
    for u in (R, W):
        for i, x in enumerate(T):
            z = harmonic(-x / 4, 1, 16, 7)
            f = dot(h, moment(-x)) + dot(a[1:], z[1:]) - a[0]
            f += 2 * M[0][0][i + 1] + K(i, i, -4) - sum(theta) * (x == Q(3, 2)) - (u - 2) * b[i]
            assert f <= 0, (R, W, i, float(f))
        cost = u * (M[0][0][0] + sum(a[1:]) + (u - 1) * a[0] - dot(h, moment(-4)))
        cost += B * dot(theta, D) - H * h[1]
        rate = -cost / u / sum(h)
        assert rate > 150, (R, W, float(rate))
        value.append(int(1000 * rate))
    print(R, W, high, B, count, *value)
    return count, [
        (z, t) for z in range(R, W + 1) for t in (0, 1) if t == high or (high and H == 0)
    ]


def main():
    assert __debug__
    rows = json.loads(Path(__file__).with_name("projections.json").read_text())
    seen = set()
    sizes = []
    for r in rows:
        cnt, cases = test(r)
        sizes.append(cnt)
        seen.update(cases)
    assert len(seen) == 8640
    print(len(sizes), "rows", sum(sizes), "triples", len(seen), "cases passed")


if __name__ == "__main__":
    main()
