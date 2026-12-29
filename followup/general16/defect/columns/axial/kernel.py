"""Energy comparison using the sorted triple and recurrence helpers from the contact proof."""

import sys, json
from pathlib import Path
from itertools import combinations_with_replacement
from fractions import Fraction as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from test_binary import vector, positive, harmonic, dot, mark, moment, D

eta = Q(15372, 10**8)


def target(x):
    if x <= 1:
        return Q(0)
    f = Q({3: 16731, 4: 0, 5: -92319, 6: -258290, 7: -390345}[2 * x], 10**6)
    V = (x * x - 1) * (x * x - 4) * (Q(1, 4) - x * x / 20 + 11 * x / 80)
    _, e, d = moment(-x)
    return 100 * (f + (6 * e + Q(182, 1000) * d) / 4320 - eta * V)


extra = 100 * (Q(404 + 823 + 125, 1000) + 1710 * eta - 3 - Q(182, 1000) * moment(-4)[2] / 4320)


def test(row):
    R, W, high, mode, B = row["range"]
    assert 76 <= R <= W <= 4320 and mode == 4 and high in (0, 1)
    theta, h, a, b = map(vector, (row["theta"], row["h"], row["a"], row["balance"]))
    assert len(theta) == 4 and len(a) == 8 and min(theta + h + a) >= 0
    assert len(h) == 3 and 0 < sum(h) <= Q(7571, 10000)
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

    H = Q(125, 128) * max(Q(3900, 4) - Q(135, 256) * W, 0) ** 2 if high else Q(0)
    if B == 8:
        assert 4150 - W >= 3082
    elif B == 10:
        assert 3900 - W >= 1595
    elif B == 12:
        assert 3900 - W >= 852
    else:
        assert B == 16
    value = []
    for u in (R, W):
        for i, x in enumerate(T):
            z = harmonic(-x / 4, 1, 16, 7)
            f = target(x) + dot(h, moment(-x)) + dot(a[1:], z[1:]) - a[0]
            f += 2 * M[0][0][i + 1] + K(i, i, -4) - sum(theta) * (x == Q(3, 2)) - (u - 2) * b[i]
            assert f <= 0, (R, W, i, float(f))
        cost = u * (M[0][0][0] + sum(a[1:]) + (u - 1) * a[0] - dot(h, moment(-4)))
        cost += B * dot(theta, D) - H * h[1]
        rate = -(cost + 14200) / u - extra
        assert rate > Q(1, 10), (R, W, float(rate))
        value.append(int(1000 * rate))
    print(R, W, high, B, count, *value)
    return count, [
        (z, t) for z in range(R, W + 1) for t in (0, 1) if t == high or (high and H == 0)
    ]


def main():
    assert __debug__
    rows = json.loads(Path(__file__).with_name("kernels.json").read_text())
    seen = set()
    sizes = []
    for r in rows:
        cnt, cases = test(r)
        sizes.append(cnt)
        seen.update(cases)
    assert len(seen) == 2 * (4320 - 75)
    print(len(sizes), "rows", sum(sizes), "triples", len(seen), "cases passed")


if __name__ == "__main__":
    main()
