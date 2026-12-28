"""Two integer inequalities for 1+3+5+7 and the counts in the projection argument."""

import json, sys
from itertools import product
from pathlib import Path
from math import comb

if not __debug__:
    raise SystemExit("Enable assertions")
root = Path(__file__).parent
K = 1, 3, 5, 7
types = list(product(*(range(k + 2) for k in K)))


def char(k, j, d):
    if j == 0:
        return 1
    if j > k:
        return -1 if d > k else 1
    if d > k:
        return 0
    return sum((-1) ** i * comb(d, i) * comb(k - d, j - i) for i in range(j + 1))


def evaluate(V, row):
    return sum(
        z * char(1, a, w) * char(3, b, x) * char(5, c, y) * char(7, d, t)
        for (a, b, c, d), z in zip(types, V)
        if z
        for w, x, y, t in [row]
    )


def test(j):
    data = json.loads((root / f"direct{j}.json").read_text())
    F, h = data[:-1], data[-1]
    assert len(F) == len(types) and all(type(x) == int and x >= 0 for x in data)
    assert h > 0 and F[0] > 0
    A = evaluate(F, types[0])
    residual = []
    for row in types:
        cost = sum(4 * r if r <= k else k for r, k in zip(row, K))
        if cost < 16:
            continue
        mask = sum((r > k) << i for i, (r, k) in enumerate(zip(row, K)))
        fee = 20 if mask not in (0, 15, 3, 12, 6, 9) else -1 if mask in [(3, 12), (6, 9)][j] else 0
        residual.append(evaluate(F, row) + fee * h)
    e = max(residual)
    r = 4096 * (A - 4096 * F[0] + 4095 * e)
    print(j, "constant", F[0], "origin", A, "multiplier", h, "error", e, "residual", r)
    assert 0 <= r < h


def projection():
    # For the sector 6 and the ordered pairs (0,3) and (15,12) of reference sectors.
    # Keep one or three unpunctured internal bits. A radius-one sphere center is
    # excluded on these bits up to one less than the required Hamming distance.
    for mask, keep, need in [(0, 1, 2), (3, 3, 3), (15, 3, 2), (12, 1, 2)]:
        diff = mask ^ 6
        assert keep == sum(k for i, k in enumerate(K[:2]) if not diff >> i & 1)
        assert need == 4 - sum(k for i, k in enumerate(K) if diff >> i & 1) // 4
        holes = 2 ** (3 - keep) * sum(comb(keep, u) for u in range(need - 1))
        print(mask, "kept", keep, "required", need, "excluded sphere positions", holes)
        assert holes == (1 if mask == 15 else 4)
    for y in range(1, 196):
        assert (21 * y) ** 2 < 400 * 256 * y
    print("All checks passed.")


if __name__ == "__main__":
    for j in (0, 1):
        test(j)
    projection()
