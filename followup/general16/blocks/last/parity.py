"""Verify the finite pair argument for 4+4+8 using ordinary integers."""

from itertools import product, combinations
from math import comb, prod
from functools import lru_cache
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
blocks = (4, 4, 8)
types = list(product(*(range(k + 2) for k in blocks)))


def cost(q):
    return sum(i if i <= k else k // 4 for i, k in zip(q, blocks))


def bits(i):
    return [(i >> j) & 1 for j in range(6)]


def quadratic(i):
    a, b, c, p, q, r = bits(i)
    return ((1 + a) * p + (1 + b) * q + (1 + c) * r + a + b) % 2


def polar(i, j):
    return quadratic(i) ^ quadratic(j) ^ quadratic(i ^ j)


def compatible(q, x):
    a = bits(x)
    return all(
        (d == k + 1 if b else d <= k and d % 2 == p) for d, k, b, p in zip(q, blocks, a[:3], a[3:])
    )


@lru_cache(None)
def char(k, j, d):
    if j == 0:
        return 1
    if j == k + 1:
        return -1 if d == j else 1
    if d > k:
        return 0
    return sum((-1) ** i * comb(d, i) * comb(k - d, j - i) for i in range(j + 1))


def eval_test(target, W):
    assert target in (2048, 4096)
    assert len(W) == len(types) and all(type(w) == int and w >= 0 for w in W) and W[0] > 0
    nz = [(r, w) for r, w in zip(types, W) if w]
    rejected = set()
    for q in types:
        if 0 < cost(q) < 4:
            continue
        f = sum(w * prod(char(k, j, d) for k, j, d in zip(blocks, r, q)) for r, w in nz)
        if cost(q) == 0:
            assert f <= target * W[0]
        elif f > 0 or (target == 4096 and cost(q) % 2 and f == 0):
            rejected.update(x for x in range(64) if compatible(q, x))
    return target, rejected


def verify():
    data = json.loads(Path(__file__).with_name("parity.json").read_text())
    tests = [eval_test(*args) for args in data]
    print("integer tests", len(tests))
    n = 0
    hits = {2048: 0, 4096: 0}
    for x, y in combinations(range(1, 64), 2):
        T = {0, x, y, x ^ y}
        if x ^ y < y or any(map(quadratic, T)):
            continue
        n += 1
        H = {v for v in range(64) if not polar(v, x) and not polar(v, y)}
        assert T <= H and len(H) == 16
        for target, rejected in tests:
            if (T if target == 2048 else H).isdisjoint(rejected):
                hits[target] += 1
                break
        else:
            raise AssertionError(T)
    assert n == 105 == sum(hits.values())
    print("singular planes", n, "covered", hits)
    print("All parity checks passed.")


if __name__ == "__main__":
    verify()
