"""Numerical discovery for D16+. The output is independently checked by verify16.py."""

from itertools import combinations_with_replacement
from functools import lru_cache
import sys, json, lzma
import numpy as np
from scipy.optimize import linprog


def signatures(k):
    for p in (0, 1):
        for s in combinations_with_replacement(range(p, k + 1, 2), 16):
            c = tuple(s.count(i) for i in range(k + 1))
            if c > c[::-1]:
                continue
            if p == 0:
                if len(set(i % 4 for i in s)) == 1:
                    continue
                if k == 2 and sum(s) % 4 == 0:
                    continue
                if k == 8 and sum(s) % 4 != 0:
                    continue
            yield c


@lru_cache(None)
def terms(k, p, h):
    U = np.arange(1, 2**h)
    J = np.arange(2 * k)
    bit = (U[:, None] >> J) & 1
    val = np.zeros((k + 1, len(U), k), dtype="i")
    for a in range(p, k + 1, 2):
        spot = (J + (a - p) // 2) % k
        cover = np.maximum(bit, np.roll(bit, -a, axis=1))
        val[a] = cover @ np.eye(k, dtype="i")[spot]
    return val, bit.sum(axis=1)


scale = 10**8


def search(c):
    k = len(c) - 1
    p = next(j % 2 for j, v in enumerate(c) if v)
    h = k + int(p or sum(j * j * v for j, v in enumerate(c)) % (8 * k) == 0)
    V, B = terms(k, p, h)
    A = np.einsum("ijk,i->jk", V, c)
    opt = linprog(np.ones(k), -A, -B, method="highs-ds")
    assert opt.success
    v = np.ceil(scale * np.maximum(0, opt.x)).astype("int64")
    assert (A @ v >= scale * B).all()
    return v.tolist()


if __name__ == "__main__":
    data = []
    for k in (2, 4, 8):
        scores = []
        for c in signatures(k):
            a = search(c)
            b = search(c[::-1])
            scores.append(((sum(a) + sum(b)) / (2 * k * scale), c))
            data.append([c, a, b])
        print("order", k, len(scores), max(scores), flush=True)
    with lzma.open(sys.argv[1], "wt") as f:
        json.dump(data, f, separators=(",", ":"))
