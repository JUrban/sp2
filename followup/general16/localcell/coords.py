"""Integer coordinates for the three shells before division by 2*sqrt(2)."""

from itertools import product, combinations
from operator import xor
from functools import reduce
from pathlib import Path
from fractions import Fraction as F
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

I = range(16)
H = [tuple(i for i in I if (a & i).bit_count() % 2 == b) for a in range(1, 16) for b in (0, 1)]


def inner():
    S = []
    T = []
    for i, j in combinations(I, 2):
        for a, b in product((-4, 4), repeat=2):
            u = [0] * 16
            u[i] = a
            u[j] = b
            S.append(tuple(u))
    for h in H:
        for v in product((-2, 2), repeat=8):
            u = [0] * 16
            for i, b in zip(h, v):
                u[i] = b
            if sum(v) % 8 == 0:
                S.append(tuple(u))
            else:
                for i in I:
                    if i not in h:
                        for x in (-4, 4):
                            u[i] = x
                            T.append(tuple(u))
                        u[i] = 0
    return S, T


def outer():
    W = []
    for mask in range(65536):
        a = [i for i in I if (mask >> i) & 1]
        if len(a) % 2 or reduce(xor, a, 0):
            continue
        if len(a) == 6:
            for signs in product((-2, 2), repeat=6):
                v = [0] * 16
                for i, b in zip(a, signs):
                    v[i] = b
                W.append(tuple(v))
        v = [1 - 2 * ((mask >> i) & 1) for i in I]
        for j in I:
            v[j] *= -3
            W.append(tuple(v))
            v[j] //= -3
    return W


def hadamard(t):
    return tuple((t[2 * i] + s * t[2 * i + 1]) // 2 for i in range(8) for s in (1, -1))


def check():
    S, T = inner()
    W = outer()
    for data, c, n in [(S, 4320, 4), (T, 61440, 6), (W, 61440, 3)]:
        assert len(set(data)) == len(data) == c
        assert all(sum(x * x for x in u) == 8 * n for u in data)
        print("size", c, "norm before outer scaling", n)
    assert {hadamard(t) for t in T} == set(W)
    print("Pairwise Hadamard transform of T matches W")
    assert all(sum(u[i] ** 2 for u in S) == 8 * 1080 for i in I)
    assert all(sum(u[i] ** 4 for u in S) == 64 * 720 for i in I)
    assert all(sum(u[i] ** 2 * u[j] ** 2 for u in S) == 64 * 240 for i, j in combinations(I, 2))
    print("Even moments passed")
    weights = [
        q
        for q in range(65536)
        if q.bit_count() % 2 == 0 and not reduce(xor, (i for i in I if q >> i & 1), 0)
    ]
    assert len(weights) == 2048
    assert sum(q.bit_count() == 6 for q in weights) == 448
    # t=(1-1/sqrt(3))/2. Use a rational lower bound on sqrt(3).
    q = F(17320508, 10**7)
    assert q * q < 3
    t = (1 - 1 / q) / 2
    loss = 61440 * 8 * t**16
    assert loss > F(77759, 10**10)
    print("Lost volume exceeds 0.0000077759")
    return S, T, W


if __name__ == "__main__":
    data = check()
    if len(sys.argv) > 1:
        with Path(sys.argv[1]).open("wb") as f:
            for D in data:
                for v in D:
                    f.write(bytes(x % 256 for x in v))
