from geometry import q, planes, incidence
from itertools import combinations
from functools import reduce
from operator import xor
from collections import Counter
import os
from pathlib import Path

w = Path(os.environ["LE"])

Q = list(map(q, range(256)))
pole = [[Q[x] ^ Q[y] ^ Q[x ^ y] for x in range(256)] for y in range(256)]


def mask(xs):
    return sum(int(a) << i for i, a in enumerate(xs))


def geom():
    return {uvw: mask(row) for uvw, row in zip(planes, incidence(), strict=True)}


def embed(r, P, l):
    col = [[i for i in range(256) if q(i) == k] for k in (0, 1)]
    rows = [0] * r
    for a, (i, j) in enumerate(combinations(range(r), 2)):
        rows[j] |= ((P >> a) & 1) << i
    v = [0] * r
    S = [0]
    for j in range(r):
        for x in col[(l >> j) & 1]:
            if x not in S and all(pole[x][v[i]] == ((rows[j] >> i) & 1) for i in range(j)):
                v[j] = x
                S += [u ^ x for u in S]
                break
        else:
            raise ValueError((r, P, l, j))
    return S


def dirset(T):
    return {
        tuple(sorted((x ^ y, x ^ z, y ^ z)))
        for x, y, z in combinations(T, 3)
        if Q[x ^ y] == Q[x ^ z] == Q[y ^ z] == 0
    }


def miss(T, D):
    dirs = dirset(T)
    m = 0
    for d in dirs:
        m |= D[d]
    return (len(dirs), 120 - m.bit_count())


def type2(T):
    result = set()
    for z in range(256):
        out = [t for t in T if Q[t ^ z]]
        if len(out) != 2:
            continue
        c, h = out
        types = Counter((Q[t ^ c] + Q[t ^ h] for t in T if t not in out))
        bad = sum((z ^ u ^ v in out) for u, v in combinations([t for t in T if t not in out], 2))
        result.add((Q[h ^ c], bad, types[2], types[1], types[0]))
    return min(result, default=(2,))


def export(f="left"):
    D = geom()
    C = Counter()
    E = Counter()
    residual = []
    for line in open(w / f):
        r, p, l, *t = map(int, line.split())
        try:
            S = embed(r, p, l)
        except ValueError:
            minus = sum(
                1
                - 2
                * (
                    (
                        (x & l).bit_count()
                        + sum(
                            (p >> k & 1) * (x >> i & 1) * (x >> j & 1)
                            for k, (i, j) in enumerate(combinations(range(r), 2))
                        )
                    )
                    % 2
                )
                for x in range(1 << r)
            )
            assert minus == -16
            C[r, 2] += 1
            continue
        T = [S[x] for x in t]
        m, h = miss(T, D)
        C[r, h == 0] += 1
        if not h:
            a = type2(T)
            E[r, m, a] += 1
            residual.append((*T,))
    print("midpoint", C)
    for k in sorted(E):
        print(k, E[k])
    with open(w / (f + ".res"), "w") as f:
        for t in residual:
            print(*t, file=f)


if __name__ == "__main__":
    export()
