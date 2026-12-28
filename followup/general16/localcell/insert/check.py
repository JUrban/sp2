"""Verify nonnegativity of the factors and all ten identities using rational arithmetic."""

from fractions import Fraction as F
from collections import defaultdict
from functools import reduce
from operator import xor
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions.")

# A linear form on (x_0,...,x_15,1).
I = range(16)


def unit(i):
    return [int(i == j) for j in range(17)]


def permute(h):
    if len(h) == 16:
        yield h + [16]
    else:
        for i in I:
            if i not in h:
                yield from permute(h + [s ^ i for s in h])


def admissible(r, p, q):
    assert len(r) == 17 and all(type(t) is int for t in r)
    if r in [unit(i) for i in range(17)]:
        return True
    if r == [-125] + [0] * 15 + [148]:
        return True
    for i in (1, 2):
        for j in range(i + 1, 16):
            if r == [a - b for a, b in zip(unit(i), unit(j))]:
                return True
    # Short lattice signs in the chosen orthant.
    # A contact has product <= 2 x_0. A second neighbor has product <= 3.
    for scale, n in ((1, 4), (1, 6), (2, 4), (2, 6)):
        if r[-1] != (0 if n == 4 else 3 * scale):
            continue
        v = [-r[i] + (2 * scale if i == 0 and n == 4 else 0) for i in I]
        if sum(a * a for a in v) != scale**2 * n:
            continue
        if scale == 1:
            support = [i for i in I if v[i] % 2]
            if len(support) % 2 == 0 and reduce(xor, support, 0) == 0:
                return True
        elif all(a % 2 for a in v):
            support = [i for i in I if v[i] % 4 == 3]
            if len(support) % 2 == p and reduce(xor, support, 0) == q:
                return True
    return False


def verify(p, q, products):
    assert products
    M = [[F(0)] * 17 for i in range(17)]
    for c, u, v in products:
        assert c > 0 and admissible(u, p, q) and admissible(v, p, q)
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    if b:
                        M[i][j] += c * a * b
    # Subtract 3-|x|^2 - ||(x0,...,x3)-(1,1/2,1/2,0)||^2/50.
    M[16][16] -= 3
    for i in I:
        M[i][i] += 1
    for i, t in enumerate((2, 1, 1, 0)):
        M[i][i] += F(4, 200)
        M[i][16] -= F(4 * t, 200)
        M[16][16] += F(t * t, 200)
    # A polynomial averages to zero if every orbit sum of its
    # monomial coefficients is zero. Enumerate the orbits directly.
    group = list(permute(list(range(8 if q == 4 else 4))))
    assert len(group) == (8 if q == 4 else 96)
    pairs = {(i, j) for i in range(17) for j in range(i, 17)}
    count = 0
    while pairs:
        i, j = min(pairs)
        orbit = {tuple(sorted((g[i], g[j]))) for g in group}
        assert orbit <= pairs
        pairs -= orbit
        assert sum(M[k][l] + (M[l][k] if k != l else 0) for k, l in orbit) == 0
        count += 1
    print("case", p, q, "group order", len(group), "orbits", count, "products", len(products))


def read():
    out = defaultdict(list)
    for row in Path(__file__).with_name("products.jsonl").read_text().splitlines():
        p, q, c, a, b = json.loads(row)
        assert p in range(2) and q in range(5)
        out[p, q].append((F(c), a, b))
    return out


if __name__ == "__main__":
    assert F(4 * 148, 125) - 3 > 0 and (F(4 * 148, 125) - 3) ** 2 > 3
    data = read()
    for p in (0, 1):
        for q in range(5):
            verify(p, q, data[p, q])
    print("Verified", sum(map(len, data.values())), "products.")
