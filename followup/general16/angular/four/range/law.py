"""Integer truncated moments, indexed by monomials up to vertex permutation."""

import json
import sys
from functools import cache
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from integral import schur

if not __debug__:
    raise RuntimeError("Enable assertions")


def vectors(k, l):
    if l == 1:
        yield (k,)
        return
    for i in range(k + 1):
        for v in vectors(k - i, l - 1):
            yield (i, *v)


def all_terms(d, l):
    for k in range(d + 1):
        yield from vectors(k, l)


def edges(n):
    return [(i, j) for j in range(1, n) for i in range(j)]


@cache
def actions(n):
    E = edges(n)
    return [
        (p, tuple(E.index(tuple(sorted((p[i], p[j])))) for i, j in E))
        for p in permutations(range(n))
    ]


def apply(t, p):
    return tuple(t[i] for i in p)


@cache
def orbits(d, n=4):
    # Graded lexicographic representatives
    seen = set()
    out = []
    for t in all_terms(d, len(edges(n))):
        if t in seen:
            continue
        O = sorted({apply(t, p) for _, p in actions(n)})
        assert t == O[0]
        seen.update(O)
        out.append(O)
    return out


class Law:
    def __init__(self, path):
        v = json.loads(Path(path).read_text())
        self.N = v["N"]
        self.d = v["d"]
        self.d1 = v["d1"]
        self.M = v["moments"]
        assert all(type(k) is int for k in (self.N, self.d, self.d1))
        assert self.N >= 4 and 0 <= self.d1 <= self.d and not self.d % 2
        a = orbits(self.d)
        assert len(a) == len(self.M) and all(type(i) is int for i in self.M)
        assert self.M[0] > 0
        self.norm = self.M[0]
        self.base = self.d + 1
        self.vars = [self.base**i for i in range(6)]
        self.Y = {self.index(t): b for O, b in zip(a, self.M) for t in O}
        assert len(self.Y) == sum(map(len, a))
        print("input", self.N, self.d1, self.d, len(a), len(self.Y), flush=True)

    def index(self, t):
        return sum(a * b for a, b in zip(t, self.vars))

    def test(self, name, A):
        try:
            return schur(A)
        except AssertionError:
            print("failed", name, flush=True)
            raise


def product(a, b):
    v = {}
    for i, x in a.items():
        for j, y in b.items():
            v[i + j] = v.get(i + j, 0) + x * y
    return {i: x for i, x in v.items() if x}


def combine(a, b, c=1):
    v = a.copy()
    for i, w in b.items():
        v[i] = v.get(i, 0) + c * w
    return {i: x for i, x in v.items() if x}


def power(a, k):
    b = {0: 1}
    for _ in range(k):
        b = product(a, b)
    return b


def moment(Y, a, shift=0):
    return sum(c * Y[shift + i] for i, c in a.items())
