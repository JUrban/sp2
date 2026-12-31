"""Independent integer replay for a projected packing relaxation.
No solver, saved orbital data, or modules outside the Python 3 standard library.
"""

from pathlib import Path
from itertools import permutations, product, combinations
from functools import lru_cache
from collections import Counter
import json

T = 10**10
v = [tuple(2 * (i == j) for j in range(4)) for i in range(4)]
signs = list(product((1, -1), repeat=4))


def extend(frame):
    return frame + [tuple(-x for x in a) for a in frame]


A = extend(v)
for t in range(2):
    A += extend([x for x in signs if x[0] == 1 and x.count(-1) % 2 == t])
zero = (0,) * 4
assert len(set(A)) == 24


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def add(a, b):
    return tuple(u + v for u, v in zip(a, b))


def blocks(key):
    out = [zero] * 4
    for h in key:
        assert out[h // 24] == zero
        out[h // 24] = A[h % 24]
    return tuple(out)


def ip(a, b):
    return sum(dot(p, q) for p, q in zip(a, b))


# doubled coordinates
P = [blocks(q) for q in [(0, 24), (12, 56)]]
assert ip(*P) == -2
Y = [
    tuple(i * 24 + k * 8 + a for k, (i, a) in enumerate(zip(bl, x)))
    for bl in permutations(range(4), 3)
    for x in product(range(8), repeat=3)
]
Z = list(map(blocks, Y))
ok = {i for i, z in enumerate(Z) if max(ip(z, p) for p in P) <= 2}
assert len(ok) == 10265


def act(x, g):
    perm, sgn = g
    return tuple(x[j] * s for j, s in zip(perm, sgn))


all_g = [(p, s) for p in permutations(range(4)) for s in signs if s.count(-1) % 2 == 0]
G = [[g for g in all_g if all(act(p[i], g) == p[i] for p in P)] for i in range(4)]


@lru_cache(None)
def sym(h):
    i, j = divmod(h, 24)
    vals = [A.index(act(A[j], g)) for g in G[i]]
    assert all(t // 8 == j // 8 for t in vals)
    return 24 * i + min(vals)


keys = [tuple(map(sym, q)) for q in Y]
counts = Counter(keys[i] for i in ok)
assert len(counts) == 194
data = json.loads(Path(__file__).with_name("witness.json").read_text())
w = Counter()
for i, n in data["weights"]:
    assert i in ok and type(n) is int and 0 < n <= T and not w[keys[i]]
    w[keys[i]] = n
total = sum(w[u] * q for u, q in counts.items())
assert total > 482 * T
print("outer points", len(ok), "orbits", len(counts), "weight", total, "/", T)
print("inner pair in doubled coordinates", *P)

seen = set()
events = 0
for h, dist in data["distributions"]:
    assert h == sym(h) and h not in seen
    seen.add(h)
    need = Counter()
    for i in ok:
        if h in Y[i]:
            need[keys[i]] += w[keys[i]]
    used = 0
    for n, ids in dist:
        assert type(n) is int and n > 0
        used += n
        events += 1
        for i in ids:
            assert i in ok and h in Y[i]
            need[keys[i]] -= n
        for i, j in combinations(ids, 2):
            assert ip(Z[i], Z[j]) <= 4
    assert used <= T and max(need.values(), default=0) <= 0
assert seen == set(map(sym, range(96)))
print("symbols", len(seen), "local sets", events)


def roots():
    return {
        tuple((x + y) // 2 for x, y in zip(a, b))
        for a, b in combinations(A[:8], 2)
        if dot(a, b) == 0
    }


def directions():
    # Four times a unit vector
    for i in range(4):
        for a in A:
            yield tuple(add(a, a) if j == i else zero for j in range(4))
    for i, j in combinations(range(4), 2):
        for a, b in product(sorted(roots()), repeat=2):
            yield tuple(add(a, a) if k == i else add(b, b) if k == j else zero for k in range(4))
    for t in range(3):
        yield from product(A[8 * t : 8 * t + 8], repeat=4)


@lru_cache(None)
def small(i, x):
    return min(act(x, g) for g in G[i])


H = set(directions())
assert len(H) == 15840
reps = {tuple(small(i, x) for i, x in enumerate(h)) for h in H}
assert reps <= H and len(reps) == 157
for h in sorted(reps):
    assert ip(h, h) == 16
    u = [dot(a, b) for a in h for b in A]
    mass = sum(w[keys[i]] for i in ok if sum(u[j] for j in Y[i]) == 8)
    marks = sum(ip(h, p) == 8 for p in P)
    assert mass <= (16 - 8 * marks) * T
print("axis directions", len(H), "representatives", len(reps), "all pass")
