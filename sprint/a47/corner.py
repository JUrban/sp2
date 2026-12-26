"""Finite shell and zero-sum tests for the corner y=(5,1,...,1)/8."""
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

y = (5,)+(1,)*7


def vectors(z, parity, cost, h):
    if len(z) == 8:
        if parity % 2 == 0:
            yield cost, z
        return
    for x in range(-2, 3):
        a = 8*x+4*h-y[len(z)]
        if cost+a*a < 224:
            yield from vectors(z+(a,), parity+x, cost+a*a, h)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def orbit(x):
    seen = {x}
    todo = [x]
    while todo:
        w = todo.pop()
        for i in range(1, 8):
            if i == 7:
                r = (-1,)+(1,)*6+(-1,)
                assert dot(w, r) % 4 == 0
                z = tuple(a-dot(w, r)*b//4 for a, b in zip(w, r))
            else:
                z = w[:i]+(w[i+1], w[i])+w[i+2:]
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return seen


def four(a, b, c, d):
    pairs = {add(x, y) for x in a for y in b}
    return any(tuple(-t for t in add(x, y)) in pairs for x in c for y in d)


pts = [w for h in range(2) for w in vectors((), 0, 0, h)]
counts = Counter(c for c, _ in pts)
assert counts == dict(zip(range(32, 224, 32), [1, 8, 28, 64, 126, 224]))
print("Shell counts", sorted(counts.items()))
sets = {}
for k, num, size in [(64, 1, 8), (96, 0, 28), (128, -1, 56),
                     (192, 1, 168), (192, -3, 56)]:
    group = {z for d, z in pts if d == k and dot(z, y) == 16*num}
    assert len(group) == size and orbit(next(iter(group))) == group
    sets[k, num] = group
A, B, C, E, F = sets.values()
assert four(A, A, C, C) and four(B, B, B, B) and four(E, E, E, F)
print("Orbit sizes and zero-sum tests passed")
