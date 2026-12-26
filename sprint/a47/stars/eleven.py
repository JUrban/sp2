"""Sharpness for the 37-neighbor containment theorem in eleven.md."""
from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def sq(v):
    return sum(a*a for a in v)


def add(u, v):
    return tuple(a+b for a, b in zip(u, v))


# Use coordinates relative to c, so the lattice is the odd parity class.
K = {x for x in product(range(-1, 2), repeat=5) if sq(x) == 1}
R = {x for x in product(range(-1, 2), repeat=5) if sq(x) == 2}
assert len(K) == 10 and len(R) == 40
losses = Counter(add(u, v) for u in K for v in R if add(u, v) not in K)
hist = Counter(losses.values())
assert set(hist) == {1, 3}
print("Surviving sites by losses", sorted(hist.items()))
hist = Counter()
for v in product(range(-2, 3), repeat=5):
    if sum(v) % 2 and sq(v) <= 5 and v not in K:
        d = sq([5*x-1 for x in v])
        assert d >= 50
        if d == 50:
            assert sq(v) == 3 and min(v) == 0
            hist[d] += 1
assert hist == {50: 10}
print("Contacts at insertion", hist[50])
