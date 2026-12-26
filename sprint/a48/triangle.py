"""Optional D5 defect-degree enumeration with signed Cartesian roots."""
from collections import Counter
from itertools import product


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def kind(x):
    return tuple(sorted(map(abs, x), reverse=True))


def sq(x):
    return sum(a*a for a in x)


def check():
    box = list(product(range(-1, 2), repeat=5))
    deleted = {x for x in box if sq(x) == 1}
    roots = {x for x in box if sq(x) == 2}
    assert (len(deleted), len(roots)) == (10, 40)
    lost = Counter(add(x, r) for x in deleted for r in roots)
    defects = set(lost) - deleted
    assert min(map(sq, defects)) == 3 and max(map(sq, defects)) == 5
    u, v = (1, 1, 1, 0, 0), (2, 1, 0, 0, 0)
    counts = Counter()
    for x in defects:
        neighbors = {add(x, r) for r in roots}
        contacts = Counter(kind(y) for y in neighbors & defects)
        degree = sum(contacts.values())
        counts[kind(x), lost[x], contacts[u], contacts[v], degree] += 1
    assert counts == {(u, 3, 12, 6, 18): 80, (v, 1, 6, 7, 13): 80}
    print(sorted(counts.items()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
