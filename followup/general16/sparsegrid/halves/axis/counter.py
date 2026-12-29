"""Small examples showing which first-moment estimates require more assumptions."""

from itertools import product


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def vectors():
    for h in range(1, 16):
        for w in range(256):
            if w.bit_count() % 2:
                digits = iter(1 - 2 * ((w >> t) & 1) for t in range(8))
                yield tuple(next(digits) if (h & j).bit_count() % 2 else 0 for j in range(16))


def test(ids):
    group = [R[i] for i in ids]
    assert len(set(group)) == len(group)
    assert max(dot(x, y) for x, y in product(group, repeat=2) if x != y) <= 0
    count = sum(dot(x, y) == -2 for x, y in product(group, repeat=2)) // 2
    total = [sum(v) for v in zip(*group)]
    print("size", len(ids), "pairs at squared distance five", count, "twice residual sum", total)
    return group, total


R = list(vectors())
group, v = test(
    [1758, 374, 1770, 619, 1676, 1165, 269, 1184, 551, 1720, 1685, 1697, 217, 1044, 607, 1780]
)
assert len(group) == 16 and any(v)
group, v = test([441, 523, 501, 1523, 394, 364, 454, 479, 1295, 373, 1886, 274, 1000, 289, 345])
# Restore a = e_0 in the outer points, take the half root on indices 0 through 7.
cross = [2 + sum(x[:8]) for x in group]
assert set(cross) == {-2, 2}
assert len(group) + cross.count(-2) > 16
print("Four times cross products against the half root", cross)
