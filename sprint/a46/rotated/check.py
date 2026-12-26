"""Exact check of the E8 row examples. Coordinates are doubled modulo 4."""
from itertools import combinations, product
from collections import Counter

ZERO = (0,) * 8
INTERNAL = tuple(range(1, 8))
FOURS = list(combinations(INTERNAL, 4))
COST = (0, 1, 4, 1)


def add(v, w):
    return tuple((a + b) % 4 for a, b in zip(v, w))


def norm(v):
    """Minimum squared norm times four in this residue modulo twice Z^8."""
    return sum(COST[x] for x in v)


def row(bit):
    points = set()
    for parity in (0, 1):
        for v in product((parity, parity + 2), repeat=8):
            if sum(v) % 4 == 2 * parity * bit:
                points.add(v)
    assert len(points) == 256
    assert min(norm(v) for v in points - {ZERO}) == 8
    return points


def reflect(v, S):
    total = sum(v[i] for i in S)
    assert total % 2 == 0
    return tuple((x - total // 2 * (i in S)) % 4 for i, x in enumerate(v))


def translation(S):
    support = S[:2] + tuple(i for i in INTERNAL if i not in S)[:2]
    return tuple(int(i in support) for i in range(8))


def main():
    plus, minus = row(0), row(1)
    common = set(plus)
    lattices = {frozenset(plus)}
    for S in FOURS:
        other = {reflect(v, S) for v in minus}
        # Reflection of the source period lattice 2 Z^8 contributes the
        # additional generator 1_S modulo 2 Z^8.
        extra = tuple(2 * (i in S) for i in range(8))
        other |= {add(v, extra) for v in other}
        assert len(other) == 256
        assert min(norm(v) for v in other - {ZERO}) == 8
        assert frozenset(other) not in lattices
        lattices.add(frozenset(other))
        pair = plus & other
        assert pair == {v for v in plus if v[0] % 2 == 0
                        and sum(v[i] for i in S) % 4 == 0}
        # Each residue entry equal to 2 can lift with either sign.
        assert sum(2 ** v.count(2) for v in pair if norm(v) == 8) == 48
        common &= pair
        if S == FOURS[0]:
            # All choices of S and the indicated shifts are conjugate by
            # internal permutations fixing the first row.
            move = translation(S)
            shifted = {add(v, move) for v in other}
            distances = Counter(norm(add(v, w)) for v in plus for w in shifted)
            # plus is invariant under negation, so sums test differences.
            assert min(distances) == 4
            print("Cross-row differences by minimum square times four",
                  sorted(distances.items()))
    assert common == {ZERO, (2,) * 8}
    # The all-2 residue has squared norm at least 8 in undoubled units.
    # Nonzero vectors lifting ZERO have minimum length 2 at the 16 axes.
    print("Distinct row period lattices", len(lattices))
    print("Two-row period roots", 48)
    print("70-row common horizontal periods modulo twice Z^8", sorted(common))
    print("70-row period roots", 0)


if __name__ == "__main__":
    main()
