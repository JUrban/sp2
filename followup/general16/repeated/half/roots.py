"""Small ADE lists and discriminant cosets used in the half-integral comparison.
Norm convention: squared lengths, not their halves.
"""

from fractions import Fraction as Q
from itertools import product
from math import ceil, isqrt


def candidates():
    a = [("A" + str(j), j, j + 1, j + 1) for j in range(1, 7)]
    a.extend(("D" + str(j), j, 2 * j - 2, 4) for j in range(4, 8))

    def visit(i, r, h, d, names):
        if h >= 149:
            yield r, h, d, names
        for j in range(i, len(a)):
            name, k, c, m = a[j]
            if k <= 16 - r:
                yield from visit(j, r + k, h + c * k, d * m, names + (name,))

    yield from visit(0, 0, 0, 1, ())


def classes(name):
    if name.startswith("A"):
        d = int(name[1:]) + 1
        return [Q(i * (d - i), d) for i in range(d)]
    d = int(name[1:])
    return [0, Q(d, 4), 1, Q(d, 4)]


def minnorms(names):
    v = [classes(i) for i in names]
    return [sum(row, Q(0)) for row in product(*v)]


def eight():
    assert 8 * (32 + 148) ** 2 < 255 * 32**2
    assert Q(10, 82) < Q(1, 8)
    lst = list(candidates())
    assert len(lst) == 8
    for rank, num, d, types in lst:
        print("roots", num, "rank", rank, "det", d, " ".join(types))
        norms = minnorms(types)
        extra = [x for x in norms if x >= 4 and x % 2 == 0]
        if rank == 16:
            if d == 8 * isqrt(d // 8) ** 2:
                assert 1 + len(extra) < isqrt(d // 8)
        elif rank == 15:
            if extra:
                assert types == ("A1", "D7", "D7") and extra == [4] * 4
                # Both D7 spinors double to vector classes. A1 disappears.
                assert classes("D7")[2] * 2 == 2
            per = Q(8, d)
            assert all((q + per) % 2 or q + per < 4 for q in norms)
        else:
            assert types == ("D7", "D7") and not extra and d == 16
            # The shorter reduced-basis vector has square u with 3u^2<=2.
            u = [4 - q for q in norms if 0 < 4 - q and 3 * (4 - q) ** 2 <= 2]
            assert u == [Q(1, 2)] * 4 and max(norms) < 4
            # The second squared projection is between 1 and 9/8.
            assert all(q + 1 > 4 or q + Q(9, 8) < 4 for q in norms)
            assert max(norms) + Q(9, 8) < 6


def ones():
    # A1-only systems at determinant 65..87.
    for d in range(65, 88):
        for r in range(17):
            if d * (32 + 2 * r) ** 2 <= 255 * 32**2:
                continue
            if r == 16:
                assert not any(d * i * i == 2**r for i in range(1, 257))
                continue
            # A binary linear code of length r and distance at least eight.
            k = max(t for t in range(r + 1) if sum(ceil(Q(8, 2**i)) for i in range(t)) <= r)
            nullity = max(0, 2 * r - 2 * k - 16)
            assert d % 2**nullity
    print("determinants 65..87, A1-only systems excluded")


if __name__ == "__main__":
    eight()
    ones()
