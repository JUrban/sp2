"""Supplementary exact checks for the geometry in Sections 1--3.

Use only the Python standard library. The analytic part is not checked here.
Coordinates of contacts are multiplied by two.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from functools import reduce
from operator import xor
from math import prod


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    I = range(16)
    H = [
        mask
        for mask in range(1 << 16)
        if mask.bit_count() % 2 == 0 and reduce(xor, (i for i in I if mask >> i & 1), 0) == 0
    ]
    assert len(H) == 2048
    # Affine checks span the dual, since there are 32 and |H| = 2048.
    dual = {sum((b ^ ((a & i).bit_count() & 1)) << i for i in I) for a in I for b in (0, 1)}
    assert len(dual) == 32
    assert all((m & h).bit_count() % 2 == 0 for m in dual for h in H)
    assert min(m.bit_count() for m in dual if m) == 8
    planes = [tuple(i for i in I if m >> i & 1) for m in H if m.bit_count() == 4]
    assert len(planes) == 140
    for k, target in enumerate((35, 7, 1), start=1):
        tally = Counter(b for p in planes for b in combinations(p, k))
        assert set(tally) == set(combinations(I, k))
        assert set(tally.values()) == {target}
    S = {tuple(1 - 2 * (m >> i & 1) for i in I) for m in H}
    for size, lists in ((1, [(i,) for i in I]), (4, planes)):
        for p in lists:
            for signs in product((-1, 1), repeat=size):
                x = [0] * 16
                for i, t in zip(p, signs):
                    x[i] = t * (4 if size == 1 else 2)
                S.add(tuple(x))
    assert len(S) == 4320 and all(sum(v * v for v in x) == 16 for x in S)
    print("planes, codewords, contacts", len(planes), len(H), len(S))

    # A Walsh map for each of the 35 directions. The choice of bases
    # and complements does not affect the test by affine symmetry.
    n = 0
    for p in planes:
        if p[0] != 0:
            continue
        aa = next(i for i in I if i not in p)
        bb = next(i for i in I if i not in p and i ^ aa not in p)
        lines = [tuple(t ^ i for i in p) for t in (0, aa, bb, aa ^ bb)]
        for x in S:
            y = [0] * 16
            for line in lines:
                a, b, c, d = [x[i] for i in line]
                for i, k in zip(line, (a + b + c + d, a - b + c - d, a + b - c - d, a - b - c + d)):
                    assert k % 2 == 0
                    y[i] = k // 2
            assert tuple(y) in S
        n += 1
    assert n == 35
    print("Walsh images", n * len(S))

    for powers, v in [
        ((2,), Q(1, 4)),
        ((4,), Q(1, 6)),
        ((2, 2), Q(1, 18)),
        ((6,), Q(1, 6)),
        ((4, 2), Q(1, 30)),
        ((2, 2, 2), Q(1, 90)),
    ]:
        a = sum(prod(y**k for y, k in zip(x, powers)) for x in S)
        assert Q(a, len(S) * 2 ** sum(powers)) == v
    print("second, fourth and sixth moments pass")
    # At s=2 e_0 check all 1710 perpendicular contacts t, with
    # their numbers of common neighbors at product 2 with s and t.
    perp = [x for x in S if x[0] == 0]
    near = [x for x in S if x[0] == 2]
    h = Counter(sum(sum(a * b for a, b in zip(x, t)) == 8 for x in near) for t in perp)
    assert h == {12: 1680, 28: 30}
    print("perpendicular contacts and common neighbors", sorted(h.items()))
    # Polynomial in n=10+u times 12.
    assert 2 * 1000 - 28 * 100 + 147 * 10 - 432 == 238
    assert 6 * 100 - 56 * 10 + 147 > 0 and 6 * 10 - 28 > 0
    assert Q(119, 6) * len(S) > 4 * 1260
    assert Q(16**2, 8 * len(S)) == Q(1, 135)
    print("angle and volume constants pass")


if __name__ == "__main__":
    check()
