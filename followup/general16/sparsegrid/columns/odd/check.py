"""Four exact tests for weights at an odd site, standard library only."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from operator import xor


def frame(A):
    for signs in product([-1, 1], repeat=len(A)):
        x = [0] * 16
        for i, s in zip(A, signs):
            x[i] = s
        if sum(x) % 4 != len(A) % 4:
            if len(A) == 4:
                x[0] = -1
            else:
                continue
        elif len(A) == 4:
            x[0] = 1
        yield tuple(x)


def check(X, expected):
    counts = Counter()
    for x in X:
        assert len(x) == 16
        mask = [i for i in range(16) if x[i] % 2]
        assert reduce(xor, mask, 0) == 0
        norm = sum(a * a for a in x)
        if norm == 1:
            assert mask == [0]
            key = "u"
        elif norm == 3:
            assert len(mask) == 3 and 0 not in mask
            key = "t"
        else:
            assert norm == 5
            if len(mask) == 1:
                assert mask == [0]
                key = "e"
            else:
                assert len(mask) == 5
                key = "d" if 0 in mask else "y"
        counts[key] += 1
    assert dict(counts) == expected
    d = min(sum((a - b) ** 2 for a, b in zip(x, y)) for x, y in combinations(X, 2))
    print(len(X), sorted(counts.items()), "minimum squared", d)
    assert d >= 8


def main():
    first = [(1,) + (0,) * 15]
    for j in range(1, 16):
        for s in [-2, 2]:
            x = [0] * 16
            x[0] = -1
            x[j] = s
            first.append(tuple(x))
    check(first, dict(u=1, e=30))
    second = list(frame([1, 2, 3]))
    for j in (4, 8, 12):
        second.extend(frame(range(j, j + 4)))
    check(second, dict(t=4, d=48))
    third = list(frame([1, 2, 4, 7]))
    for A in [
        (1, 3, 5, 9, 14),
        (2, 3, 6, 10, 13),
        (4, 5, 6, 11, 12),
        (7, 8, 9, 10, 12),
        (7, 11, 13, 14, 15),
    ]:
        third.extend(frame(A))
    check(third, dict(y=80, d=16))
    with open("displacements.txt", encoding="ascii") as f:
        last = [tuple("-.+".index(t) - 1 for t in s.strip()) for s in f]
    check(last, dict(t=4, d=24, y=32))
    shots = Counter()
    for m in range(1, 6):
        w = [v for v in combinations(range(16), m) if reduce(xor, v) == 0]
        if m not in (1, 3, 5):
            continue
        for v in w:
            if m == 1:
                key = "u"
            elif m == 3:
                key = "t"
            else:
                key = "d" if 0 in v else "y"
            shots[key] += 2**m
    shots["e"] = 60
    assert shots == dict(u=2, e=60, t=280, y=5376, d=3360)
    # coefficients in the positive combination of the four constraints
    mult = [2, Fraction(658, 19), Fraction(1008, 19), Fraction(672, 19)]
    for key in shots:
        assert (
            sum(
                a * d.get(key, 0)
                for a, d in zip(
                    mult,
                    [dict(u=1, e=30), dict(t=4, d=48), dict(y=80, d=16), dict(t=4, d=24, y=32)],
                )
            )
            == shots[key]
        )
    print("upper bound on total", sum(mult), "against 128")
    assert sum(mult) < 128


if __name__ == "__main__":
    assert __debug__
    main()
