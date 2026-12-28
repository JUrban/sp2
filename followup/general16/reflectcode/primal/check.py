"""Independent finite checks for the three patterns. Standard Python."""

from itertools import combinations, product
from functools import reduce
from operator import xor
from pathlib import Path
import runpy


def span(C):
    H = {0}
    for c in C:
        H |= {x ^ c for x in H}
    return H


def test(A, V, R, c):
    S = V - A
    free = {s for s in V if s not in R}
    assert A <= free and len(A) > 1
    largest = 1

    def sub(H):
        nonlocal largest
        largest = max(largest, len(H))
        for x in sorted(A):
            if x > max(H) and {x ^ a for a in H} <= A:
                sub(H | {x ^ a for a in H})

    sub({0})
    for s in S:
        B = {t for t in S if t ^ s in S}
        if c == 0:
            assert not B
        else:
            assert len(B) in (0, 6)
            # Directly try all two-colourings of this six-element neighbourhood.
            assert any(
                all((v ^ w not in S) or d[v] != d[w] for v, w in combinations(B, 2))
                for d in (dict(zip(B, u)) for u in product((0, 1), repeat=len(B)))
            )
    print(
        "Labels",
        len(V),
        "sumset",
        len(A),
        "root labels",
        len(R),
        "other excluded",
        len(S - R),
        "max subspace in sumset",
        largest,
        "colour budget",
        c,
    )
    assert largest == (4 if len(A) < 20 else 8)
    assert len(span(S)) == len(V)


def five_six():
    W = runpy.run_path(str(Path(__file__).parent.parent / "limit" / "check.py"))
    C = sorted(W["C"])
    for k in (5, 6):
        B = set(C[:k])
        V = span(B)
        R = V & W["R"]
        A = {x ^ y for x in B for y in B}
        assert len(B) == k and 0 in B and len(V) == 1 << (k - 1)
        assert len(R) == (2 if k == 5 else 6)
        assert len(A) == k * (k - 1) // 2 + 1
        assert len(V & W["A"]) == len(A) + (1 if k == 6 else 0)
        if k == 6:
            assert V & W["A"] - A == {reduce(xor, B)}
        test(A, V, R, 0 if k == 5 else 2)


def nine():
    # b=16 codes integer-coordinate parity and c=8 a slope.
    C = set(range(1, 8)) | {16, 8}
    V = span(C)
    A = {x ^ y for x in C for y in C}
    assert len(V) == 32 and V - A == {16, 8, *range(25, 32)}
    test(A, V, {16}, 0)

    # coordinates x= u/sqrt(2), all signs on each affine hyperplane
    # w is 64 times the vector in the proof
    def chi(s, j):
        return 1 - 2 * ((s & j).bit_count() % 2)

    w = [
        (1 - 2 * (j == 0)) * (64 - chi(8, j) + sum(chi(s, j) for s in range(9, 16)))
        for j in range(16)
    ]
    assert sum(x * x for x in w) == 16 * (64**2 + 8)

    def shell():
        for i, j in combinations(range(16), 2):
            for a, b in product((-2, 2), repeat=2):
                yield 0, a * w[i] + b * w[j]
        for s in range(1, 16):
            for u in (-1, 1):
                I = [j for j in range(16) if chi(s, j) == u]
                assert len(I) == 8
                for signs in product((-1, 1), repeat=8):
                    yield s + 16 * (signs.count(-1) % 2), sum(w[i] * a for i, a in zip(I, signs))

    costs = {v: [] for v in V}
    for v, f in shell():
        costs[v].append(8 * 8 * 64**2 - f * f)
    assert sum(map(len, costs.values())) == 8160
    assert min(min(costs[x]) for x in A) == 0
    assert max(min(costs[x]) for x in V - A - {16}) < 0
    print(
        "Nine signed shell",
        sum(map(len, costs.values())),
        "rows, minimum allowed cost",
        0,
        "largest minimum for the eight additional exclusions",
        max(min(costs[x]) for x in V - A - {16}),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    five_six()
    nine()
