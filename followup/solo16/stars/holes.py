"""Check the five constructions by counting missed products in the quotients.

For a nonzero singular class alpha in the row direction space W, the 16
nearest sites project to the eight labels annihilated by alpha. If alpha
is outside W, all 16 labels occur and no product can be missed. Translating
the pattern changes the selected half of the 16 labels. See Section 13.
"""

from itertools import product


def halves():
    for a in range(1, 16):
        for u in (0, 1):
            yield frozenset(i for i in range(16) if (a & i).bit_count() % 2 == u)


def check():
    cuts = list(halves())
    assert len(set(cuts)) == 30 and all(len(C) == 8 for C in cuts)
    pi = list(range(16))
    for k in range(5):
        if k:
            i, j = [(6, 7), (9, 11), (10, 14), (5, 13)][k - 1]
            pi[i], pi[j] = pi[j], pi[i]
        # Span by all subset sums of graph entries.
        span = {0}
        for i, j in enumerate(pi):
            span |= {w ^ (16 * i + j) for w in span}
        index = 256 // len(span)
        assert index == 2 ** (4 - k)
        # Each half has 128 lifts to a translation in E8 / 2 E8.
        empty = sum(all(pi[i] not in B for i in A) for A, B in product(cuts, repeat=2))
        points = empty * 128**2
        assert points == (index - 1) * 32768
        print(
            "Index",
            index,
            "empty products",
            empty,
            "points per period",
            points,
            "per center",
            points // 4096,
        )


if __name__ == "__main__":
    check()
