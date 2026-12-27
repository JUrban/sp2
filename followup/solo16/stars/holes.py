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


def nearest():
    # Extended Hamming code on labels 0..15 in both parts of the binary model.
    code = [0]
    for i in range(16):
        code += [w | (1 << i) for w in code]

    def syndrome(w):
        a = 0
        for i in range(16):
            if w >> i & 1:
                a ^= i
        return a

    code = [w for w in code if w.bit_count() % 2 == 0 and not syndrome(w)]
    assert len(code) == 2048
    # z is integral on the low eight bits with one odd bit, and half-integral
    # with one minus on the high eight bits. Use twice all displacements.
    z = [2] + [0] * 7 + [-1] + [1] * 7
    cloud = set()
    for part in (0, 1):
        for w in code:
            r = [(2 * (w >> i & 1) + part - z[i]) % 4 for i in range(16)]
            d = [min(k, 4 - k) for k in r]
            a = sum(k * k for k in d)
            assert a >= 12
            if a == 12:
                cloud.update(product(*[(-2, 2) if k == 2 else (k if k < 2 else k - 4,) for k in r]))
    assert len(cloud) == 512 and all(tuple(-t for t in u) in cloud for u in cloud)
    for i, j in product(range(16), repeat=2):
        assert sum(u[i] * u[j] for u in cloud) == 384 * (i == j)
    for i, j in product(range(16), repeat=2):
        assert sum(u[i]**2*u[j]**2 for u in cloud)==(768 if i==j else 256)
    assert sum(u[0]**4*u[1]**2 for u in cloud)==256
    print("512 nearest centers, antipodes and second moments checked in the binary example.")


if __name__ == "__main__":
    check()
    nearest()
