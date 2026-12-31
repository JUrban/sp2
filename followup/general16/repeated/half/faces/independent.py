"""Second enumeration with explicit binary words and integer arithmetic.

Scale 65536 clears all denominators in the avoidance and price sums.
For each fixed t,u, enumerate sorted prices by their multiplicities.
"""

from itertools import product
from functools import lru_cache


S = 1 << 16


def costs(r, m=32):
    if m == 1:
        yield (m,) * r
    else:
        for i in range(r + 1):
            for tail in costs(r - i, m // 2):
                yield tail + (m,) * i


@lru_cache(None)
def free(t, g, u, j):
    n = 0
    for b in product((0, 1), repeat=t):
        if j > t or any(b[:j]):
            continue
        v = sum(b) or u
        # Of the two four-valued tests, at most g have independent restrictions on T.
        # Keep 2-min(v,g) of them after the binary tests.
        m = 2 - min(v, g)
        n += (1 << (8 - t)) * ((S * 3**m) >> (v + 2 * m))
    return n


def test(g):
    tot = passall = high = 0
    for t in range(9):
        for u in (1, 0):
            for r in range(t + u, 0, -1):
                for c in costs(r):
                    tot += 1
                    debit = S * u // (4 * c[0]) + sum(S // (2 * z) for z in c)
                    top = 64 * S
                    money = 0
                    for j in range(r + 1):
                        top = min(top, free(t, g, u, j) + money)
                        if j < r:
                            money += S * c[j] // 2
                    if (debit + top) * 40 < 599 * S:
                        continue
                    passall += 1
                    assert 16 * debit <= 29 * S
                    if 16 * debit > 25 * S:
                        high += 1
                        assert u and g != 0 and (debit + top) * 16 <= 245 * S
    print("g", g, "lists", tot, "retained", passall, "above 25/16", high)


if __name__ == "__main__":
    for g in range(3):
        test(g)
