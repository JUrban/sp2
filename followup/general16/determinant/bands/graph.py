"""Cyclic distance labels with 93 vertices. Only standard Python is needed."""

from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")

n = 93
S = {1, 4, 5, 8, 11, 17, 21, 24, 27, 28, 30, 31, 33, 37, 40, 46}
S |= {-s % n for s in S}
labels = sorted([Q(-163, 479), Q(79, 479)])


def label(i):
    assert i % n
    return labels[0 if i % n in S else 1]


def counts():
    v = [0, 0]
    t = [0, 0, 0, 0]
    for i in range(1, n):
        u = int(i not in S)
        v[u] += 1
        for j in range(1, n):
            if i != j:
                l = int(j not in S)
                k = int((i - j) % n not in S)
                if u <= l <= k:
                    t[u + l + k] += 1
    assert v == [32, 60]
    assert t == [152, 840, 1080, 2460]
    # Check all eight reordered types again directly from differences.
    for a in range(2):
        for b in range(2):
            for c in range(2):
                size = sum(
                    1
                    for i in range(1, n)
                    for j in range(1, n)
                    if i != j
                    and label(i) == labels[a]
                    and label(j) == labels[b]
                    and label(j - i) == labels[c]
                )
                assert t[a + b + c] == size
    print("counts", v, t)
    return v, t


def P(j, d, x):
    if not j:
        return Q(1)
    a, b = Q(1), x
    for i in range(1, j):
        a, b = b, ((2 * i + d - 2) * x * b - i * a) / (i + d - 2)
    return b


def projected(j, x, y, z):
    # Return P_j of the projected cosine, multiplied by sqrt(1-x^2)^j
    # and sqrt(1-y^2)^j. Use the recurrence after clearing radicals.
    u = z - x * y
    w = (1 - x**2) * (1 - y**2)
    assert u**2 < w * Q(13, 25) ** 2
    if not j:
        return Q(1)
    a, b = Q(1), u
    for k in range(1, j):
        a, b = b, ((2 * k + 12) * u * b - k * w * a) / (k + 12)
    return b


def main():
    v, t = counts()
    s = 4 - Q("6.42") / 4
    assert labels == [1 - Q("6.42") / (2 * s), 1 - 4 / (2 * s)]
    assert Q("-.355") <= labels[0] <= Q("-.337")
    assert Q(".16") <= labels[1] <= Q(".167")
    for j in range(10):
        pair = 1 + sum(c * P(j, 15, x) for c, x in zip(v, labels))
        assert pair > 0

        def entry(a, b, j=j):
            x, y = labels[a], labels[b]
            diag = (1 - x**2) ** j * v[a] if a == b else 0
            return diag + sum(t[a + b + i] * projected(j, x, y, z) for i, z in enumerate(labels))

        A, B, D = entry(0, 0), entry(0, 1), entry(1, 1)
        if not j:
            assert (A, B, D) == (v[0] ** 2, v[0] * v[1], v[1] ** 2)
            continue
        det = A * D - B**2
        assert A > 0 and D > 0 and det > 0
        print(
            "degree",
            j,
            "pair * 1000 and scaled determinant * 1000 rounded down",
            int(pair * 1000),
            int(det * 1000),
        )
    u = Q(13, 25) ** 2
    M = Q(1)
    total = u**5
    for k in range(1, 6):
        M *= Q(2 * k - 1, 11 + 2 * k)
        total += comb(5, k) * u ** (5 - k) * (1 - u) ** k * M
    print("higher-degree bound", total)
    assert total < Q(1, 100)
    print("verified")


if __name__ == "__main__":
    main()
