"""Shell census for the length-sixteen extended Hamming construction on E8^2."""

from collections import Counter
import itertools as it


def syndrome(x):
    y = 0
    while x:
        i = (x & -x).bit_length() - 1
        y ^= 16 + i
        x ^= 1 << i
    return y


def one():
    for m in range(256):
        if syndrome(m) != 0:
            continue
        support = [i for i in range(8) if m >> i & 1]
        free = [i for i in range(8) if not m >> i & 1]
        q = len(support) // 4
        for h in range(1 + 3 - q):
            for slots in it.combinations(free, h):
                for b in range(1 << len(support)):
                    s = sum(1 << i for i in slots) + sum(
                        1 << i for k, i in enumerate(support) if b >> k & 1
                    )
                    yield q + h, m, s, (1 << h)
                    if q + h + 2 <= 3:
                        for i in support:
                            yield q + h + 2, m, s ^ (1 << i), (1 << h)


def census():
    pairs = [Counter() for q in range(4)]
    for q, m, s, t in one():
        pairs[q][m, s] += t
    print("individual shells", list(map(lambda x: sum(x.values()), pairs)))
    counts = {}
    for i in range(4):
        for j in range(4 - i):
            for (m, s), w in pairs[i].items():
                for (n, t), v in pairs[j].items():
                    mask = m + 256 * n
                    z = s + 256 * t
                    if mask >= 32768:
                        z ^= mask
                        mask ^= 65535
                    key = (mask, syndrome(z))
                    counts.setdefault(key, [0] * 10)[
                        [p for p in it.product(range(4), repeat=2) if sum(p) <= 3].index((i, j))
                    ] += w * v
    profiles = Counter()
    for c in counts.values():
        u = [0] * 4
        for h, (i, j) in zip(c, [p for p in it.product(range(4), repeat=2) if sum(p) <= 3]):
            u[i + j] += h
        profiles[tuple(u)] += 1
    print(len(counts), "cosets")
    for x, n in sorted(profiles.items()):
        print(n, x, sum(a * b for a, b in zip(x, [512, 116, 16, 1])))
    print("blocks", len(Counter(tuple(c) for c in counts.values())))
    for c, n in sorted(Counter(tuple(c) for c in counts.values()).items()):
        print(n, c)
    return counts


if __name__ == "__main__":
    census()
