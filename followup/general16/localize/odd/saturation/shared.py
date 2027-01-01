"""One occupied endpoint in a full cap at an axis. Use doubled coordinates."""

from itertools import product
from collections import Counter


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def vectors():
    for f in range(1, 16, 2):
        H = [j for j in range(16) if (f & j).bit_count() % 2]
        for u in product([-1, 1], repeat=7):
            r = [0] * 16
            r[1] = -1
            for i, j in enumerate(H[1:]):
                r[j] = u[i]
            if sum(r) % 4 != 2:
                continue
            if r[2] + r[4] in (0, 2):
                continue
            yield tuple(r)


def start():
    return tuple((-1 if j in (1, 2, 4) else 1) if (j & 7).bit_count() % 2 else 0 for j in range(16))


def test():
    z = start()
    R = [x for x in vectors() if dot(x, z) == 0]
    print("candidates", len(R))
    adj = [[i for i, y in enumerate(R[:j]) if dot(x, y) == 0] for j, x in enumerate(R)]
    cnt = Counter()

    def trial(C, X):
        cnt[len(C)] += 1
        if len(C) == 7:
            return [z] + [R[i] for i in C]
        for j in sorted(X, reverse=True):
            Y = X.intersection(adj[j])
            if len(Y) < 6 - len(C):
                continue
            w = trial(C + [j], Y)
            if w:
                return w

    w = trial([], set(range(len(R))))
    print("backtracks", cnt)
    if w:
        print(*w, sep="\n")
    return w


if __name__ == "__main__":
    test()
