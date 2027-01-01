from collections import Counter
import os
from itertools import combinations


def q(x):
    return ((x >> 4) & x).bit_count() % 2


def beta(x, y):
    return q(x) ^ q(y) ^ q(x ^ y)


def span(T):
    U = {0}
    for t in T:
        U |= {x ^ t for x in U}
    return U


def model(T):
    good = []
    for z in range(256):
        h = [x for x in T if q(x ^ z)]
        if not h:
            return "even"
        if len(h) == 1 and all(
            z != h[0] ^ x ^ y for x, y in combinations(T, 2) if h[0] not in {x, y}
        ):
            good.append((z, h[0]))
    C = []
    for t in T:
        S = {z ^ t for z, h in good if q(t ^ h) and t != z and t != h}
        if any(beta(x, y) for x, y in combinations(S, 2)):
            C.append("F")
            continue
        E = [x ^ t for x in T if not q(x ^ t)]
        axis = not any(map(q, span(E)))
        C.append("b" if S and axis else "a" if axis else "s" if S else "0")
    return "".join(sorted(C))


if __name__ == "__main__":
    for n in (6, 7):
        abc = {}
        h = Counter()
        for i, line in enumerate(open(os.environ["GR"] + "/b" + str(n))):
            T = list(map(int, line.split()))
            k = model(T)
            h[k] += 1
            abc[k] = T
        print(n, len(h), h)
        for k in h:
            if not ("F" in k or k == "even"):
                print(k, h[k], abc[k])
