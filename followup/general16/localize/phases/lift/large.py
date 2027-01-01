"""Search for large nonlinear sets of labels admitting the midpoint test."""

import random
from geometry import planes, incidence


def setup():
    lanes = [[] for i in range(256)]
    for (x, y, z), yes in zip(planes, incidence()[:, 0], strict=True):
        if yes:
            for i, j, k in [(x, y, z), (y, x, z), (z, x, y)]:
                lanes[i].extend([j, k])
    assert {len(f) for f in lanes} == {0, 14}
    return lanes


def increase(S, best, lanes, rng):
    a = set(range(256)) - set(S)
    for i, x in enumerate(S):
        for y in S[:i]:
            for z in lanes[x ^ y]:
                a.discard(x ^ z)
    while a:
        if len(a) > 1 and rng.random() < 0.7:

            def lost(x):
                return len(a & {x ^ z for y in S for z in lanes[x ^ y]})

            i = min(rng.sample(list(a), min(rng.randint(2, 9), len(a))), key=lost)
        else:
            i = rng.choice(list(a))
        for j in S:
            for v in lanes[i ^ j]:
                a.discard(i ^ v)
        a.remove(i)
        S.append(i)
    return S


def search(n):
    rng = random.Random(107)
    lanes = setup()
    longest = 0
    for _ in range(n):
        S = [0]
        for j in range(1000):
            T = increase(S[:], longest, lanes, rng)
            if len(T) > longest:
                longest = len(T)
                print(len(T), sorted(x ^ T[0] for x in T), flush=True)
            if len(T) >= len(S) or rng.random() < 0.2 ** (len(S) - len(T)):
                S = T
            k = rng.randint(2, 7)
            S = rng.sample(S, len(S) - k)


if __name__ == "__main__":
    search(3)
