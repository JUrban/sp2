from basis import *
import random, sys

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = random.Random(seed)
M = mask()
Q = [q(t) for t in range(256)]
bits = [[M[(x ^ y) + 256 * (1 ^ Q[x] ^ Q[y])] for y in range(256)] for x in range(256)]


def openbits(T):
    r = (1 << 2160) - 1
    for x, y in combinations(T, 2):
        r &= ~bits[x][y]
    return r


def choose(T, s):
    m = openbits(T)
    L = []
    for y in range(256):
        if y not in T:
            r = m
            for x in T:
                r &= ~bits[x][y]
            L.append((r.bit_count(), rng.random(), y))
    L.sort()
    size, _, y = L[rng.randrange(s)]
    return y, size


bests = [2161] * 36
for it in range(500):
    T = [0]
    for k in range(1, 33):
        x, b = choose(T, rng.choice([1, 1, 1, 2, 6]))
        T.append(x)
        if b < bests[len(T)]:
            bests[len(T)] = b
            print(it, len(T), b, len(span(T)).bit_length() - 1, *T, flush=True)
        if not b:
            break
