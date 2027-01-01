from analyze import *
from random import Random
from functools import lru_cache
import numpy as np

rng = Random(713)


def window(x):
    def pack(ids):
        return mask((x >> i) & 1 for i in ids)

    f, g = pack((0, 2, 3, 4)), pack((1, 7, 6, 5))
    assert Q[x] == (f & g).bit_count() % 2
    return (f << 4) ^ g


M = list(map(window, range(256)))


def half(f, g):
    H = [j for j in range(16) if ((j ^ g) & f).bit_count() % 2 == 0]
    for i in range(256):
        if i.bit_count() % 2 == 1 and reduce(xor, (H[j] for j in range(8) if (i >> j) & 1), 0) == g:
            v = [0] * 16
            for j, a in enumerate(H):
                v[a] = 1 - 2 * ((i >> j) & 1)
            yield v


frames = np.asarray([[*half(f, g)] for f in range(1, 16) for g in range(16)], dtype=np.int16)
assert frames.shape == (240, 16, 16)


def graph(T):
    A = frames[[x - 16 for x in T if x >= 16]].reshape(-1, 16)
    return A @ A.T <= 0


def stab(T, limit=50000):
    G = graph(T)
    n = len(G)
    a = [int.from_bytes(b, "little") for b in np.packbits(G, axis=1, bitorder="little")]
    calls = 0

    def dfs(mask, k):
        nonlocal calls
        calls += 1
        if calls > limit:
            return True
        if mask.bit_count() < k:
            return False
        if k <= 1:
            return True
        rest = mask
        for i in range(k - 1):
            t = rest
            while t:
                u = t & -t
                t ^= u
                rest ^= u
                t &= ~a[u.bit_length() - 1]
            if not rest:
                return False
        while rest:
            u = rest & -rest
            rest ^= u
            mask ^= u
            if dfs(mask & a[u.bit_length() - 1], k - 1):
                return True
        return False

    return not dfs((1 << n) - 1, 17), calls


def move(A, p):
    return [x ^ (p if pole[p][x] else 0) for x in A]


def test(t, n=4000):
    D = set()
    odd = [x for x in range(256) if Q[x]]
    T = t
    for _ in range(n):
        for j in range(6):
            T = move(T, rng.choice(odd))
        S = [M[x] for x in T]
        for x in set(y & 240 for y in S):
            V = tuple(y ^ x for y in S)
            K = tuple((y >> 4) for y in V)
            if len(set(y for y in K if y)) != len(V) - K.count(0):
                continue
            if V in D:
                continue
            D.add(V)
            ok, calls = stab(V, 4000)
            if ok:
                return V, calls, len(D)
    return None, len(D)


if __name__ == "__main__":
    for i, l in enumerate(open("reps")):
        print(i, test(list(map(int, l.split())), 200), flush=True)
