from itertools import product, permutations, combinations
from find import *
from collections import Counter
import time


def nz(i):
    return (i | (i >> 4)) & 15


def f(i):
    return nz(i).bit_count() % 2


def b(i, j):
    return f(i) ^ f(j) ^ f(i ^ j)


def allspaces(r=2):
    planes = {(0,)}
    good = [i for i in range(1, 256) if not f(i)]
    for _ in range(r):
        new = set()
        for P in planes:
            for i in good:
                if i <= P[-1]:
                    continue
                if any(b(i, v) for v in P):
                    continue
                new.add(tuple(sorted(P + tuple(i ^ v for v in P))))
        planes = new
    return planes


def group():
    X = []
    for sigma in permutations(range(4)):
        perm = [sum(((i >> j) & 1) << sigma[j] for j in range(4)) for i in range(16)]
        r = np.array([perm[i & 15] + 16 * perm[i >> 4] for i in range(256)])
        for g in range(16):
            X.append(r ^ ((r & g) << 4))
    return np.array(X)


def split(planes):
    H = group()
    while planes:
        T = min(planes)
        O = set(map(tuple, np.sort(H[:, list(T)], axis=1).tolist()))
        assert O <= planes
        planes -= O
        yield list(T), len(O)


def perp(T):
    return [i for i in range(256) if not any(b(i, j) for j in T)]


q, c, A, M = make([4] * 4)
q = np.array(q)
R = A / M
P = (q == 5) @ np.array([1, 2, 4, 8])
B = (q % 2) @ np.array([1, 2, 4, 8])


def valid(H):
    I = np.zeros(len(q), bool)
    for i in H:
        I |= (P == (i & 15)) & (((B ^ (i >> 4)) & ~P) == 0)
    return I & (c >= 4)


def lprog(H, bonus=0):
    J = valid(H)
    cost = 1 + bonus * (c[J] % 2)
    zz = linprog(-cost, -R[J, 1:].T, np.ones(len(q) - 1), bounds=(0, None), method="highs-ds")
    return 1 - zz.fun


if __name__ == "__main__":
    for r in [2, 3, 4]:
        D = list(split(allspaces(r)))
        print(r, len(D), sum(y for x, y in D))
        if r == 4:
            continue
        for i, (T, count) in enumerate(D):
            v = lprog(T)
            print(r, i, T, count, round(v, 5), flush=True)
            if v > 2048.1:
                H = perp(T)
                print("try", round(lprog(H, 0.0001), 7), flush=True)
