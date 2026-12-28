from itertools import permutations
from find import *

K = np.array([2, 2, 6, 6])


def red(i):
    return i ^ 240 if i & 128 else i


ALL = {i for i in range(128) if (i & 15).bit_count() % 2 == 0}


def f(i):
    b = i & 15
    p = i >> 4
    return ((p & ~b).bit_count() + b.bit_count() // 2 + (b & 12).bit_count()) % 2


def b(i, j):
    return f(i) ^ f(j) ^ f(i ^ j)


def allspaces(r=2):
    planes = {(0,)}
    good = [i for i in ALL if i and not f(i)]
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
        if tuple(K[list(sigma)]) != tuple(K):
            continue
        perm = [sum(((i >> j) & 1) << sigma[j] for j in range(4)) for i in range(16)]
        r = np.array([perm[i & 15] + 16 * perm[i >> 4] for i in range(128)])
        for g in range(16):
            X.append([red(int(i)) for i in r ^ ((r & g) << 4)])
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
    return [i for i in ALL if not any(b(i, j) for j in T)]


q, c, A, M = make(K)
q = np.array(q)
R = A / M
P = (q > K) @ np.array([1, 2, 4, 8])
B = (q % 2) @ np.array([1, 2, 4, 8])


def valid(H):
    I = np.zeros(len(q), bool)
    for i in H:
        for j in (i, i ^ 240):
            I |= (P == (j & 15)) & (((B ^ (j >> 4)) & ~P) == 0)
    return I & (c >= 4)


def lprog(H, bonus=0):
    J = valid(H)
    cost = 1 + bonus * (c[J] % 2)
    zz = linprog(-cost, -R[J, 1:].T, np.ones(len(q) - 1), bounds=(0, None), method="highs-ds")
    return 1 - zz.fun


if __name__ == "__main__":
    print("even", lprog([i for i in ALL if not f(i)]))
    for r in [1, 2, 3]:
        D = list(split(allspaces(r)))
        print(r, len(D), sum(y for x, y in D))
        if r == 3:
            continue
        for i, (T, count) in enumerate(D):
            v = lprog(T)
            print(r, i, T, count, round(v, 5), end=" ")
            if v > 2048.1:
                H = perp(T)
                print("try", round(lprog(H, 0.0001), 7), flush=True)
            else:
                print(flush=True)
