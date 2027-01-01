from fast import *
from operator import xor


def qv(x):
    return ((x >> 4) & x).bit_count() % 2


def o(x, y):
    return qv(x) ^ qv(y) ^ qv(x ^ y)


def rank(L):
    S = {0}
    for x in L:
        S |= {y ^ x for y in S}
    return len(S).bit_length() - 1


def trans(T, n=260):
    odd = [x for x in range(256) if qv(x)]
    A = [1 << i for i in range(8)]
    B = list(T)
    for it in range(n):
        for j in range(5):
            p = rng.choice(odd)
            A = [x ^ (o(p, x) * p) for x in A]
            B = [x ^ (o(p, x) * p) for x in B]
        typ = rank([x >> 4 for x in A[:4]]) % 2
        for b in sorted(set(y & 240 for y in B)):
            V = tuple(y ^ b for y in B)
            if any(qv(x ^ y) for x, y in combinations(V, 2) if x >> 4 == y >> 4 != 0):
                continue
            yield V, typ, b, tuple(A)


def fit(i, t, n=240):
    D = []
    best = [10**9] * 2
    R = [None] * 2
    count = 0
    for v, typ, b, a in trans(t, n):
        if best[typ] < 40:
            continue
        count += 1
        calls = bound(v, min(best[typ], 50000))
        if calls > 0 and calls < best[typ]:
            best[typ] = calls
            R[typ] = [b, *a]
        if max(best) < 40 or (max(best) < 15000 and count >= 100):
            break
    print(i, count, *best, flush=True)
    return R


if __name__ == "__main__":
    with open("finish/placements", "w") as out:
        for i, line in enumerate(open(w / "left.sets")):
            T = list(map(int, line.split()))
            R = fit(i, T)
            print(*T, *[x for row in R for x in (row or [-1] * 9)], file=out)
