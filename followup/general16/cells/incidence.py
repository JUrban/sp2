"""Independent finite checks for the two packs and the nearest orthogonal frames."""

from itertools import combinations


def need(test):
    if not test:
        raise ArithmeticError("check failed")


P = (0, 1, 2, 4, 3, 6, 7, 5)
M = (0, 6, 4, 2, 7, 1, 3, 5)
T = range(8)
H = [[(-1) ** ((i & j).bit_count() + (i == 0) + (j == 0)) for j in T] for i in T]


def label(bits, A):
    s = 0
    for i, a in enumerate(A):
        if (bits >> i) & 1:
            s ^= a
    return s


def code(A, B):
    L = A + B
    C = {
        b
        for b in range(1 << 16)
        if (b % 256).bit_count() % 2 == 0 and (b // 256).bit_count() % 2 == 0 and label(b, L) == 0
    }
    need(len(C) == 2048 and 65535 in C)
    need(min(w.bit_count() for w in C if w) == 4)
    for off in (0, 8):
        D = {v for v in range(256) if v << off in C}
        need(len(D) == 16)
        need({v.bit_count() for v in D} == {0, 4, 8})
    return C


def vector(t):
    return [int(i == t) for i in T]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def run():
    need(sorted(P) == sorted(M) == list(T))
    need(all(H[i][j] == H[j][i] for i in T for j in T))
    for i, h in enumerate(H):
        bits = sum(1 << j for j in T if h[j] == 1)
        need(bits.bit_count() % 2 == 1 and label(bits, P) == M[i])
    C = code(M, P)
    K = code(P, M)
    need(15 in C - K)
    print("Both binary codes have size 2048 and minimum weight four")
    # Coordinates multiplied by two.
    rows = [[2 * v for v in vector(i)] + H[i] for i in T] + [
        [-v for v in H[j]] + [2 * v for v in vector(j)] for j in T
    ]
    need(all(dot(a, b) == 0 for a, b in combinations(rows, 2)))
    need(all(dot(a, a) == 12 for a in rows))
    z = [2 * v for v in vector(0)] + [2 * v + 1 for v in vector(0)]
    for i, v in enumerate(rows):
        for s in (-1, 1):
            t = [a + s * b for a, b in zip(z, v)]
            u = int(i >= 8)
            need(all(a % 2 == u for a in t))
            w = sum((((a - u) // 2) % 2) << j for j, a in enumerate(t))
            need(w in (K if u else C))
    print("All 32 signed vectors are nearest displacements of the second packing")
    print("PASS")


if __name__ == "__main__":
    run()
