"""Check the three simplices on one empty sphere with doubled coordinates."""

from itertools import combinations
from fractions import Fraction as Q
from angles import need, simplex, ip

a = [0, 6, 4, 2, 7, 1, 3, 5]
b = [0, 1, 2, 4, 3, 6, 7, 5]
I = range(8)

D = [2, 60, 86, 142, 230, 258, 362, 434, 474, 63, 107, 179, 219, 319, 343, 399, 487]
T = [0, 60, 1, 107, 179, 219, 319, 343, 399, 487, 86, 142, 230, 258, 362, 434, 474]
Z = [0, 86, 14, 1, 179, 188, 358, 399, 446, 487, 87, 231, 234, 304, 317, 363, 488]


def xorbit(t, labels):
    val = 0
    for v, l in zip(t, labels, strict=True):
        if v % 2:
            val ^= l
    return val


def add(x, y):
    return tuple(i + j for i, j in zip(x, y, strict=True))


def dot(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


def points():
    V = []
    for i in I:
        for x in range(256):
            c = [(x >> j) & 1 for j in I]
            if sum(c) % 2 != 1 or xorbit(c, b) != a[i]:
                continue
            w = [2 * v - 1 for v in c]
            for s in (-2, 2):
                v = [s * int(i == j) for j in I]
                V.extend((tuple(v + w), tuple(w + v)))
    need(len(V) == len(set(V)) == 512)
    # Twice the center p=(e_0,e_0+h8).
    p = [2] + [0] * 7 + [3] + [1] * 7
    need(sorted(a) == sorted(b) == list(I))
    for x in V:
        need(dot(x, x) == 12)
        y = add(x, p)
        e = y[0] % 2
        need(all(t % 2 == e for t in y))
        y = [(t - e) // 2 for t in y]
        need(sum(y[:8]) % 2 == sum(y[8:]) % 2 == 0)
        need(xorbit(y, b + a if e else a + b) == 0)
    return V


def determinant(A):
    a = [[Q(x) for x in row] for row in A]
    ans = Q(1)
    for i in range(len(a)):
        k = next(k for k in range(i, len(a)) if a[k][i])
        if i != k:
            a[i], a[k] = a[k], a[i]
            ans = -ans
        ans *= a[i][i]
        for j in range(i + 1, len(a)):
            s = a[j][i] / a[i][i]
            a[j] = [x - s * y for x, y in zip(a[j], a[i], strict=True)]
    return ans


def run():
    V = points()
    inv = {t: i for i, t in enumerate(V)}

    def pair(i, j):
        t = add(V[i], V[j])
        for k, r in enumerate(V):
            if k in (i, j):
                continue
            s = inv.get(tuple(x - y for x, y in zip(t, r, strict=True)))
            if s is not None and s != k and s not in (i, j):
                return k, s
        raise ArithmeticError("no second pair")

    for kind, L in zip("DTZ", [D, T, Z], strict=True):
        sizes, G = simplex(kind)
        types = [k for k, m in enumerate(sizes) for i in range(m)]
        need(len(types) == len(set(L)) == len(L) == 17)
        A = [[x - y for x, y in zip(V[i], V[L[0]], strict=True)] for i in L[1:]]
        det = abs(determinant(A))
        need(det > 0)
        print(kind, "absolute determinant in doubled coordinates", det)
        for i, j in combinations(range(17), 2):
            u, v = L[i], L[j]
            g = ip(G, types[i], types[j])
            need(g <= 0 and dot(V[u], V[v]) == 4 * g)
            if g:
                r, s = pair(u, v)
                need(add(V[u], V[v]) == add(V[r], V[s]))
                print(f"{u}+{v} = {r}+{s}")
    # Sixteen orthogonal points, three with an alternative barycenter.
    U = [2] + D[2:]
    need(len(U) == 16 and all(not dot(V[i], V[j]) for i, j in combinations(U, 2)))

    def total(inds):
        return tuple(map(sum, zip(*(V[i] for i in inds), strict=True)))

    need(total([2, 86, 142]) == total([6, 74, 150]))
    print("2+86+142 = 6+74+150")
    print("PASS  three simplices in the same Delaunay cell")


if __name__ == "__main__":
    run()
