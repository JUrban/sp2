"""Angular bounds by uniform simplex moments, using integer and rational arithmetic."""

from math import comb
from fractions import Fraction as Q
from functools import cache


def need(ok):
    if not ok:
        raise ArithmeticError("check failed")


def simplex(kind):
    if kind == "D":
        return [1, 1, 15], {(0, 1): -3}
    if kind == "T":
        return [1, 9, 7], {(0, 1): -1}
    if kind == "Z":
        return [1, 1, 1, 7, 7], {(0, 2): -1, (1, 2): -1, (0, 3): -1, (1, 4): -1}
    raise ValueError(kind)


def ip(G, i, j):
    return G.get((min(i, j), max(i, j)), 0)


def affine_min(C):
    """Minimum and minimizing argument of z^t C z subject to sum z_i=1."""
    n = len(C)
    a = [row + [Q(1)] for row in C]
    for i in range(n):
        d = a[i][i]
        need(d > 0)
        a[i] = [x / d for x in a[i]]
        for k in range(n):
            if k != i:
                a[k] = [x - a[k][i] * y for x, y in zip(a[k], a[i], strict=True)]
    y = [row[-1] for row in a]
    v = 1 / sum(y)
    z = [v * r for r in y]
    need(sum(z) == 1 and all(sum(x * w for x, w in zip(row, z, strict=True)) == v for row in C))
    return v, z


def reduce_size(ns, i):
    a = list(ns)
    a[i] -= 1
    need(a[i] >= 0)
    return tuple(a)


def moments(kind, F, L=8):
    sizes, G = simplex(kind)
    j = len(F)
    need(j == 1 or (j == 2 and ip(G, *F) == 0))
    for f in F:
        sizes = reduce_size(sizes, f)

    # H is the scaled Gram matrix after projecting off the affine span of F.
    # Variables in the same class are interchangeable.
    def h(i, k):
        v = 1 + Q(j * ip(G, i, k) - sum(ip(G, f, i) + ip(G, f, k) for f in F), 3)
        if j == 2:

            def delta(w):
                return ip(G, F[0], w) - ip(G, F[1], w)

            v -= Q(delta(i) * delta(k), 9)
        return v

    @cache
    def rec(ns):
        ids = [i for i, n in enumerate(ns) if n]
        n = sum(ns)
        if n == 1:
            t = ids[0]
            x = h(t, t) + j - 1
            return [x**l for l in range(L + 1)]
        # Work with totals in each class, equal coefficients within the class.
        B = [[h(i, k) + (Q(j, ns[i]) if k == i else 0) for k in ids] for i in ids]
        v, z = affine_min(B)
        prev = [rec(reduce_size(ns, i)) for i in ids]
        ans = [Q(1)]
        for l in range(1, L + 1):
            t = sum(w * r[l] for w, r in zip(z, prev, strict=True))
            ans.append(((n - 1) * t + 2 * l * (v - 1) * ans[-1]) / (n - 1 + 2 * l))
            need(ans[-1] >= 0)
        return ans

    ans = rec(sizes)
    rec.cache_clear()
    return ans


def faces(kind):
    sizes, G = simplex(kind)
    m = len(sizes)
    for i, n in enumerate(sizes):
        yield (i,), n
    for i, n in enumerate(sizes):
        for k in range(i, m):
            if ip(G, i, k):
                continue
            u = n * sizes[k] if i != k else comb(n, 2)
            if u:
                yield (i, k), u


def interp(T, j, roots, upper):
    # Hermite interpolation for (1+x)^(-m/2)
    m = 17 - j
    nodes = ([Q(1)] if upper else []) + [w for z in roots for w in (z, z)]
    need(all(x > 1 for x in roots) and len(roots) == len(set(roots)))
    row = [z ** (-m) for z in nodes]
    v = Q(0)
    y = T[:]
    xs = [z * z - 1 for z in nodes]
    need(len(T) >= len(nodes))
    for k in range(len(nodes)):
        v += y[0] * row[0]
        if k + 1 == len(nodes):
            break
        row = [
            (row[i + 1] - row[i]) / (xs[i + k + 1] - xs[i])
            if xs[i + k + 1] != xs[i]
            else -Q(m, 2) * nodes[i] ** (-m - 2)
            for i in range(len(row) - 1)
        ]
        y = [b - a * xs[k] for a, b in zip(y, y[1:])]
    return v


def nodes(kind, F):
    sizes, G = simplex(kind)
    d = -sum(ip(G, f, i) * u for f in F for i, u in enumerate(sizes))
    a = (5, 12, 22, 38) if d <= 2 else (9, 17, 28, 42) if d <= 6 else (17, 25, 35, 48)
    return [Q(100 + r, 100) for r in a]


def check(kind, mom=moments):
    S = [Q(0)] * 4
    for F, n in faces(kind):
        j = len(F)
        T = mom(kind, F, 8)
        a = nodes(kind, F)
        l, h = interp(T, j, a, False), interp(T, j, a, True)
        need(l < h)
        S[(j - 1) * 2] += n * l
        S[(j - 1) * 2 + 1] += n * h
        print(kind, F, n, "bounds in millionths", (10**6 * l).__floor__(), (10**6 * h).__ceil__())
    rounded = [
        (a * 1000).__floor__() if i % 2 == 0 else (a * 1000).__ceil__() for i, a in enumerate(S)
    ]
    print(kind, "totals in thousandths", *rounded)
    return rounded


def run(mom=moments):
    D, T, Z = [check(k, mom) for k in "DTZ"]
    bounds = [[7065, 7068, 26550, 26570], [6766, 6769, 24140, 24170], [6226, 6229, 20150, 20190]]
    for a, b in zip([D, T, Z], bounds, strict=True):
        need(all(b[i] <= a[i] < a[i + 1] <= b[i + 1] for i in (0, 2)))
    p, q, r, t = bounds[0]
    a, b, c, d = bounds[1]
    u, v, w, y = bounds[2]
    need(p > b > v and r > d > y)
    need(Q(q - a, r - d) < Q(127, 1000) < Q(130, 1000) < Q(p - v, t - w))
    print("PASS  incompatible slopes")


if __name__ == "__main__":
    run()
