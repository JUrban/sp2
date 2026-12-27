"""Cross-check all moments by direct polynomial expansion and interpolation by solving at nodes."""

from math import factorial as fac, comb, prod
from fractions import Fraction as Q
from functools import cache
from collections import defaultdict
import angles as a
from angles import need, simplex, ip


@cache
def rising(n, r):
    return fac(n + r - 1) // fac(n - 1)


@cache
def coeff(n, t):
    # t! times coefficient of degree t in (sum (2k)! x^k/k!)^n
    if n == 1:
        return fac(2 * t)
    return sum(comb(t, i) * fac(2 * i) * coeff(n - 1, t - i) for i in range(t + 1))


@cache
def weighted(n, d, t):
    # (n)_d times E Z^t, Z=sum of squares of Dirichlet(1,...,1)
    need(d >= 2 * t)
    return rising(n + 2 * t, d - 2 * t) * coeff(n, t)


def moments(kind, F, L):
    sizes, G = simplex(kind)
    j = len(F)
    need(j == 1 or (j == 2 and ip(G, *F) == 0))
    for f in F:
        sizes[f] -= 1
    ids = [i for i, n in enumerate(sizes) if n]
    n = sum(sizes)
    need(n == 17 - j)
    terms = defaultdict(int)

    # x is squared distance to aff(F) times j/3, minus one.
    def add(a, *mon):
        if not a:
            return
        key = tuple(mon.count(i) for i in ids) + tuple(mon.count(~i) for i in ids if sizes[i] > 1)
        terms[key] += a

    for i in ids:
        add(9 * j, i, i, *([~i] if sizes[i] > 1 else []))
        add(-6 * sum(ip(G, f, i) for f in F), i)
        for k in ids:
            add(3 * j * ip(G, i, k), i, k)
            if j == 2:
                add(-(ip(G, F[0], i) - ip(G, F[1], i)) * (ip(G, F[0], k) - ip(G, F[1], k)), i, k)
    terms = {k: a for k, a in terms.items() if a}
    zero = (0,) * len(next(iter(terms)))
    power = {zero: 1}
    T = [Q(1)]
    for r in range(1, L + 1):
        pp = defaultdict(int)
        for a, b in terms.items():
            for c, d in power.items():
                pp[tuple(x + y for x, y in zip(a, c))] += d * b
        power = pp
        u = 0
        for key, a in power.items():
            d = key[: len(ids)]
            t = iter(key[len(ids) :])
            h = prod(weighted(sizes[i], v, next(t) if sizes[i] > 1 else 0) for i, v in zip(ids, d))
            u += a * h * rising(n + sum(d), 2 * r - sum(d))
        T.append(Q(u, 9**r * rising(n, 2 * r)))
        need(T[-1] > 0)
    return T


def interpolant(m, roots, hi):
    n = 2 * len(roots) + int(hi)
    rows = []
    for z in roots:
        x = z * z - 1
        rows.append([x**i for i in range(n)] + [z ** (-m)])
        rows.append([Q(0)] + [i * x ** (i - 1) for i in range(1, n)] + [-Q(m, 2) * z ** (-m - 2)])
    if hi:
        rows.append([Q(1)] + [Q(0)] * (n - 1) + [Q(1)])
    C = [r[:] for r in rows]
    for i in range(n):
        k = next(k for k in range(i, n) if C[k][i])
        C[i], C[k] = C[k], C[i]
        C[i] = [x / C[i][i] for x in C[i]]
        for k in range(n):
            if i != k:
                C[k] = [x - y * C[k][i] for x, y in zip(C[k], C[i], strict=True)]
    c = [r[-1] for r in C]
    need(all(sum(x * b for x, b in zip(r[:-1], c, strict=True)) == r[-1] for r in rows))
    return c


def run():
    for k in "DTZ":
        for F, n in a.faces(k):
            T = moments(k, F, 8)
            need(T == a.moments(k, F))
            roots = a.nodes(k, F)
            for hi in (0, 1):
                c = interpolant(17 - len(F), roots, hi)
                r = sum(x * y for x, y in zip(T[: len(c)], c, strict=True))
                need(r == a.interp(T, len(F), roots, hi))
            print(k, F, "all moments and both interpolants checked")
    print("PASS")


if __name__ == "__main__":
    run()
