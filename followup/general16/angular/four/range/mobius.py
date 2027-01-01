"""Möbius inversion of a pair correction to sampling with replacement."""

from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product, permutations
from math import lcm, factorial, prod

from law import Law, orbits, edges

E = edges(4)
select = {(i, j): h for h, (i, j) in enumerate(E)}
element = lambda i, j: select[tuple(sorted((i, j)))]
act = {
    (p[0], p[1]): tuple(element(p[i], p[j]) for i, j in E)
    for p in permutations(range(4))
    if p[2] < p[3]
}


@cache
def pairings(u):
    if not u:
        return Counter({(0,) * 6: 1})
    i = u[0]
    out = Counter()
    for j in range(1, len(u)):
        for t, c in pairings(u[1:j] + u[j + 1 :]).items():
            a = list(t)
            if i != u[j]:
                a[element(i, u[j])] += 1
            out[tuple(a)] += c
    return out


@cache
def wick(t):
    # Average the variables at vertices 3 and 2, holding the first two fixed.
    for v in (3, 2):
        a = []
        b = list(t)
        for k, (i, j) in enumerate(E):
            if j == v and b[k]:
                a.extend([i] * b[k])
                b[k] = 0
        if not a:
            continue
        if len(a) % 2:
            return {}
        den = prod(16 + 2 * i for i in range(len(a) // 2))
        out = Counter()
        for r, c in pairings(tuple(a)).items():
            y = tuple(i + j for i, j in zip(b, r))
            for k, x in wick(y).items():
                out[k] += x * c / den
        return dict(out)
    return {t[0]: Q(1)}


@cache
def uniform(k):
    if k % 2:
        return Q(0)
    if k == 0:
        return Q(1)
    return uniform(k - 2) * Q(k - 1, k + 14)


@cache
def partitions():
    a = []
    for p in product(range(4), repeat=4):
        if any(s > 1 + max(p[:j], default=-1) for j, s in enumerate(p)):
            continue
        k = len(set(p))
        c = (-1) ** (4 - k) * prod(factorial(i - 1) for i in Counter(p).values())
        m = [[] for _ in E]
        for j, (u, v) in enumerate(E):
            if p[u] != p[v]:
                m[element(p[u], p[v])].append(j)
        a.append((k, c, m))
    assert len(a) == 15
    return a


def triangle_indices(d, h):
    return [
        (i, j, k)
        for k in range(d + 1)
        for j in range(k + 1)
        for i in range(j + 1)
        if i + j + k <= d and (i + j >= h if h > 0 else 2 * i + j + k > -h)
    ]


def triple_terms(t, cutoff):
    # A nonzero correction uses three high-valence vertices. Integrate
    # the remaining vertex, which is independent.
    deg = [0] * 4
    for (i, j), r in zip(E, t):
        deg[i] += r
        deg[j] += r
    # For a negative cutoff require that every two of the three
    # valences have sum greater than its absolute value.
    for omit in range(4):
        verts = [i for i in range(4) if i != omit]
        a, b, _c = sorted(deg[i] for i in verts)
        if a < cutoff or (cutoff < 0 and a + b <= -cutoff):
            continue
        yield from omit_terms(t, verts + [omit], cutoff)


def omit_terms(t, perm, cutoff):
    a = [t[element(perm[i], perm[j])] for i, j in E]
    u = tuple(i for i in range(3) for _ in range(a[3 + i]))
    if len(u) % 2:
        return
    den = prod(16 + 2 * i for i in range(len(u) // 2))
    for shifts, c in pairings(u).items():
        b = tuple(sorted(a[i] + shifts[i] for i in range(3)))
        if b[0] + b[1] >= cutoff if cutoff > 0 else b[0] + sum(b) > -cutoff:
            yield b, Q(c, den)


def distinct(N, H, T=None, minimum=9):
    # H are moments with replacement, including the probability of equality.
    D = [x - uniform(k) for k, x in enumerate(H)]
    cutoff = next((k for k, x in enumerate(D) if x), len(D))

    @cache
    def raw(t):
        val = sum((uniform(k) * x for k, x in wick(t).items()), Q(0))
        if sum(t) >= cutoff:
            deg = [0] * 4
            for (i, j), r in zip(E, t):
                deg[i] += r
                deg[j] += r
            for i, j in E:
                if min(deg[i], deg[j]) >= cutoff:
                    a = tuple(t[v] for v in act[i, j])
                    val += sum(D[k] * x for k, x in wick(a).items())
        if T:
            val += sum(T.get(s, 0) * c for s, c in triple_terms(t, minimum))
        return val

    def law(t):
        z = Q(0)
        for k, c, m in partitions():
            b = tuple(sum(t[i] for i in S) for S in m)
            z += c * N**k * raw(b)
        return z / prod(N - h for h in range(4))

    return law


def build(N, H, T=None, minimum=9):
    f = distinct(N, H, T, minimum)
    d = len(H) - 1
    a = orbits(d)
    m = [f(O[0]) for O in a]
    assert m[0] == 1
    B = lcm(*(x.denominator for x in m))
    L = Law.__new__(Law)
    L.d = d
    L.d1 = d
    L.N = N
    L.norm = B
    L.base = d + 1
    L.vars = [L.base**j for j in range(6)]
    L.M = [int(x * B) for x in m]
    L.Y = {L.index(t): b for O, b in zip(a, L.M) for t in O}
    assert all(H[k] * N == 1 + Q(L.Y[k], B) * (N - 1) for k in range(d + 1))
    return L


def initial(d):
    H = [uniform(j) for j in range(d + 1)]
    if d == 8:
        N = Q(60384, 7)
    if d == 10:
        N = Q(8364)
        # q = (2t-1)(264 t^4 + 352 t^3 +96 t^2 -12 t -3)
        from law import product as conv

        P = conv({0: -1, 1: 2}, {4: 264, 3: 352, 2: 96, 1: -12, 0: -3})
        H[d] += (Q(sum(P.values()), N) - sum(c * H[j + 5] for j, c in P.items())) / P[5]
        assert H[d] >= uniform(d)
    return N, H
