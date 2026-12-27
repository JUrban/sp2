"""Integer tensor controls on the long-edge domain."""

from ucore import *
from math import comb, isqrt
from functools import lru_cache


def bounds(q, b=40):
    v = isqrt(int(q.p) * 2 ** (2 * b) // int(q.q))
    return Q(v, 2**b), Q(v + 1, 2**b)


def parts(a):
    s = sorted(set([Q(1), a.T] + [1 + (a.T - 1) / v.f for v in a.caps if v.f > 1]))
    return [(bounds(l)[0], bounds(h)[1], l, h) for l, h in zip(s, s[1:])]


@lru_cache(None)
def convert(n):
    return Mat([[Q(comb(i, j), comb(n, j)) for j in range(n + 1)] for i in range(n + 1)])


def basis(C, n, l, h):
    polys = [p(l + (h - l) * X) for p in C]
    need(all(p.degree() <= n for p in polys))
    return convert(n) * Mat([[p[j] for p in polys] for j in range(n + 1)])


def flatten(M):
    return M.entries()


def side(a, k, iv, live):
    r = X**2
    x = (r - 1) / (a.T - 1)
    V = cheb(2 * x - 1, a.k)
    vec = [P([1]), r, X] + V + [X * v for v in V]
    for c in live:
        p = (1 - c.f * x) ** c.m
        q = p * (1 - x) ** a.h
        vec += [p, p * q] + [p * u for u in cheb(2 * x - 1, c.ell)]
    return basis(vec, k, *iv[:2])


def tensor(a, U, V):
    both = [c for c in a.caps if (max(U[3], V[3]) - 1) * c.f <= a.T - 1]
    d = max(2 * a.k - 1, *([0] + [max(4 * c.m + 2 * a.h, 2 * (c.m + c.ell - 1)) for c in both]))
    M = side(a, d, U, both)
    N = side(a, d, V, both)

    def take(A, i, j=1):
        return Mat([v[i : i + j] for v in A.tolist()])

    def outer(i, j):
        return take(M, i) * take(N, j).transpose()

    P0 = outer(1, 0) + outer(0, 1) - a.T * outer(0, 0)
    P1 = -2 * outer(2, 2)
    S = []
    for j, g in enumerate(a.G):
        h = 3 + j % 2 * a.k
        D = take(M, h, a.k) * Mat(g) * take(N, h, a.k).transpose()
        S.append(flatten(D))
    H = [p / p(1) for p in gegen(16, 2 * a.p)]
    v = 3 + 2 * a.k
    for c in both:
        S.append(flatten(c.rho * (outer(v, v + 1) + outer(v + 1, v))))
        H.append(c.diag)
        for i, p in enumerate(c.cross):
            S.append(flatten(2 * (outer(v, v + 2 + i) + outer(v + 2 + i, v))))
            H.append(p)
        v += 2 + c.ell
    A = Mat(S).transpose()
    D = Mat([flatten(P0), flatten(P1)]).transpose()
    return d, A, H, D


def signed_bounds(q, scale, floor):
    n, d = int(q.p), int(q.q)
    return (n * scale) // d if floor else -((-n * scale) // d)


def write(t, a):
    ix = parts(a)
    ang = [Q(i, 4) for i in range(-4, 3)]
    n = (len(ix) * (len(ix) + 1) // 2) * (len(ang) - 1)
    t.ints(n)
    t.nums(a.T, a.e, a.sigma)
    t.pieces([a.F], a.F.degree(), 16, 74, 16)
    for i, U in enumerate(ix):
        for V in ix[i:]:
            d, A, H, D = tensor(a, U, V)
            b = max(p.degree() for p in H)
            for l, h in zip(ang, ang[1:]):
                K = -A * basis(H, b, l, h).transpose()
                B = D * basis([P([1]), X], b, l, h).transpose()
                v = K.entries()
                scale = 2**58
                while max(abs(q) for q in v) * scale > 2**59:
                    scale //= 2
                need(scale >= 2**32, "coefficient range")
                t.ints(d + 1, d + 1, b + 1, scale.bit_length() - 1)
                t.nums(*U[:2], *V[:2], l, h)
                for seq, f, unit in [(v, True, scale), (B.entries(), False, 2**55)]:
                    z = [signed_bounds(q, unit, f) for q in seq]
                    need(max(abs(q) for q in z) < 2**60)
                    t.f.write(struct.pack("<" + "q" * len(z), *z))
            print("Long pieces", U[2:], V[2:], "degrees", d, b, flush=True)


def long_input(proof, path):
    with open(path, "wb") as f:
        write(Tables(f), proof)


if __name__ == "__main__":
    a = Proof(json.load(open(sys.argv[1])))
    long_input(a, sys.argv[2])
