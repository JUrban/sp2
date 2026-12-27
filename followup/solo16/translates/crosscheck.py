"""Second verification of the three-layer inequality.
Use primitive Laguerre sums, Schur complements, and positive-ray transforms."""

from pathlib import Path
import sys, json, time
from functools import lru_cache
from fractions import Fraction
from math import comb, lcm, factorial as fac
from itertools import combinations_with_replacement, product

top = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(top / "cyclic"), str(top)]
from cross import (
    Q,
    P,
    A,
    B,
    C,
    x,
    gram,
    basis,
    quad,
    univar,
    long_value,
    box,
    need,
    positive_ray,
    polynomials,
    integers,
    map1,
    image,
    cube,
    visit,
)


def start(doc):
    N = 2**16 - 1
    z, G = doc["z"], doc["G"]
    beta = Q(doc["beta"])
    cut = Q(doc["cut"])
    nf = doc["nf"]
    need(type(nf) == int and nf > 0 and 0 < beta <= cut <= 2 and cut in (beta, 1 + beta))
    need(len(z) == 3 and len(z[0]) == len(z[1]) == len(z[2]))
    need(all(type(v) == int for row in z for v in row))
    n = fac(len(z[0]) + 6) // fac(7)
    k = (len(G[0]) - 1) // 2
    p = len(G) // 2
    need(p > 0 and k > 0 and len(G) == 2 * p + 1)
    for i, g in enumerate(G):
        need(
            len(g) == (k if i % 2 else 2 * k + (i == 0))
            and all(len(r) == len(g) and all(type(a) == int for a in r) for r in g)
        )
        gram(g)
    f, g = zip(*(polynomials(row) for row in z))
    s = sum(w[0] for w in g)
    need(s > 0)
    ratio = Q(512, fac(8)) * (f[0][0] + Q(n * G[0][0][0], 2 * N)) / s
    need(0 < ratio < Q(str(Fraction(doc["claim"]))))
    print("Matrix checks", len(G), "upper ratio", ratio, flush=True)
    X, Y, Z = [P(w) for w in g]
    L = [(1, 1), (-1, -1)]
    for i in range(nf):
        a, b = Q(2 * i - nf, nf), Q(2 * i + 2 - nf, nf)
        L.append((a, b))

    def ray(t):
        return positive_ray([int(h) for h in t.numer().coeffs()])[0]

    print("Frequency checks", *[ray(2 * X + (a + b) * Y + (4 * a * b - 2) * Z) for a, b in L])
    print("Space checks", *[ray(-P(row)(16 * r + x)) for row, r in zip(f, [2, 2, beta])])
    H = [P(row)(16 * x) * Q(mult * N, n) for row, mult in zip(f, [2, 1, 1])]
    V = [q * (2 - x) for q in basis(x, k, Q(1))]
    E = P([Q(8**j, fac(j)) for j in range(117)])
    err = Q(16**117, fac(117)) / (1 - Q(16, 118))
    for label in (0, 1):
        v = [P([])] * k
        v = v + V if label else V + v
        diag = quad(G[0], [1] + v, [1] + v) - G[0][0][0]
        for j, g in enumerate(G[1:], 1):
            if j % 2:
                if label:
                    diag += x * quad(g, V, V)
            else:
                diag += quad(g, v, v)
        w = -diag(1 + x) / 2
        t = w * E(1 + x) - H[label](1 + x) - err * sum(abs(a) for a in w.coeffs())
        print("Diagonal", label, univar(t))
    return H, k, p, beta, cut


def kernel(G, k, p, i, j):
    # A and B are squared-length parameters, C is twice their signed normalized dot product times sqrt(A B).
    a = basis(A, k, Q(1))
    b = basis(B, k, Q(1))
    u = [A * 0] * k
    v = u + a if i else a + u
    w = u + b if j else b + u
    val = 0
    for m, g in enumerate(G):
        if m == 0:
            row = quad(g, [0] + v, [0] + w)
        elif m % 2:
            if i * j == 0:
                continue
            row = quad(g, a, b)
        else:
            row = quad(g, v, w)
        s = sum(
            Q((-1) ** r * fac(6 + m - r), fac(6) * fac(r) * fac(m - 2 * r) * comb(13 + m, 13))
            * C ** (m - 2 * r)
            * (A * B) ** (p - m // 2 + r)
            for r in range(m // 2 + 1)
        )
        val += s * row
    return val


def main(doc, n=11):
    t0 = time.time()
    H, k, p, beta, cut = start(doc)
    K = [kernel(doc["G"], k, p, i, j) for i, j in [(0, 0), (0, 1), (1, 1)]]
    for i, g in enumerate(K):
        L = cut - 2 - A - B if i == 2 else 0
        dot = (1 - C) * (A + B) + C * L
        print("Box test", i, box(-g.compose(1 + A, 1 + B, dot)), flush=True)
    denom = (A * B * C) ** p

    def wedge(i, R, S, U):
        return K[i].compose(R, S, R + S - U) * (2 - R) * (2 - S) * U**p

    @lru_cache(None)
    def term(low, which):
        a = Q(low, n)
        if which == 3:
            a += 1 - beta
        pol = long_value(H[which % 3], a, a + Q(5, n))
        q = (n * (2 * (A + B) - C) - low) / 5
        return -denom * sum(v * q**i for i, v in enumerate(pol.coeffs()))

    rng = range(n, 2 * n)
    for case in range(3 if cut > beta else 2):
        if case < 2:
            S = -wedge(case * 2, A, B, C) - wedge(case, C, A, B) - wedge(case, C, B, A)
        else:
            S = -K[2].compose(A, B, C + beta - 1 - A - B) * C**p
        Angular = integers(S)

        @lru_cache(None)
        def ridge(low, ind):
            c = [case, case, case * 2][ind] if case < 2 else 3
            q = term(low, c)
            if ind == 0:
                q = q.compose(C, B, A)
            if ind == 1:
                q = q.compose(A, C, B)
            return integers(q)

        cnt = 0
        idxs = (
            combinations_with_replacement(rng, 3)
            if case == 0
            else ((i, j, k) for i, j in combinations_with_replacement(rng, 2) for k in rng)
        )
        for pos, idx in enumerate(idxs, 1):
            terms = [Angular]
            for i, h in enumerate(idx):
                if case == 2 and i != 2:
                    continue
                terms.append(ridge(2 * sum(idx) - 3 * h - 1, i))
            d = max(max(key) for D, g in terms for key in g)
            unit = lcm(*(D for D, g in terms))
            maps = [map1(d, a, a + 1, n) for a in idx]
            v = image(cube(d, [(g, 1) for g in terms], unit), maps)
            cnt += visit(v, [Q(a, n) for a in idx], [Q(a + 1, n) for a in idx], "T")
            if pos % 200 == 0:
                print("Progress", case, pos, cnt, round(time.time() - t0, 1), flush=True)
        print("Triangle domain", case, pos, "terminal boxes", cnt, flush=True)
        need(pos == (comb(n + 2, 3) if not case else n * comb(n + 1, 2)))


if __name__ == "__main__":
    main(json.loads(Path(sys.argv[1]).read_text()))
    print("PASS")
