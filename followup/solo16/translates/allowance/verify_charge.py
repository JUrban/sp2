"""Independent verification of parity charges on the three layers.
Use primitive Laguerre sums, Schur complements, and positive-ray transforms."""

from pathlib import Path
import sys, json, time
from functools import lru_cache
from fractions import Fraction
from math import comb, lcm, isqrt, factorial as fac
from itertools import combinations_with_replacement, product

top = Path(__file__).resolve().parents[2]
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


def fee(doc, label, t):
    v = doc["add"]
    d = (len(v) - 7) // 3
    return sum(
        comb(d, j) * v[6 + label * d + j] * (1 - t) ** (d - j) * t**j for j in range(1, d + 1)
    )


def start(doc):
    N = 2**16 - 1
    z, G = doc["z"], doc["G"]
    beta = Q(doc["beta"])
    cut = Q(doc["cut"])
    nf = doc["nf"]
    need(type(nf) == int and nf > 0 and 0 < beta <= cut <= 2 and cut == 1 + beta)
    need(len(z) == 3 and len(z[0]) == len(z[1]) == len(z[2]))
    need(all(type(v) == int for row in z for v in row))
    n = fac(len(z[0]) + 6) // fac(7)
    k = (len(G[0]) - 1) // 3
    p = len(G) // 2
    need(p > 0 and k > 0 and len(G) == 2 * p + 1)
    for i, g in enumerate(G):
        need(
            len(g) == (2 * k if i % 2 else 3 * k + (i == 0))
            and all(len(r) == len(g) and all(type(a) == int for a in r) for r in g)
        )
        gram(g)
    f, g = zip(*(polynomials(row) for row in z))
    s = sum(w[0] for w in g)
    need(s > 0)
    b = doc["add"]
    tau = Q(doc["tau"])
    need(all(type(v) == int and v >= 0 for v in b) and 0 < tau < Q(7, 8))
    need(len(b) > 7 and (len(b) - 7) % 3 == 0)
    cost = N * b[0] + (N + 1) * b[1]
    ratio = Q(512, fac(8)) * (f[0][0] + Q(n * (G[0][0][0] + 2 * cost), 2 * N)) / s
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
    print(
        "Space checks", *[ray(-P(row)(16 * (r + tau) + x)) for row, r in zip(f, [2, 2, 1 + beta])]
    )
    H = [P(row)(16 * x) * Q(mult * N, n) for row, mult in zip(f, [2, 1, 1])]
    b = doc["add"]
    E = P([Q(8**j, fac(j)) for j in range(117)])
    err = Q(24**117, fac(117)) / (1 - Q(24, 118))
    for label, l in enumerate([Q(1), Q(1), beta]):
        v = [P([])] * (k * 3)
        v[k * label : k * (label + 1)] = [q * (1 - x) for q in basis(1 + x, k, Q(1))]
        diag = quad(G[0], [1] + v, [1] + v) - G[0][0][0]
        for j, g in enumerate(G[1:], 1):
            if j % 2:
                diag += (l + x) * quad(g, v[k:], v[k:])
            else:
                diag += quad(g, v, v)
        cost, loss = b[label % 2], b[2 + label % 2]
        degree = (len(b) - 7) // 3
        need(loss > 0)
        idx = 7 + label * degree
        count = 1 + max(b[4 + label], *b[idx : idx + degree]) // loss

        # Test all m through the point where both quadratics are decreasing.
        def test(w, r):
            return univar(w * E(r) - H[label](r) - err * sum(abs(a) for a in w.coeffs()))

        total = test(b[4 + label] * (1 - x) ** 2, 1 + l + tau * x)
        total += test(cost - diag((1 - tau) * x) / 2, l + (1 - tau) * x)
        for m in range(1 + count):
            c = cost + loss * comb(m, 2)
            need(c >= b[4 + label] * m)
            u = 1 - tau + tau * x
            total += test(c - m * fee(doc, label, x) - diag(u) / 2, l + u)
        print("Diagonal", label, count, total, flush=True)
    return H, k, p, beta, cut


def kernel(G, k, p, i, j, l):
    # A,B represent squared parameters. C is 2 sqrt(AB) times the cosine.
    v = [A * 0] * (3 * k)
    w = [B * 0] * (3 * k)
    v[k * i : k * (i + 1)] = basis(1 + A - l[i], k, Q(1))
    w[k * j : k * (j + 1)] = basis(1 + B - l[j], k, Q(1))
    val = 0
    for m, g in enumerate(G):
        if m == 0:
            row = quad(g, [0] + v, [0] + w)
        elif m % 2:
            row = quad(g, v[k:], w[k:])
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

    l = [Q(1), Q(1), beta]
    K = {(i, j): kernel(doc["G"], k, p, i, j, l) for i in range(3) for j in range(i, 3)}
    for (i, j), g in K.items():
        R = l[i] + A
        S = l[j] + B
        if not i:
            dot = C * (R + S - (cut if j == 2 else 2))
        elif i == j == 1:
            dot = (1 - C) * (R + S - 2) + C * (cut - R - S)
        else:

            def radi(low, x):
                scale = 2**44
                a = isqrt(int((low * scale**2).floor()))
                b = 1 + isqrt(int(((low + 1) * scale**2).floor()))
                need(Q(a, scale) ** 2 <= low and Q(b, scale) ** 2 >= 1 + low)
                return (a + (b - a) * x) / scale

            r, s = radi(l[i], A), radi(l[j], B)
            R, S = r * r, s * s
            dot = (1 - C) * (R + S - 2) - 2 * C * r * s
        print("Box test", i, j, box(-g.compose(R, S, dot)), flush=True)
    tau = Q(doc["tau"])
    # Work in the two output excesses and choose a split of the input sum.
    for i, j, D, F, group in [
        (0, 0, 2, 2, 0),
        (0, 1, 2, 2, 1),
        (1, 1, 2, cut, 0),
        (0, 2, cut, cut, 0),
    ]:
        deficit = 2 * (l[i] + l[j]) - D - F
        cuts = sorted({max(Q(0), deficit - tau), min(tau, deficit), tau})
        for lo, hi in zip(cuts, cuts[1:]):
            if lo >= hi or lo >= tau or hi + tau <= deficit:
                continue
            u = lo + (hi - lo) * A
            left = deficit - u if hi <= deficit else 0
            v = left + (tau - left) * B
            h = (u + v - deficit) / 2
            r = l[i] + C * h
            s = l[j] + (1 - C) * h
            dot = (F + v - D - u) / 2
            k0 = K[i, j].compose(r, s, dot)
            value = (
                -k0 * (1 - C * h) * (1 - (1 - C) * h)
                - (r * s) ** p * doc["add"][2 + group] * ((tau - u) * (tau - v) / tau**2) ** 2
            )
            print("Rebate", i, j, lo, hi, box(value), flush=True)
    offsets = [a - 1 for a in l]

    def wedge(i, j, R, S, U, sgn=1):
        if i > j:
            i, j = j, i
            R, S = S, R
        return K[i, j].compose(R, S, sgn * (R + S - U)) * (1 + l[i] - R) * (1 + l[j] - S) * U**p

    rng = range(n, 2 * n)
    for case, (i, j) in enumerate([(0, 0), (1, 0), (2, 0), (1, 2)]):
        R = A + offsets[i]
        S = B + offsets[i]
        U = C + offsets[j]
        W = wedge(i, i, R, S, U, -1 if case == 3 else 1)
        W += wedge(i, j, R, U, S) + wedge(i, j, S, U, R)
        Angular = integers(-W)
        denom = (R * S * U) ** p
        kinds = [[0, 0, 0], [1, 1, 2], [2, 2, None], [None, None, 0]][case]
        coords = [R, S, U]
        labels = [i, i, j]
        offers = {}
        limits = {}
        for index, h in enumerate(kinds):
            if h is None:
                continue
            pos = coords[index]
            delta = 2 * sum(coords) - 3 * pos - 1 - l[h]
            limits[index] = tau - delta(0, 0, 0)
            price = fee(doc, labels[index], 1 - (l[labels[index]] + 1 - pos) / tau)
            offers[index] = integers(denom * price * (1 - delta / tau) ** 2)

        @lru_cache(None)
        def ridge(low, ind):
            c = kinds[ind]
            out = 2 * sum(coords) - 3 * coords[ind]
            start = Q(low, n) + out(0, 0, 0)
            pol = long_value(H[c], start, start + Q(5, n))
            q = n * (out - start) / 5
            return integers(-denom * sum(v * q**b for b, v in enumerate(pol.coeffs())))

        cnt = 0
        idxs = (
            combinations_with_replacement(rng, 3)
            if case == 0
            else ((i, j, k) for i, j in combinations_with_replacement(rng, 2) for k in rng)
        )
        for pos, idx in enumerate(idxs, 1):
            terms = [Angular]
            for i, h in enumerate(idx):
                if kinds[i] is None:
                    continue
                terms.append(ridge(2 * sum(idx) - 3 * h - 1, i))
            q = [
                index for index in offers if Q(2 * sum(idx) - 3 * idx[index] - 1, n) < limits[index]
            ]
            need(len(q) <= 1)
            allterms = terms + [offers[h] for h in q]
            d = max(max(key) for D, g in allterms for key in g)
            unit = lcm(*(D for D, g in allterms))
            maps = [map1(d, a, a + 1, n) for a in idx]
            v = image(cube(d, [(g, 1) for g in terms], unit), maps)
            lo = [Q(a, n) for a in idx]
            hi = [Q(a + 1, n) for a in idx]
            if q:
                h = q[0]
                w = v + image(cube(d, [(offers[h], 1)], unit), maps)
                for z in [lo, hi]:
                    z[2], z[h] = z[h], z[2]
                cnt += visit(v.swapaxes(h, 2), lo, hi, "T", limits[h], w.swapaxes(h, 2))
            else:
                cnt += visit(v, lo, hi, "T")
            if pos % 200 == 0:
                print("Progress", case, pos, cnt, round(time.time() - t0, 1), flush=True)
        print("Triangle domain", case, pos, "terminal boxes", cnt, flush=True)
        need(pos == (comb(n + 2, 3) if not case else n * comb(n + 1, 2)))


if __name__ == "__main__":
    main(json.loads(Path(sys.argv[1]).read_text()))
    print("PASS")
