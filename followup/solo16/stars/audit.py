"""Verify the finite proof transcript for Section 9.3 without importing radius.py.

A step only has access to conclusions from earlier steps. Heights are
enumerated with both signs. The continuous pieces are mapped to positive
quadrants. Moment sums use pairings of indices on the sphere.
"""

from functools import cache
from fractions import Fraction
from itertools import product
from math import comb, prod
import json
from pathlib import Path

here = Path(__file__).resolve().parent
R = 22
cut = {(a, b, d): p for a, b, d, p in json.loads((here / "cuts.json").read_text())}
trace = json.loads((here / "transcript.json").read_text())
removed = set()
integral = set()
powers = [(i, r - i) for r in range(0, 7, 2) for i in range(r + 1)]


def demand(test, *args):
    if not test:
        raise ValueError(args)


def state(a, b, d):
    if min(a, b, d) < 0 or any(0 < x < 4 for x in (a, b, d)):
        return False
    if 2 * (a * b + b * d + d * a) < a * a + b * b + d * d:
        return False
    if d % 2:
        if a == 4 or b == 4 or (a, b, d) in removed:
            return False
        for radius in (a, b):
            slack = R - radius - d
            if slack >= 0 and slack * slack >= 4 * radius * d:
                return False
    return True


def marked(a, b, d):
    return d in (0, 4) or (a, b, d) in integral


def discrete(a, b, d, h):
    # Both orientations, including the case of a zero height.
    for m in range(-10, 11):
        if abs(m) < h or m * m > 4 * a:
            continue
        for n in range(-40, 41):
            if n * n > 16 * d:
                continue
            p = a + d - b
            det = 16 * a * d + 2 * p * m * n - 4 * p * p - a * n * n - 4 * d * m * m
            if det < 0:
                continue
            # Move one or two steps in the positive direction, then repeat
            # with the other orientation. Stop as soon as the ball is left.
            valid = True
            for sign in (1, -1):
                u, v = a, d
                for shift in (4, 12):
                    u += shift + 2 * sign * m
                    v += shift + sign * n
                    if u > R:
                        break
                    if not state(u, b, v) or (shift == 4 and marked(u, b, v) and n % 2):
                        valid = False
                        break
                if not valid:
                    break
            if valid:
                yield m, n


def total(a, b, d, p):
    @cache
    def wick(i, j):
        if i == 0 and j == 0:
            return 1
        if not i:
            return (j - 1) * 4 * d * wick(0, j - 2)
        out = 0
        if i > 1:
            out += (i - 1) * a * wick(i - 2, j)
        if j:
            out += j * (a + d - b) * wick(i - 1, j - 1)
        return out

    def moment(i, j):
        k = (i + j) // 2
        return Fraction(2160 * 4**k * wick(i, j), prod(16 + 2 * t for t in range(k)))

    return sum(c * moment(i, j) for c, (i, j) in zip(p, powers))


@cache
def ray(lo, k):
    # (lo+(lo+1)t)^k (1+t)^(6-k)
    return [
        sum(
            comb(k, i) * lo ** (k - i) * (lo + 1) ** i * comb(6 - k, j)
            for i in range(k + 1)
            for j in range(7 - k)
            if i + j == r
        )
        for r in range(7)
    ]


def check_poly(a, b, d, h, N, H):
    p = cut[a, b, d]
    demand(len(p) <= len(powers) and all(type(c) == int for c in p))

    def eval_poly(m, n):
        return sum(c * m**i * n**j for (i, j), c in zip(powers, p))

    demand(all(eval_poly(m, n) >= 0 for m, n in H))
    for lo, q in product(range(h), range(-N, N)):
        # Nonnegative monomial coefficients after transformation in both variables.
        for u, v in product(range(7), repeat=2):
            demand(sum(c * ray(lo, i)[u] * ray(q, j)[v] for (i, j), c in zip(powers, p)) >= 0)
    s = total(a, b, d, p)
    demand(s < 0)
    print(a, b, d, "line sum", s)


def check_eight():
    # Project the sum of the eight exceptional vectors. Work only with integers.
    det = 16 * 24 - 14**2

    def bound(k, l):
        return Fraction(16 * (3 * k) ** 2 + 2 * 14 * 3 * k * l + 24 * l * l, det)

    demand(bound(16, 32) > 2 * 16 * 17)
    demand(bound(8, 17) > 144)
    demand([u for u in range(0, 145, 8) if u >= bound(8, 16)] == [144])
    demand([n * (n * n - 1) * (n * n - 4) for n in (3, 4, 6)] == [120, 720, 6720])
    demand(360 * 24**2 - 5 * 360 * 24 + 4 * 540 == 120 * 1386)
    # Gram matrix on U,x,2w and the vector v=(1,4,-3).
    G = [[144, -16, 24], [-16, 16, 14], [24, 14, 24]]
    v = [1, 4, -3]
    demand(sum(G[i][j] * v[i] * v[j] for i, j in product(range(3), repeat=2)) == 8)
    demand(sum(G[2][j] * v[j] for j in range(3)) == 8)
    demand(4 + 7 * 2 - 4 * 2 - 3 * 3 == 1)

    # Recover counts at heights <=4 by interpolation on 0,1,4,9,16.
    def lines(q, h, k):
        t = list(range(4))
        t.remove(k)
        i, j, l = [z * z for z in t]
        a, b, c, d = [C * q**r - h * 16**r for r, C in enumerate([2160, 540, 360, 360])]
        return Fraction(
            d - (i + j + l) * c + (i * j + i * l + j * l) * b - i * j * l * a,
            (k * k - i) * (k * k - j) * (k * k - l),
        )

    # Count n=0 by interpolating at 0,4,16,36 after removing odds.
    possible = set()
    for N1 in range(56, 2161 - 8, 512):
        a, b, c, d = [C * 24**r - N1 - 8 * 9**r for r, C in enumerate([2160, 540, 360, 360])]
        zeros = Fraction(
            4 * 16 * 36 * a - (4 * 16 + 4 * 36 + 16 * 36) * b + (4 + 16 + 36) * c - d, 4 * 16 * 36
        )
        if zeros >= 0:
            possible.add(N1 + 8)
    demand(possible == {64, 576})
    for h in range(2):
        demand(lines(4, h, 1) + lines(4, h, 3) not in possible)

    # Moment sums with X=v and 2(X-Y)=2w. Here |Y|^2=8+6-2*4=6.
    def mono(i, j):
        return total(8, 6, 6, [int(pair == (i, j)) for pair in powers]) / 2**j

    # In these products t is v.s and z is w.s.
    def mixed(i, j):
        return mono(i + 2, j + 2) - 4 * mono(i, j + 2) - mono(i + 2, j) / 4 + mono(i, j)

    c2 = (mixed(2, 0) + 8 * 6) / 192
    c3 = (mixed(1, 1) + 8 * 9) / 48
    demand((c2, c3) == (Fraction(515, 4), Fraction(645, 2)))
    candidates = []
    for h in range(2161):
        if lines(8, h, 1) + lines(8, h, 3) not in possible:
            continue
        m2 = c2 + Fraction(h, 4)
        for m1 in range(-3 * h, 3 * h + 1):
            m3 = c3 + Fraction(m1, 4)
            if (m3 - m1) % 6 or m1 * m1 > h * m2 or 16 * h - 16 * m1 + 4 * m2 > 64:
                continue
            candidates.append((h, m1, m2, m3))
    demand(candidates == [(29, 62, 136, 338)])
    for h, m1, m2, m3 in candidates:
        demand(m2 - 4 * m1 + 4 * h == m1 - 2 * h)
        demand(8 * h + 19 * (m1 - 2 * h) != m3)
    print("Eight exceptional contacts excluded.")


def step(kind, a, b, d, *other):
    demand(a in range(4, R + 1, 2) and b in (6, 8) and 4 <= d <= 4 * R and state(a, b, d))
    h = max(0, (a + 4 - R) // 2)
    H = set(discrete(a, b, d, h))
    if kind in ("strip", "cap", "exceptional"):
        demand(h == 0 and d in (6, 8, 10, 12))
        demand(not marked(a, b, d))
        exceptions = [(m, n) for m, n in H if n > 1 and n % 2]
        if kind == "strip":
            demand(not exceptions)
        elif kind == "exceptional":
            demand((a, b, d) == (16, 8, 6))
            demand(all(n == 3 and m <= -2 for m, n in exceptions))
            check_eight()
        else:
            demand(exceptions and all(n == 3 for m, n in exceptions))
            # The signed support direction is fixed by the largest first
            # coordinate of the exceptional points. Test every height.
            u = max(m for m, n in exceptions)
            p = a - b + d
            i, j = 4 * d * u - 3 * p, 3 * a - u * p
            norm = a * i * i + 2 * p * i * j + 4 * d * j * j
            demand(norm > 0)
            for m, n in exceptions:
                z = i * m + j * n
                demand(z > 0 and 4 * z * z > 9 * norm)
        integral.add((a, b, d))
        return
    demand(d % 2 == 1)
    N = 0
    while N * N < 16 * d:
        N += 1
    if kind == "direction":
        i, j = other
        demand(type(i) == int and type(j) == int)
        norm = a * (i + 2 * j) ** 2 + 4 * b * j * j - 2 * (a + b - d) * j * (i + 2 * j)
        demand(norm > 0)
        limit = 1037**2 * norm
        demand(all((1000 * (i * m + j * n)) ** 2 <= limit for m, n in H))
        if h:
            demand((1000 * (abs(i) * h + abs(j) * N)) ** 2 <= limit)
    else:
        demand(kind == "poly")
        check_poly(a, b, d, h, N, H)
    removed.update([(a, b, d), (b, a, d)])


def main():
    for n in range(64):
        v = 3 * n * n * (n * n - 4) + 2 * n**6
        demand((v + 7 * (n % 2)) % 64 == 0)
    for d in (6, 8, 10, 12):
        t = 4 * d
        demand((3 * (360 * t * t - 4 * 540 * t) + 2 * 360 * t**3) % 64 == 0)
    for row in trace:
        step(*row)
    for a, b in product((6, 8), repeat=2):
        for d in range(1, 33, 2):
            demand(not state(a, b, d), a, b, d)
    print("PASS", len(trace), "steps. No odd distance square within the core.")


if __name__ == "__main__":
    main()
