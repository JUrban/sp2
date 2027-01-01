"""Independent exact tests for the mixed colors and fiber bounds.

For small groups compute the two-set optimum by maximum clique in two
copies of the color graph with the cross-term test on the odd part only.
Enumerate scalar projections independently by permitting a different
phase on each pair of low coordinates. No external packages.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def clique(g, forced=(), start=0):
    """Exact maximum subject to the given lower bound."""
    n = len(g)
    mask = (1 << n) - 1
    for v in forced:
        mask &= g[v]
    best = max(start, len(forced))

    def visit(candidates, k):
        nonlocal best
        if k > best:
            best = k
        if k + candidates.bit_count() <= best:
            return
        order = []
        rest = candidates
        color = 0
        while rest:
            color += 1
            r = rest
            while r:
                bit = r & -r
                v = bit.bit_length() - 1
                order.append((v, color))
                rest ^= bit
                r ^= bit
                r &= ~g[v]
        for v, c in reversed(order):
            if k + c <= best:
                return
            visit(candidates & g[v], k + 1)
            candidates ^= 1 << v

    visit(mask, len(forced))
    return best


def check(r, o, sign):
    two, fr = r
    odd, fo = o
    g = list(product(two, odd))
    n = len(g)
    tot = 8 * len(odd)

    def val(i, j):
        (a, b), (x, y) = g[i]
        (c, d), (u, v) = g[j]
        return sign * (fr(a - c, b - d) * len(odd) + fo(x - u, y - v) * 8) % tot

    same = [sum(1 << j for j in range(n) if i != j and val(i, j) * 2 <= tot) for i in range(n)]
    cross = [
        sum(1 << j for j, ((_, _), (u, v)) in enumerate(g) if fo(x - u, y - v) % len(odd) == 0)
        for (_, (x, y)) in g
    ]
    G = [x | (y << n) for x, y in zip(same, cross)] + [(x << n) | y for x, y in zip(same, cross)]
    # A common translation takes any member of the first set to zero.
    a = clique(same, [0])
    S = cross[0]
    b = clique([x & S for x in same])
    m = 0
    for v in bits(S):
        m = clique(G, [0, n + v], m)
    assert a * a <= 16 * n and b * b <= 9 * n and m * m <= 16 * n
    return a, b, m


def models():
    trivial = [(0, 0)]
    R = [(trivial, lambda x, y: 0)]
    square = list(product(range(2), repeat=2))
    R += [
        (square, lambda x, y: 4 * (x * x + x * y + y * y)),
        (square, lambda x, y: 2 * (x * x + y * y)),
    ]
    R += [
        (list(product(range(4), range(2))), lambda x, y, s=s: x * x * s + 2 * y * y)
        for s in (1, 3, 5, 7)
    ]
    O = [(trivial, lambda x, y: 0)]
    for p in (3, 5, 7):
        O.append(([(x, 0) for x in range(p)], lambda x, y: x * x))
    O += [
        (list(product(range(3), repeat=2)), lambda x, y, s=s: 3 * (x * x + s * y * y))
        for s in (1, -1)
    ]
    O += [([(x, 0) for x in range(9)], lambda x, y: x * x)]
    for i, r in enumerate(R):
        for j, o in enumerate(O):
            n = len(r[0]) * len(o[0])
            print(i, j, n, isqrt(16 * n), *(check(r, o, s) for s in [1, -1]), flush=True)


def scalar(n):
    # Supports P_b at a fixed b. Two such supports are compatible iff
    # their dilated difference set is contained in some closed half.
    choices = [i for i in range(1, 1 << n)]
    supports = {x: list(bits(x)) for x in choices}
    arcs = [sum(1 << ((j + k) % n) for j in range(n // 2 + 1)) for k in range(n)]

    def allowed(i, j, m):
        mask = 0
        for a, b in product(supports[i], supports[j]):
            mask |= 1 << (m * (a - b) % n)
        return any(mask & c == mask for c in arcs)

    # Smaller supports on the opposite side obey the same condition.
    # Enumerate exactly for n=2 and n=4 including empty supports.
    score = 0
    count = 0
    for P in product(range(1 << n), repeat=n):
        if all(
            not P[i] or not P[j] or allowed(P[i], P[j], i - j) for i in range(n) for j in range(i)
        ):
            score = max(score, sum(x.bit_count() for x in P))
            count += 1
    print("scalar", n, count, score)
    assert score == 2 * n


def thresholds():
    assert Q(259, 2) ** 2 < 17000
    assert Q(259 * 24, 5) ** 2 < 1600000
    assert Q(192 * 4, 23**2) < Q(1452, 1000)
    assert (17000).bit_length() + 2 * (1600000).bit_length() - 3 == 54
    assert Q(4, 3) + Q(4 * 1000, 1732) < 4
    assert Q(1732, 1000) ** 2 < 3
    assert Q(8, 4) ** 2 < 5
    print("thresholds ok")


if __name__ == "__main__":
    thresholds()
    scalar(2)
    scalar(4)
    models()
