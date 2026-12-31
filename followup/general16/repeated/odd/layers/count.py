"""Independent counts and rational inequalities for outside.tex."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb

alpha = Q(3, 2)
goal = Q(127, 8)


@lru_cache(None)
def series(n, p, half):
    # Doubled coordinates 2x_i=2a_i+half with prescribed parity of
    # a_i, p odd entries. Grade by squared norm and sum of the a_i.
    D = Counter({(0, 0): 1})
    for i in range(n):
        S = Counter()
        for a in range(-4 + (i < p), 5, 2):
            c = (2 * a + half) ** 2
            for (s, m), v in D.items():
                if s + c <= 32:
                    S[s + c, (m + a) % 4] += v
        D = S
    return D


def one(n):
    # Short vectors per class of L/2L. Integer parts of coordinates
    # modulo two are taken up to complementation. Their sum modulo
    # four distinguishes the two remaining classes.
    roots = []
    for i, j in combinations(range(n), 2):
        for a, b in product([2, -2], repeat=2):
            v = [0] * n
            v[i] = a
            v[j] = b
            roots.append(v)
    if n == 8:
        roots.extend(v for v in product([1, -1], repeat=n) if sum(v) % 4 == 0)
    out = Counter()
    for half, m in product([0, 1], [0, 2]):
        for p in range(0, n + 1, 2):
            w = [2 * (i < p) + half for i in range(n)]
            w[0] += 2 * ((m - p) % 4)
            assert all(sum(a * b for a, b in zip(w, r)) % 4 == 0 for r in roots)
            hits = sum(sum(a * b for a, b in zip(w, r)) % 8 == 4 for r in roots)
            a = series(n, p, half)
            b = series(n, n - p, half)
            terms = tuple(a[8 * j, m] + b[8 * j, m] for j in range(5))
            norm_bit = (sum(i * i for i in w) // 8) % 2
            out[norm_bit, hits, terms] += comb(n, p)
    assert all(v % 2 == 0 for v in out.values())
    out = Counter({k: v // 2 for k, v in out.items()})
    assert sum(out.values()) == 2**n
    return out


def check(model, classes):
    results = Counter()
    total = [0] * 5
    for (q, h, terms), count in classes.items():
        total = [a + b * count for a, b in zip(total, terms)]
        if q or terms[0]:
            continue
        assert terms[4] == h and terms[2] * 8 + h == 256
        assert 16 * terms[2] * 3 + 4 * h >= 1024
        results[h, terms[2]] += count
    assert sum(results.values()) == (1 << 15) + (1 << 7) - 1
    assert total[0:3] == [1, 480, 61920]
    assert total[4] == 7926240
    print(model, "shells", total, "(hits, units)", sorted(results.items()))


def cosets():
    check("D16+", one(16))
    E = one(8)
    classes = Counter()
    for ((q, h, a), c), ((u, g, b), d) in product(E.items(), repeat=2):
        terms = tuple(sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(5))
        classes[(q + u) % 2, h + g, terms] += c * d
    check("E8 x E8", classes)


def prices():
    cut = Q(33, 16)
    rows = []
    for r, s in [(6, 4), (7, 3), (8, 3)]:

        def cost(y):
            return sum(
                Q(w) * v for w, v in zip([Q(3, 4)] + [Q(1, 2)] * (s - 2) + [Q(r + 2 - s, 2)], y)
            )

        def bound(y):
            return cost(y) + 2 ** (8 - r) * alpha ** (r - s) + sum(Q(1, 2) / t for t in y)

        assert cost([1] * (s - 1) + [0]) < cut < cost([1] * s)
        values = [bound([1] * s)]
        for k in range(s):
            b = cost([1] * k + [0] * (s - k))
            x = (cut - b) / (cost([1] * s) - b)
            y = [1] * k + [x] * (s - k)
            assert cost(y) == cut
            values.append(bound(y))
        assert max(values) <= goal
        rows.append(values)
        print(r, "cut", *[str(v) for v in values])
    assert max(map(max, rows)) == goal
    assert (196 + 5 * cut) / 13 == Q(3301, 208) < goal


def thresholds():
    for r in range(6, 9):
        old = alpha**r + Q(r, 1 << r)
        even = []
        for d in range(1, 11):
            if (d % 4 == 1 or (r < 8 and d % 4 == 0)) and (Q(256, 2**r) * old) ** 2 > goal**2 * d:
                even.append(d)
        print(r, "even parity needs grid or further work for", even)
        assert even == ([1, 4, 5, 8] if r == 6 else ([1, 4] if r == 7 else [1]))
        if r == 8:
            continue
        b = {6: Q(89, 8), 7: Q(63, 4)}[r]
        x = Q(2 ** (r - 5))
        assert 8 * alpha**r / 9 + Q(r + 2) / (4 * x) <= b
        if r == 7:
            assert alpha**6 + 2 + Q(9, 8) <= b
        assert alpha ** (r - 1) + 1 + Q(r + 2, 4) <= b
        assert alpha ** (r - 1) + Q(1, 2) + 1 + Q(r, 4) <= b
        assert alpha ** (r - 2) + 1 + Q(r + 2, 2) <= b
        assert (Q(256, 2 ** (r + 1)) * b) ** 2 <= goal**2 * (2 if r == 6 else 1)
        print(r, "odd parity graph bound", b)
    print("density ratio", goal / 16)


if __name__ == "__main__":
    assert __debug__
    cosets()
    prices()
    thresholds()
