"""Independent product comparisons, then a stronger component test via Perron roots."""

from fractions import Fraction as F
from itertools import product, combinations
from math import isqrt, prod

sizes = list(range(9, 17))
h = F(1, 10000)
T = 10**13


def sq(k):
    return sum(range(k + 1))


def root(k):
    x = isqrt(sq(k) * T * T)
    return F(x, T), F(x + 1, T)


def levels(k):
    return list(range(k + 4, 2 * k + 1)) + [2 * k + 2]


def products():
    for k in sizes:
        r, R = root(k)
        assert F(179, 100) * r - h > k + 3
        assert (4 * r / k - h / r) > F(29, 10)
    intervals = sorted(
        ((m - h) / root(k)[1], (m + h) / root(k)[0]) for k in sizes for m in levels(k)
    )
    assert all(i[1] < j[0] for i, j in zip(intervals, intervals[1:]))
    for p in [-1, 0, 1, 2]:
        seen = set()
        for k, l in product(sizes, repeat=2):
            r, R = root(k)
            s, S = root(l)
            residuals = [(-(p * R) - h, -(p * r) + h), (r - h, R + h)][p == -1]
            cap = 8 + (abs(p) * R + h) ** 2 / (k + 1)
            for j in range(1 + k):
                if j * (l + 4 - h) ** 2 > cap * sq(l):
                    continue
                for b in range(j - k, 2 * (k - j) + 1):
                    # Enumerate counts of +2, +1 and -1 to minimize sum of squares.
                    opt = min(
                        4 * u + v + w
                        for u in range(k - j + 1)
                        for v in range(k - j - u + 1)
                        for w in [2 * u + v - b]
                        if 0 <= w <= k - j - u - v
                    )
                    if opt > cap:
                        continue
                    # b - (M +- j*h)/s belongs to the residual interval.
                    left = (b - residuals[1]) * s - j * h
                    right = (b - residuals[0]) * S + j * h
                    for m in range(
                        max((l + 4) * j, left.__ceil__()),
                        min((2 * l + 2) * j, right.__floor__()) + 1,
                    ):
                        if j and (m - j * h) ** 2 > (cap - opt) * j * sq(l):
                            continue
                        if p == 0:
                            assert b == m == j == 0
                        seen.add((k, l))
        if p:
            assert not seen.intersection({(l, k) for k, l in seen})
        else:
            assert len(seen) == 64
        print("Product", p, sorted(seen) if p else "only zero sums, all sizes")


# Build odd unicyclic graphs by growing rooted trees one vertex at a time.
# Removing duplicates is unnecessary. Order edges with cycle first.
def shapes(b):
    def extend(edges, t):
        if len(edges) == b:
            yield edges, t
        else:
            for i in range(len(edges)):
                yield from extend(edges + [(i, len(edges))], t)

    for t in range(3, b + 1, 2):
        yield from extend([(i, (i + 1) % t) for i in range(t)], t)


def assignments(b, maxsum, levels):
    def visit(used, rest):
        if len(used) == b:
            yield used
        else:
            for m in levels:
                if m > rest - (b - len(used) - 1) * levels[0]:
                    break
                yield from visit(used + [m], rest - m)

    yield from visit([], maxsum)


def matchings(edges, indices):
    out = []
    for n in range(len(indices) // 2 + 1):
        for js in combinations(indices, n):
            if len({v for j in js for v in edges[j]}) == 2 * n:
                out.append(js)
    return out


def perron(limit=6):
    for k in sizes:
        N = 16 * sq(k)  # squared target
        weights = [m for m in levels(k) if m + h >= F(179, 100) * root(k)[0]]
        count = near = 0
        for b in range(3, limit + 1):
            # In a bipartite graph the characteristic polynomial divided
            # by x^(b%2) has positive integer value <1 at sqrt(N).
            assert 2 * 48 ** (2 * (b // 2) - 1) < 10**10
            # Else the connected graph has a single odd cycle.
            assert 4 * b < 2 * F(179, 100) * (b + 1)
            vals = list(assignments(b, isqrt(N * b * b) // 2, weights))
            for edges, t in shapes(b):
                a = matchings(edges, range(b))
                c = matchings(edges, range(t, b))
                for w in vals:
                    count += 1
                    # Squared norm of L times the all-ones vector.
                    d = [0] * b
                    for (i, j), m in zip(edges, w):
                        d[i] += m
                        d[j] += m
                    if sum(x * x for x in d) >= N * b:
                        continue
                    near += 1

                    # Matching expansion at sqrt(N).
                    def poly(matches, n):
                        return sum(
                            N ** (n // 2 - len(J)) * prod(-w[i] * w[i] for i in J) for J in matches
                        )

                    p = poly(a, b)
                    q = -2 * prod(w[:t]) * poly(c, b - t)
                    A, B = (p, q) if b % 2 == 0 else (q, p)
                    lo = isqrt(N * T * T)
                    upper = A * T + B * (lo + (B > 0))
                    lower = A * T + B * (lo + (B < 0))
                    assert upper <= 0 or lower * 10**10 * (b - 1) ** (b - 1) > T * (b * 48) ** (
                        b - 1
                    ), (k, edges, w)
        print(k, weights[0], count, near, "all excluded", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    products()
    perron()
