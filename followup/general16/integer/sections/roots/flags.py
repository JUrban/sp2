"""Independent determinant check via successive orthogonal projections.

The only continuum lattice estimate used in ranks 1 to 8 is the elementary
ball inequality proved in the note. Run with Python 3.10+ without -O.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod, ceil
from collections import Counter


def partitions(rank, maxpart=8):
    if rank == 0:
        yield ()
    for k in range(min(rank, maxpart), 0, -1):
        for p in partitions(rank - k, k):
            yield (k,) + p


def simple(s):
    # Letter and rank specified separately. Each row gives the letter,
    # number of roots, determinant and upper bound in dual classes.
    yield "A", s * (s + 1), s + 1, max(Q(t * (s + 1 - t), s + 1) for t in range(s + 1))
    if s >= 4:
        yield "D", 4 * (s * (s - 1) // 2), 4, Q(s, 4)
    if s >= 6:
        yield "E", {6: 72, 7: 126, 8: 240}[s], 9 - s, {6: Q(4, 3), 7: Q(3, 2), 8: Q(0)}[s]


V = [Q(1), Q(2)]
for i in range(2, 9):
    V.append(V[-2] * Q(628, 100 * i))


def bound(d):
    # The dth power of the squared minimum divided by the Gram determinant.
    if d == 1:
        return Q(1)
    return 2**d * ((d + 2) / (2 * V[d])) ** 2


def test(seq, budget):
    dims = tuple(v + 1 for v in seq)
    n = 8 - sum(seq)
    labels = list(product(*(range(v) for v in dims)))

    def norm(x):
        return sum(Q((a % m) * (m - a % m), m) for a, m in zip(x, dims))

    norms = {x: norm(x) for x in labels}
    prods = {
        (x, y): sum(Q(a * b, m) for a, b, m in zip(x, y, dims)) % 1 for x in labels for y in labels
    }
    count = Counter()

    def rec(tags=(), rows=(), mu=(), h=budget):
        # rows includes 1s on the diagonal. Their dot products for the
        # diagonal metric mu describe the chosen projected basis.
        t = len(tags)
        d = n - t
        count[t] += 1
        if t == n:
            assert not seq and prod(mu) == 256
            for i, a in enumerate(rows):
                for j, b in enumerate(rows):
                    g = sum(x * y * w for x, y, w in zip(a, b, mu))
                    assert g % (4 if i == j else 2) == 0
            return
        hi = bound(d) * h
        lo = 3 * mu[-1] / 4 if t else 4 - max(norms.values())
        if lo**d > hi:
            return

        def inner(j, c, p):
            if j < t:
                # The next inner product has known fractional part and the
                # new coefficient of projected vector j is in [-1/2,1/2).
                off = sum(a * b * e for a, b, e in zip(c, rows[j], mu))
                shift = prods[x, tags[j]]
                for u in range(ceil(off - mu[j] / 2 - shift), ceil(off + mu[j] / 2 - shift)):
                    e = (u + shift - off) / mu[j]
                    inner(j + 1, c + (e,), p + e * e * mu[j])
                return
            a = max(2, ceil((lo + p + norms[x]) / 2))
            while (m := 2 * a - norms[x] - p) ** d <= hi:
                a += 1
                if any(k * k * (m + p) + norm(tuple(k * j for j in x)) < 4 for k in (2, 3)):
                    continue
                good = True
                stop = max((4,) + mu)
                for z in product(range(-1, 2), repeat=t):
                    # Add this combination of the previous projected
                    # vectors. Test a subset of the necessary inequalities.
                    length = m
                    for i in reversed(range(t)):
                        if length >= stop:
                            break
                        length += mu[i] * (c[i] + sum(rows[l][i] * z[l] for l in range(i, t))) ** 2
                        if length < mu[i]:
                            good = False
                            break
                    if not good:
                        break
                    tag = tuple(
                        x[j] + sum(tags[l][j] * z[l] for l in range(t)) for j in range(len(x))
                    )
                    if length + norm(tag) < 4:
                        good = False
                        break
                if good:
                    rec(tags + (x,), rows + (c + (Q(1),),), mu + (m,), h / m)

        for x in labels:
            inner(0, (), Q(0))

    rec()
    return tuple(count[i] for i in range(max(count) + 1))


def main():
    print("no-roots", *test((), Q(72000, 16**2)))
    types = 0
    for rank in range(1, 9):
        for seq in partitions(rank):
            for rows in product(*(simple(s) for s in seq)):
                names = tuple(z[0] + str(s) for z, s in zip(rows, seq))
                if any(i > j and i[1] == j[1] for i, j in zip(names, names[1:])):
                    continue
                types += 1
                n = 8 - rank
                f = sum(a[1] for a in rows)
                score = prod(a[2] for a in rows) * (16 + f) ** 2
                budget = Q(72000, score)
                q = sum(a[3] for a in rows)
                if n == 0:
                    if q >= 4:
                        assert seq == (1,) * 8 and score == 4 * 65536
                    else:
                        assert score >= 65536
                        if score <= 72000:
                            print("direct", names, score)
                    continue
                assert q < 4
                if (4 - q) ** n > bound(n) * budget:
                    continue
                assert all(a[0] == "A" for a in rows)
                print("".join(names), *test(seq, budget))
    print("types", types)
    assert types == 100


if __name__ == "__main__":
    main()
