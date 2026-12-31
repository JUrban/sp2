"""Direct tests of the finite graph argument in pivot.tex. Run with assertions."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from random import Random

alpha = Q(3, 2)


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i in basis:
                x ^= basis[i]
            else:
                basis[i] = x
                break
    return len(basis)


def graph(labels, r, quadratic):
    # Projections occupy the low 2r bits, label bit above.
    labels = tuple(labels)
    top = 1 << (2 * r)
    mask = top - 1
    half = (1 << r) - 1

    def proj(i):
        return i & mask

    def pairing(i, j):
        return ((((i >> r) & j) ^ ((j >> r) & i)) & half).bit_count() % 2

    def edge(i, j):
        return ((i ^ j) // top) ^ pairing(i, j)

    def weight(i):
        return 2 ** (2 * r - k[i])  # exact units throughout

    assert len(set(labels)) == len(labels)
    if rank(proj(i ^ labels[0]) for i in labels) != 2 * r:
        return None
    if quadratic:
        assert all((i // top) == (((i >> r) & i & half).bit_count() % 2) for i in labels)
    adj = {i: [j for j in labels if edge(i, j)] for i in labels}
    k = {i: rank(proj(j ^ i) for j in adj[i]) for i in labels}
    accept = []
    groups = {}
    for j in sorted(labels, key=k.get):
        i = next((v for v in accept if edge(v, j)), None)
        if i is None:
            accept.append(j)
        else:
            groups.setdefault(i, []).append(j)

    t = rank(proj(i ^ accept[0]) for i in accept)
    assert t <= r and len(groups) <= t + 1
    F = sum(weight(i) for i in accept)
    assert F <= top * alpha**t
    costs = []
    reps = []
    for i, group in groups.items():
        j = group[0]
        x = Q(2) ** (k[j] - k[i] - 1)
        num = (Q(3, 8) if quadratic else Q(1, 2)) if i == accept[0] else Q(1, 4)
        assert sum(weight(p) for p in group) * x <= num * top
        b = sum(weight(h) for h in accept if edge(h, j))
        if rank(proj(p ^ accept[0]) for p in accept + [j]) == t:
            assert not quadratic and b == F and b <= 2 * x * top
        else:
            assert b <= x * top
            costs.append(x)
        reps.append(sum(edge(h, j) << u for u, h in enumerate(accept)))
    assert rank(reps) == len(reps)
    for s, x in enumerate(sorted(costs), 1):
        assert F <= (alpha ** max(0, t - s) + sum(sorted(costs)[:s])) * top
    mass = sum(weight(i) for i in labels)
    if r >= 5:
        target = top * alpha**r + r * (1 << r)
        assert mass <= target
        if mass == target:
            assert len(accept) == 2**r and len(labels) == 2**r + r
            assert not any(edge(i, j) for i, j in combinations(set(labels) - set(accept), 2))
    return mass


def small():
    for r, quadratic in [(1, False), (2, True)]:
        n = 1 << (2 * r)
        A = range(n * 2)
        if quadratic:
            A = [i ^ (((i & (i >> r)).bit_count() % 2) * n) for i in range(n)]
        count = high = 0
        for word in range(1, 1 << len(A)):
            if word.bit_count() < 2 * r + 1:
                continue
            labels = [i for k, i in enumerate(A) if word >> k & 1]
            w = graph(labels, r, quadratic)
            if w is not None:
                count += 1
                high = max(high, w)
        print("r", r, "quadratic", quadratic, "all spanning subsets", count, "maximum", Q(high, n))


def larger():
    rng = Random(87)
    for r in range(5, 9):
        A = list(range(1 << r)) + [1 << (r + j) for j in range(r)]
        top = 1 << (2 * r)
        w = graph(A, r, True)
        assert w == top * alpha**r + r * (1 << r)
        print("r", r, "extreme construction", Q(w, top))
        if r == 5:
            ans = Counter(graph(A + [i], r, False) for i in range(2 * top) if i not in A)
            assert max(ans) < w
            print("all one-label enlargements", sum(ans.values()), "maximum", Q(max(ans), top))
            assert all(graph([x for x in A if x != i], r, True) < w for i in range(1 << r))
        for _ in range(12):
            rng.shuffle(A)
            b = rng.randrange(2 * top)
            mask = (1 << r) - 1
            L = [
                i ^ b ^ (((((i >> r) & b) ^ ((b >> r) & i)) & mask).bit_count() % 2 * top)
                for i in A
            ]
            assert graph(L, r, False) == w
            Q_extra = set(rng.randrange(2 * top) for _ in range(r)) - set(L)
            S = rng.sample(L, rng.randrange(r, len(L)))
            graph(S + sorted(Q_extra), r, False)
        print("12 shifted extremizers and perturbations")


def prices():
    for r in range(5, 10):
        count = 0
        high = 0
        # The exceptional representative, if ever relevant here, must
        # be in the first group since its function is identically one.
        for p in combinations_with_replacement(range(4), r + 1):
            xs = [Q(2) ** (j - 1) for j in p]
            D = sum(Q(1, 4) / x for x in xs) + Q(1, 4) / xs[0]
            max_F = alpha**r
            for i, x in enumerate(xs[:r], 1):
                if x >= 4:
                    break
                # If an exceptional representative lies among the
                # first i groups, we may use the bound 2x instead.
                max_F = min(max_F, max(2 * x, alpha ** (r - i) + sum(xs[:i])))
            high = max(high, min(max_F, alpha**r * 8 / 9) + D)
            count += 1
        limit = alpha**r + Q(r, 1 << r)
        assert high < limit
        print("r", r, "price lists", count, "low F bound", high, "target", limit)


if __name__ == "__main__":
    assert __debug__
    prices()
    small()
    larger()
