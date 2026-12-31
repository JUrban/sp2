"""Small independent checks on the distance-ratio bounds and examples."""

from itertools import product, combinations
from collections import Counter


def histogram(A, form):
    return Counter(form(tuple(x - y for x, y in zip(a, b))) for a in A for b in A)


def interval(q, n, sign):
    form = (lambda u: u[0] * u[1] % q) if sign == 1 else (lambda u: (u[0] ** 2 - n * u[1] ** 2) % q)
    square = {a * a % q for a in range(1, q)}
    points = list(product(range(q), repeat=2))
    E = {0, *range(1, 1 + q // 2)}
    # All qualifying sets through zero via elementary branching.
    N = len(points)
    adj = []
    for x, y in points:
        mask = 0
        for j, (z, t) in enumerate(points):
            if (x, y) != (z, t) and form((x - z, y - t)) in E:
                mask |= 1 << j
        adj.append(mask)

    def visit(n, S):
        counts[n] += 1
        while S:
            bit = S & -S
            S -= bit
            visit(n + 1, S & adj[bit.bit_length() - 1])

    counts = Counter()
    visit(1, adj[0])
    assert max(counts) <= q
    if q >= 5:
        assert counts[q] == (2 if sign == 1 else 0)
    print("interval", q, sign, sum(counts.values()), max(counts), counts[q])
    if q > 5:
        return
    assert n not in square
    tests = 0

    def trial(C):
        nonlocal tests
        H = histogram(C, form)
        s = len(C)
        for t in range(1, q):
            W = sum(H[u] * H[(t * u) % q] for u in range(1, q))
            if s == q and W == 0:
                if H[0] != q * q:
                    A = {j for j in H if j}
                    assert A == square or A == set(range(1, q)) - square
                    assert len({H[j] for j in A}) == 1
                else:
                    assert sign == 1
            g = q
            cnum = s * (s - sign * g)
            if sign > 0 and s > g:
                assert q * q * W >= (q - 1) * cnum**2
            if sign < 0:
                assert q * q * g * W >= cnum * ((q - 1) * g * cnum - 2 * q * s * (g * g - s))
            tests += 1

    for s in {q, q + 1} if q == 5 else range(1, N + 1):
        for more in combinations(points[1:], s - 1):
            trial([points[0], *more])
    print("ratio checks", tests)


def eleven():
    S = ["0000", "0220", "1012", "0010", "1221", "0201", "2221", "0100", "0002", "2012", "0200"]
    C = [tuple(map(int, row)) for row in S]

    def norm(v):
        x, y, a, b = v
        return (x * x + y * y + a * b) % 3

    h = histogram(C, norm)
    assert set(h) == {0, 1} and len(C) == len(set(C)) == 11
    print("nonsplit four-space over F3", dict(sorted(h.items())))


if __name__ == "__main__":
    for q, n in [(3, 2), (5, 2), (7, 3), (11, 2)]:
        for sign in [1, -1]:
            interval(q, n, sign)
    eleven()
